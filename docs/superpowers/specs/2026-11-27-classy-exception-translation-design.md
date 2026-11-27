# classy's exception translation: by base class, one rule for every function

**Status (2026-11-27): implemented on branch `classy/exception-translation`.** It replaces the
exact-type rule that `TranslateException` (`src/classy/_core.cpp`) inherited from the Cython
core (`2026-11-21-classy-nanobind-results.md`). The severity convention of
`2026-07-17-error-severity-conventions-design.md` stands: this spec only says what the
exceptions that the macros do not throw become.

## Problem

- `TranslateException` read `typeid(e).name()`. A name containing "runtime_error" but not
  "invalid_argument" was `CosmoComputationError`, and every other `std::exception` was
  `CosmoSevereError`. The name is compiler-specific (`St13runtime_error` in the Itanium ABI,
  `class std::runtime_error` on MSVC). A `logic_error` subclass whose name contained
  "runtime_error" was a computation error [M].
- nanobind translators apply per `NB_DOMAIN`, not per function. The Cython core had chosen a
  handler per declaration: `except +raise_my_py_error` for the Cosmology, plain `except +` for
  the Bessel functions. To keep the second, the three Bessel functions caught their own
  exceptions and raised Python's built-ins through `RaiseAsBuiltin`, a copy of Cython's table.
  Their user-facing errors are `ValueError`s raised in `_bessel.py` before any C++ runs, so the
  table mattered only for a C++ failure behind those checks [C].
- `std::overflow_error`, `underflow_error` and `range_error` were severe. They report a
  computed number out of range, which can happen in part of a sampled parameter space only:
  by the governing rule, a computation error.

## The rule

`IsComputationError(const std::exception&)` in `include/errors.h` (defined in
`tools/common.cpp`). `TranslateException` applies it to every `std::exception`, the Bessel
functions' included:

| Exception | classy | Why |
|---|---|---|
| `std::runtime_error` and subclasses: `class_test`, overflow, underflow, range | Computation | correct code meets them for some parameters |
| `std::system_error` (a `runtime_error`): `std::thread`, `std::mutex` | Severe | the machine, not the cosmology |
| everything else: `invalid_argument`, `logic_error`, `domain_error`, `out_of_range`, `length_error`, `bad_alloc`, `bad_cast`, ... | Severe | the input's structure, the configuration, or a bug |
| not a `std::exception` | `SystemError` (nanobind's default) | none thrown [C] |

- **`bad_alloc` is severe**, although a size can depend on the parameters:
  - **One bug, one channel.** CLASS's sizes are `int`, so a size like 1/x usually goes
    negative or saturates first (`static_cast<int>(1e300)` is INT_MAX here [M]).
    `vector::resize` then throws `length_error`, and `new T[n]` with a negative n throws
    `bad_array_new_length`, which is a `bad_alloc`; a size that is merely too large throws
    `bad_alloc`. With `bad_alloc` severe, all three abort.
  - **A real memory limit is #395 again.** `ulimit -v` or SGE's `h_vmem` is fixed
    configuration, but whether it fires depends on the point's memory use. Cobaya with
    `stop_at_error: False` logs `CosmoComputationError` at debug level only
    (`cobaya/theories/classy/classy.py`) [C], so a rejected point would make a silent hole in
    the posterior.
  - A size that does depend on the parameters gets a `class_test` where it is computed.
- **`system_error`** comes from the thread pool (`tools/thread_pool.h`) and the mutexes. Only
  a failure to start the first thread reaches Python: a later one destroys a joinable thread
  during unwinding, which terminates (inferred from the standard, not measured).
- **`domain_error` stays severe:** nothing throws it [C]. It is a `logic_error`, and a rule
  for it can wait for a case.
- **`format_error` and `regex_error`** are `runtime_error`s, so computation errors [M].
  Nothing uses `std::format` or `<regex>` [C].
- nanobind's own exceptions never reach a translator: `nb::builtin_exception`
  (`nb::value_error`, ..., a `runtime_error`) and `nb::python_error` are handled first
  (`nanobind/src/nb_func.cpp`) [C, M].

**Retrying.** A catch that swallows exceptions and retries turns whatever it caught into
whatever it throws at the end. The shooting Jacobian in `fzero_Newton`
(`tools/evolver_ndf15.cpp`) caught `...` at the perturbed x, retried up to ten times, then
threw `runtime_error`: a bug in a shooting trial build was a rejected point. It now rethrows
every exception that is not `IsComputationError`. Structural errors still abort as before,
since the unperturbed F0 call is not wrapped and meets them first.

**Bundled.** Four invariants in `tools/reduced_collision_operator.cpp` throw `logic_error`
instead of `runtime_error`: `n_moments < 1` (the input already rejects it as severe in
`species/dncdm_inv_species.cpp`), the frozen basis's moment count, `AddRow` before `Reset`,
and the block size. The two scale-factor checks in `AddRow` stay computation errors. They are
written to catch NaN, and a NaN scale factor comes from a numerically failed background.

**Unchanged.** `_bessel_wkb` raises `CosmoSevereError` when `hyperspherical_WKB` returns
false, which it does only for K = 0, where WKB does not apply: an argument error.

## Alternatives rejected

- **CLASS's own exception types** (`ClassComputationError : runtime_error`,
  `ClassSevereError : invalid_argument`), with the translator catching only those and passing
  the rest to nanobind's default. A directly thrown `overflow_error` would become
  `OverflowError` and abort. Once the translator catches `std::runtime_error` as a base, the
  types add nothing.
- **The standard hierarchy alone**: `runtime_error` a computation error, `logic_error`
  severe, the rest to nanobind's built-ins (`bad_alloc` a `MemoryError`). For a sampler a
  built-in and `CosmoSevereError` are the same (Cobaya re-raises the one and does not catch
  the other), so the fall-through buys nothing but a second rule. It also makes
  `system_error` a computation error.
- **`bad_alloc` and `domain_error` as computation errors:** see above.

## Verification

- [M] `unittests/tools/errors_test.cpp` checks every row of the table, and that the macros'
  exceptions classify as their channel.
- [M] `unittests/tools/evolver_ndf15_test.cpp`: a `runtime_error` at the perturbed x is
  retried and Newton converges; `logic_error`, `invalid_argument`, `bad_alloc` and
  `system_error` propagate. On the old `catch (...)` it fails: the `logic_error` is swallowed
  and Newton converges.
- [M] A throwaway nanobind 3.1 module built like classy's core (`NB_STATIC STABLE_ABI
  NB_DOMAIN`), with this translator, throwing 36 kinds of exception from a function, a
  constructor and a method: the table above; nanobind's own exceptions untouched; types kept
  through `std::packaged_task`.
- [M] ctest 79/79. `test_hyperspherical.py` and `test_package.py` pass. `test_class.py`,
  `test_vectors.py`, `test_greybody.py` and the background and transfer column tests fail the
  same 21 tests as unmodified master built in a separate worktree (golden and reference
  comparisons), and pass the other 212.
- [C] Nothing in CLASS++ throws `overflow_error`, `underflow_error`, `range_error` or
  `domain_error` today, so no current run changes channel except through the shooting retry
  and the four invariants.
