# Scenario tests: every model, few settings each

**Status (2026-12-26):** built as described. Tags: `[M]` measured, `[C]` the code says so, `[?]` open.

## Problem

The scenarios of `test_class.py` run CLASS from end to end, in both gauges, and combine models with
outputs. They were a full product: every model with every combination of output, non-linear correction,
lensing, modes and tensor method. That grows too fast to add models, so few were added: massive
neutrinos, curvature, a scalar field, isocurvature modes and inflation. `[C]`

What the time went to `[M]` (CI of 2026-12-26 for levels 2 and 3, 2026-10-28 for Valgrind):

| | runs | that compute something | time |
|---|---|---|---|
| level 2, pull requests, against master | 1512 | 402 | 945 s |
| level 3, nightly, between the gauges | 2268 | 546 | 1100 s |
| Valgrind, wide | 1092 | 1092 | 3 h 40 min |

- Half of level 2 (487 s) repeats every model with two more tensor methods.
- The failures that Valgrind found recently did not need 1092 runs: an uninitialised index showed in 1076
  of them, a false alarm in all 114 of the narrow job. An access out of bounds in HMcode went unseen,
  since no scenario used HMcode.

## What was done

**One list, `python/scenarios.py`.** `MODELS` has an entry for every species type and for the inputs that
switch on code of their own (recombination, reionisation, BBN, primordial spectra, hierarchies). The
settings are separate. How the two meet depends on the occasion:

| | models | settings |
|---|---|---|
| level 0 and 1 (every push) | as before | as before |
| level 2 (pull requests) | all, and six combinations | three `KEY_SETTINGS`: lensed C_l and P(k) with halofit; tensors; number counts with HMcode |
| level 3 (nightly) | the same | and a third of `COVERING` each |
| Valgrind, wide | the same | one run in each gauge; LambdaCDM with all of `COVERING` |
| Valgrind, narrow | LambdaCDM, massive neutrinos | `COVERING`, alternating between the gauges |

`COVERING` is a short list of settings in which every pair of choices occurs, found greedily: most faults
of combined settings need two of them, not five. Tensor methods run with massive neutrinos and in a closed
universe, where they differ.

**A species without a scenario fails.** `test_scenarios.py` compares `MODELS` with the `kTypeName` of the
headers in `species/`.

**NaN fails.** The comparisons take two NaNs for equal, so each spectrum is now checked to be finite.

**AddressSanitizer and UndefinedBehaviorSanitizer** run every night on all of level 3 in both gauges, next
to Valgrind. They see accesses out of bounds on the stack and undefined arithmetic; only Valgrind sees reads
of uninitialised memory. Both hold back the push to CLASSpp_public. `detect_stack_use_after_return` is off: on
Linux it is on by default and makes a run ten times slower (22 s against 2.3 s `[M]`), so a pointer to the stack
of a function that has returned goes unseen.

**A carousel** (`carousel.yml`) runs 300 random combinations of two or three models every night, seeded by
the date. It finds old bugs in combinations nobody tried, not mistakes of the day, so it is a workflow of
its own and holds nothing back. A combination that CLASS refuses is reported as skipped, with the reason.

## Cost

Measured on ten processes of one thread each (Apple M3 Pro), so the sums compare the lists, not CI's
hours `[M]`:

| | runs that compute something | models beside LambdaCDM | sum of the run times |
|---|---|---|---|
| level 2 before | 402 | 5 | 2260 s |
| level 2 now | 252 | 51, and 6 combinations | 1690 s |
| level 3 now | 612 | the same | 1980 s |
| sanitizers | 1224 | the same | 8 min on eight processes, in the runners' container with the k sampling of the Valgrind job |
| carousel | 200 of 300 tried | | 4.7 min on ten processes |

The first level-2 run on CI took 1118 s, next to a nightly on the same server. The 85 scenarios it shares with
the run of 945 s took 1.95 times as long as there, so at that speed it is about 570 s. `[M]`

The wide Valgrind job has 203 inputs instead of 1092. In the container of the runners' compiler (arm64, 8 processes)
they take 16 s each, and a sample of 41 old ones 24 s `[M]`: an eighth of the time, or about half an hour on CI
instead of 3 h 40 min. The narrow job has 42 inputs instead of 114.

AddressSanitizer finds the bug of item 1 below when the fix is taken out, at the line that reads the wrong
column. `[M]`

Momentum grids and hierarchies are kept short in the models that integrate over momentum: the scenarios
test the code, not its convergence.

## What it found on the way

1. **`dr_psd` on its own read out of bounds in Newtonian gauge** (since #565): the change of gauge read the
   collision rate, a background column that exists only beside a decaying parent. P(k) was off by 2.5e15.
   Fixed here, with a case in `gauge_invariance_test.cpp`; AddressSanitizer names the line too. `[M]`
2. **The majoron's gauges differ**: by 2% in TT and 3% in EE at l < 10 for a mass of 1 eV, and by 10% in EE
   at l = 175 for 10 eV. Its perturbations are massless, as in Escudero & Witte, while the pressure of its
   background is not rho/3. Not changed; `gauges_differ()` leaves it out of the comparison. `[M]` `[?]`
3. **CDM and baryon isocurvature in Newtonian gauge is limited by the integration error**: in TT at l = 2,
   1% in LambdaCDM, 19% with ndf15 in place of rkdp45, and a factor of 140 with quintessence (7% at
   `tol_perturb_integration` = 1e-7). The synchronous gauge is within 0.2%. Not changed. `[M]`
4. **EMG at the H0 Olympics' parameters is accepted or refused depending on the output**: the guard against
   the parametric resonance finds 0.104 against its limit of 0.1 with `mPk` alone, and passes with `tCl`
   added, whose k grid misses the peak. Not changed; the scenario has a smaller lambda. `[M]`
5. With the default tolerance, C_L^phiphi of DRMD with self-interacting neutrinos differs by 3% between the
   gauges at L = 3500; at 1e-6 by 2e-4. The scenario sets the tolerance. `[M]`

## Rejected

- **A level 4.** The levels are nested products; what was missing is models, not a deeper product.
- **AddressSanitizer instead of Valgrind.** Uninitialised reads were found by Valgrind when
  AddressSanitizer was clean.
- **MemorySanitizer instead of Valgrind.** It finds the same class of errors at a lower cost, but needs clang
  with a C++ library built for it on the runners. Worth a look if Valgrind becomes the bottleneck again.
- **The carousel in the nightly workflow.** It would delay a release for a bug that is years old. Of 200 random
  combinations, 27 were refused and one failed, rightly: no h gives that model the asked angle of the
  sound horizon. `[M]` A red carousel has to be read, not only fixed.

## Left open

- The level-2 job compares with master, which has the bug of item 1: the three `dr_psd` scenarios fail there
  until this is merged. `[M]`
- Inputs without code of their own (a different value of an existing parameter) are not listed, and nothing
  checks that a new input gets a scenario; only species are checked.
