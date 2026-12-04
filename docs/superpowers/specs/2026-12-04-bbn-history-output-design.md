# The BBN history as an output table (2026-12-04)

**Status 2026-12-04:** built as designed on branch `bbn-history-output`. One change was made
during the build: `t` became cosmic time instead of the time since the solve started. The
history costs nothing measurable (section "Measured"), so it is always kept. Evidence tags: [M] measured
here, [C] the code says so, [?] no evidence. Harness: `benchmarks/bbn_history/time_solve.cpp`.
This is the `bbn_output` that section 9 of `2026-09-06-bbn-nuclear-network-design.md` promised
and that shipped instead as the precision parameter `bbn_history_file`.

**Code review 2026-12-04 (PR #534):** the sample grids now end exactly on tau_end. Without
-ffast-math, tau_end * i / (n - 1.0) rounded one ULP past it for 7 of 64 temperature ranges
at 400 rows [M]. ndf15 never wrote that point, so the history kept a zero last row, and its
z column with it. The weak-rate table had the same fault before this work: its last node
kept the starting T_nu, which moved Y_p by more than 1e-8 at 455 nodes [M]. The default
build uses -ffast-math, which rounds the other way, and that is why neither had shown up.
`bbn_solver_test` covers both in a build with `CLASS_FAST_MATH=OFF`. The new
`test-bbn-output` checks `write bbn` end to end.

## The problem

The solved network (`YHe = network`) evolves the abundances of nine nuclides, the neutrino
temperature, the time and eta from T9 = 100 to T9 = 0.01. Only the end point reached the rest
of CLASS: Y_He and the derived parameters D_H, He3_H, Li7_H, Li6_H and eta10. The history went
to a file, and only if the precision parameter `bbn_history_file` named one [C]:

* `SolveBbn` wrote the file itself, so the path ignored `root` and the `OutputModule`;
* the buffer that held the rows was the solver's scratch space, sized only when a file was
  named and thrown away when the solve returned, so classy could not reach it;
* the file had T9, t and the nine Y_i, but not the neutrino temperature, which the network
  has evolved since the varying-electron-mass work (2026-11-28) [C].

Every other table follows one pattern: the module builds an `OutputTable`, the `OutputModule`
writes `<root>xxx.dat` when `write xxx` is on, and classy's `get_xxx()` returns the same table as
a dict. BBN should too.

## The design

* **The solver always keeps the history.** `BbnResult` carries an `OutputTable` with
  `history_rows` (400) rows, evenly spaced in ln T, filled from the last pass of the
  composition loop. Nothing in `BbnInput` asks for it, so `history_file` is gone.
* **Its columns are the state vector, in CLASS units:**
  * `z`: from the scale factor. After T9_final (0.86 keV) the pairs are gone and T_g a is
    constant, so 1 + z = (T_final / T_cmb) a_final / a.
  * `t [s]`: cosmic time. The solver counts time from its start, so the table adds
    1/(2H) there (0.010 s at T9 = 100, radiation domination). Without that, the old file's
    t started at 0, which a log-time plot cannot show. The muons, which the solve leaves
    out, make the offset uncertain by an estimated 1e-4 s or less [?]. `time_final` in the
    result still counts from the start.
  * `T_g [K]`: the photon temperature, the integration variable.
  * `T_nu/T_g`: the common temperature of the three Standard-Model neutrinos, against the
    photons. It starts at 1 and ends near (4/11)^(1/3), above it by the heating [C].
  * `eta`: n_b/n_g, which falls while the pairs heat the photons and ends at eta10 / 1e10.
  * `Y_n`, `Y_p`, `Y_D`, `Y_T`, `Y_He3`, `Y_He4`, `Y_Li6`, `Y_Li7`, `Y_Be7`: n_i/n_b.

  Its header notes say what Y_i and T_nu are, and that values below the evolver's absolute
  floor (1e-15) are noise and can be slightly negative. That warning was in the old file.
* **`ThermodynamicsModule` keeps the table** and returns it from `GetBbnOutputTable()`.
* **`write bbn = yes`** writes `<root>bbn.dat` through the `OutputModule`.
* **classy's `get_bbn()`** returns it as a dict of arrays, like `get_thermodynamics()`.
* **Only the network has a history.** The sBBN table and a typed Y_He have none.
  `write bbn` with any `YHe` but `network` is refused when the input is read, and so is
  `get_bbn()` (`CosmoSevereError`), in the same way as `D_H` (guards must fail, not skip).
* **`bbn_history_file` is removed.** Unread keys are an error since #464, so an old `.ini`
  that still sets it stops with an error instead of silently writing nothing.

## Rejected

* **Keep the history only on request** (a flag in `BbnInput`, set by `write bbn` or by classy).
  This would make the history cost nothing when no one asks for it. But classy cannot know
  before `compute()` whether `get_bbn()` will follow, so it would need a recompute or a
  parameter, and the saving is within the noise (next section). The stated threshold was
  that the history is always stored if it costs less than 10% of the solve.
* **Return raw arrays and name the columns in `ThermodynamicsModule`.** The solver knows its
  state vector, and the unit test should check the table that CLASS actually writes.
* **A running N_eff column.** (8/7)(11/4)^(4/3) rho_nu/rho_g is N_eff only once the pairs are
  gone. Before that it is not a meaningful quantity. `T_nu/T_g` holds the same information
  without that trap.

## Cost

`SolveBbn` at the CLASS defaults is about 30.5 ms on this laptop (on AC power, M-series, one
thread) [M]. On master, the history to `/dev/null` (fill + `fprintf`) cost +0.6% to +5% at the
median over three rounds of 40 solves. The run-to-run noise was about 3% [M]. The evolver does
not step to the sampling points: ndf15 interpolates to them [C].

## Measured

* **Cost [M]:** the branch, which always keeps the history, against master, which keeps
  none, in four interleaved rounds of 40 solves on the same laptop: -3.1%, -2.8%, -3.1%
  and +4.3% at the median. Taken over all four rounds the branch is 1.2% faster, which
  is noise. The history costs nothing measurable.
* **The table [M]** (`bbn_solver_test`, at omega_b = 0.02242):
  * baryon number sum_i A_i Y_i = 1 holds to 7.7e-12 at worst over the 400 rows
    (rtol 1e-8);
  * the last row is the reported end state to 1e-12. ndf15 interpolates the last sample
    a hair away from its final step, and only Y_n (1e-16, below the absolute floor) moves,
    by 1.6e-14 of itself;
  * N_eff from the last row's T_nu/T_g matches `neff_standard` to 1e-10;
  * t is 0.0099-0.0101 s at T9 = 100 and 1.32 s (MeV/T)^2 to 1% at T9 = 0.01, the
    textbook values before and after the pairs annihilate;
  * the growth of T_g a over the table matches the pre-pass's `aT_ratio` to 8.7e-9. The
    pre-pass has no network, so this is the baryons' share of the plasma.

## Verification

* `bbn_solver_test` (`test_history_table`) checks:
  * the columns and their 400 rows, from T9 = 100 to 0.01, with T and z falling and t rising;
  * t against the textbook values, and z against T_final / T_cmb at the end;
  * T_nu/T_g = 1 at the start, and the N_eff its last row implies against `neff_standard`;
  * eta at the end against eta_final;
  * the last row's abundances and D/H against the reported ones;
  * baryon number in every row;
  * that `history_rows` < 2 is refused.
  The tolerances and measured values are in "Measured".
* classy: `get_bbn()` on a network run returns the table, whose last row agrees with
  `D_H`; it is refused on the default table run; the dict is the caller's own copy.
* `write bbn = yes` writes `<root>bbn.dat`; refused with `YHe = BBN`.
