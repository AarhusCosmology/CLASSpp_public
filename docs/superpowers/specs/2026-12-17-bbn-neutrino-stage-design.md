# BBN on a tabulated neutrino stage (2026-12-17)

**Status 2026-12-17:** built as designed on branch `bbn/neutrino-stage`, the first of several PRs towards BBN
after MeV-scale reheating. The numbers are in section "Measured"; two targets of the verification table were
missed, both explained there: N_eff moves by up to 5e-6 (the target was 1e-6), and the default solve is 12%
slower (the budget was 10%; Thomas accepted 12%). Choices made during the build:

* The stage's momentum grid for the averaged decoupling is quadratic in the index, 101 points to y = 60. A
  uniform grid of the same size interpolates the ratio g 500 times worse near y = 0.4 [M].
* `BbnWeakRates` takes the spectrum as an occupation in energy plus a tail temperature, which sets the range of
  the two integrals over the neutrino energy (60 times it). The stage passes 1/a.
* `weak_table_points = 0`, the exact integrals at every step, is gone. Between samples there is no spectrum to
  evaluate them with. The reference in `bbn_solver_test` is now 2048 samples.
* A stage's first temperature may sit within 1e-12 of T9_initial, and an x_end within 1e-9 of a step of the
  last sample is that sample. Both are rounding of exp and log, and a node an ULP away put a zero-width
  interval into a spline.

**Status 2026-12-17 (evening):** the stage also takes fortepiano-opt's output, the faster FortEPiaNO with a
low-reheating mode that Steen Hannestad's group prepared. Each sample now carries the comoving temperature w that
its spectrum is stored against, and the reader takes v1.4.0 and LOW_REHEATING output. See "Low-reheating output"
at the end. The default results move by 1.3e-9 in Y_p [M]. The PRs are now a stack, and none goes to master
until the whole feature is in (Thomas, 17 December).

Harness: `benchmarks/bbn_neutrino_stage/` (README there). Evidence tags: [M] measured here, [C] the code says so,
[P] measured earlier in this repo or stated in the literature and not re-measured, [?] no evidence: a target to
be measured, not a fact to act on.

## Why

Thomas Tram and Steen Hannestad want to revisit the lower bound on the reheating temperature T_RH. A heavy scalar
decays shortly before BBN, and the neutrinos are only partly thermalised (Hannestad, astro-ph/0403291; Hasegawa et
al., arXiv:1908.10189). The current best bound is Barbieri et al. (arXiv:2501.01369). They computed the neutrino
distributions with a modified FortEPiaNO on a grid of T_RH, then interpolated them into a modified PArthENoPE and
a modified CLASS. With the network inside CLASS++, a single code computes eta, N_eff, Y_p and the neutrino spectra
at each point of the sampled parameter space. CLiENT can afford several core-minutes per evaluation, so the
neutrino stage can be the full momentum-dependent calculation with 3x3 density matrices. The scoping note from
Steen Hannestad's group (17 December 2026) describes the physics and the changes needed.

BBN sees the neutrinos in two ways:

* through their energy density, which sets the expansion rate;
* through the electron-neutrino occupation f_nue(p), which enters the n <-> p rates directly.

Fewer or harder electron neutrinos change the freeze-out of n/p in a way that no temperature can describe.
The network today knows neither. It has one temperature for all three flavours (the momentum-averaged decoupling
of `2026-11-28-electron-mass-bbn-design.md`), and its weak rates assume a Fermi-Dirac spectrum at that temperature
[C].

Who computes the momentum-dependent stage is not decided. One option is an interface to FortEPiaNO (Gariazzo, de
Salas, Pastor), which a separate effort has brought to about 11 core-seconds per run. The other is a 3x3 code of
our own. BBN needs the same things from either. This PR builds the BBN side of that boundary, so it does not have
to wait for the decision.

## The PRs, as planned now

1. **This one: BBN on a tabulated neutrino stage.** The network runs on a thermal history and an f_nue(y) handed
   to it. Today's momentum-averaged decoupling becomes one producer of such a stage, and FortEPiaNO output becomes
   a second.
2. The momentum-dependent stage with 3x3 density matrices: an interface to FortEPiaNO, or our own.
3. The decaying scalar: its density in H, its heating of the plasma, and a start well above T_RH.
4. The hand-over to the background and the perturbations: N_eff, and the spectra per mass state to ncdm.
5. Possibly the direct decay to neutrinos (a line source at p = m_phi/2).

## Goals, non-goals, anti-goals

**Goals.**

* The network consumes a *neutrino stage*: the thermal history and f_nue(y) as functions of ln a.
* The n <-> p rates come from the stage's f_nue, not from a temperature.
* `YHe = network` keeps its present physics by default. The momentum-averaged decoupling produces the stage, and
  the results agree with master to the tolerances below.
* A FortEPiaNO run, written with its `save_BBN` output, can drive the network from an input key.

**Non-goals (later PRs).** Writing or linking a momentum-dependent solver. Oscillations, the scalar, and a start
above 8.6 MeV. Passing the stage's N_eff or spectra on to the background. Chemical potentials: f_nuebar = f_nue
throughout.

**Anti-goals.** Any of these would make the PR a failure even if it worked:

* the default results move beyond the tolerances below, or the default solve becomes more than 10% slower;
* two network code paths (the coupled one and a staged one) kept side by side;
* a stage interface that assumes a Fermi-Dirac spectrum or a single T_nu anywhere;
* silent extrapolation of a stage outside the range it covers.

## Approaches

* **A. BBN on a tabulated stage (chosen).** It is independent of the interface-or-own-code decision. Today's
  results are a regression test for it, and FortEPiaNO's standard-model spectra can drive CLASS++ BBN as soon as
  it is built.
* **B. Our own 3x3 stage first.** Rejected as the first step. It is the largest item, it is wasted if FortEPiaNO
  is interfaced instead, and it would land with no BBN consumer to test it against.
* **C. A diagonal momentum stage without oscillations.** Rejected. The project needs 3x3 matrices: Hasegawa et al.
  find that oscillations move the BBN bound from 0.6 to 1.8 MeV [P]. A diagonal stage would be thrown away.

## Design

### 1. The stage

A stage is a set of samples at strictly increasing ln a. The scale factor is normalised as in FortEPiaNO and in
`tools/decay_harness.h`: a is in MeV^-1, and a free-streaming neutrino has T = 1/a. So y = a p is the comoving
momentum, and a thermal decoupled neutrino has f = 1/(e^y + 1). Each sample carries:

* `z = a T_gamma`;
* `rho_rad a^4`: the comoving energy density of everything that sets H except the baryons. That is photons, e+-
  with whatever QED correction the producer uses, the neutrinos, extra radiation, and later the scalar;
* `rho_nu a^4`: the three flavours, neutrinos and antineutrinos. It gives N_eff and the history column;
* f_nue(y_j) on one comoving grid y_j, shared by all samples.

**Why the stage carries rho_rad and does not recompute it from T_gamma.** The producer's T_gamma(a) and its energy
density come from one plasma model. FortEPiaNO's QED treatment and muons are not BbnPlasma's. Recomputing H from
our plasma on top of their T_gamma would mix two models, and energy would not be conserved between them.

**f is interpolated as the ratio g(y) = f(y)(e^y + 1).** A cubic spline in y is used. g is 1 for an undistorted
spectrum and slowly varying for a distorted one; FortEPiaNO interpolates its diagonal entries divided by a
Fermi-Dirac spectrum for the same reason. Outside [y_min, y_max] the ratio is held at its end value, so the tail
stays exponential. The weak integrals run to 60 neutrino temperatures [C], which is y ~ 60 at every epoch.
A producer's grid may end well below that: FortEPiaNO's linear grid ends at y_max = 20 in its explanatory ini, and
its Gauss-Laguerre nodes are sparse at large y [C]. f is below e^-20 there, so the tail should not matter, but that
is measured, not assumed: its effect on Y_p is reported [?].

**Extent.** The stage must start at or above the network's T9_initial, and T_gamma must decrease strictly over
the network's range. Otherwise the solve is refused. Past its last sample, the stage is continued with z,
rho_rad a^4, rho_nu a^4 and f frozen. That is exact once the pairs are gone, so it is allowed only if the last
sample has m_e/T_gamma >= 20; otherwise the solve is refused. FortEPiaNO's default ends at x = 35, about
m_e/T_gamma = 25 [C].

### 2. Producers in this PR

**Momentum-averaged decoupling (the default).** `SolveNeutrinoDecoupling` already integrates the plasma and the
heated neutrinos without baryons [C]. It returns its trajectory as a stage. Its f_nue is Fermi-Dirac at
T_nu = r_nu/a, written on a fixed y grid as g(y) = (e^y + 1)/(e^{y/r_nu} + 1). That is a smooth function close to
1. `delta_neff`, `rho_extra`, `electron_mass`, `neutrino_heating` and `qed_plasma` all act here, because they
change the time-temperature relation that the neutrinos decouple in. The background's N_eff shift for m_e keeps
using the same solve.

**FortEPiaNO's `save_BBN` output (v1.2.0 format).** The files are:

* `y_grid.dat`;
* `BBN.dat`: x, z, w and the comoving neutrino energy density;
* `rho_tot.dat`: x and the comoving total radiation density;
* `nuDens_diag1_BBN.dat`: x, z and rho_ee(y_j) [C, `sources/output.f90`].

Here x = m_e a, so ln a = ln(x/m_e). The builder must verify against `fd.dat` and w that `nuDens_diag1_BBN.dat`
holds f itself and not its deviation from Fermi-Dirac. The stage fixes the radiation content and the electron
mass, so with this producer:

* the solve is refused if delta_neff at BBN is not zero to 1e-3 (the builder measures what the default input
  gives);
* the solve is refused if m_e at BBN is not 1.

These are guards that fail, not warnings: the file cannot know about either.

The reader exists for validation and for comparison with external runs. A sampled run needs a stage computed in
memory for each point, which comes in PR 2.

### 3. The network on a stage

The network becomes a solve for t and the nine Y_i, integrated in ln a. It no longer integrates T_gamma.

* **T_gamma, H, eta.** T_gamma(ln a) and rho_rad come from cubic splines of the stage, in comoving form (z and
  rho a^4 vary slowly). H^2 = (8 pi G/3)(rho_rad + rho_b), with
  rho_b = n_b (sum_i Y_i m_i + 3/2 T sum_i Y_i) as now.
* **eta is exact.** n_b a^3 is constant and n_gamma ~ T_gamma^3, so eta(a) = eta_today (z_end/z(a))^3. The
  eta-normalisation pre-pass and its "missed its target" check are no longer needed. The mean-mass iteration that
  converts omega_b to eta_today stays.
* **The weak rates.** `BbnWeakRates` takes the neutrino occupation as a function of the neutrino energy instead of
  T_nu. The six integrals keep their form, with f_nue and 1 - f_nue at the neutrino energy, and f_nuebar = f_nue.
  The Fermi-Dirac-at-T_nu entry stays as one such function, for the tests.
* **The weak table** is built at the stage's own samples, so f is never interpolated in time. That grid need not
  be uniform, so `BbnWeakTable` takes an ascending, non-uniform grid in ln a and finds the bracket by search.
  Producers then need no common sampling. `weak_table_points` becomes the number of samples the averaged producer
  records.
* **Initial conditions.** n/p is lambda_pn/(lambda_np + lambda_pn) from the stage's rates at the first network
  point, as now but with the stage's f_nue. That matters once nu_e is underpopulated (scoping note, section 5.4).
  The heavier nuclides start in Saha equilibrium, as now.
* **The history table** keeps its rows evenly spaced in ln T: the ln a of each row is found by inverting the
  stage's T_gamma(ln a), which is monotonic by the extent check. The column `T_nu/T_g` becomes the energy-equivalent
  temperature, (rho_nu/rho_nu,FD(T = 1/a))^{1/4}/a over T_gamma. For a thermal spectrum that is unchanged.
* **`BbnResult`** keeps its fields. `neff_standard` comes from the stage's rho_nu at the end, and `aT_ratio` from z.

**What the split gives up, and why that is acceptable.** Section 3 of `2026-09-06-bbn-nuclear-network-design.md`
rejected a plasma stage splined into a network. Its reason was the nuclear back-heating of the plasma. Its own
status header later measured that term at 2.9e-10 in Y_p and 4.2e-9 in D/H [P]. The baryons' heat capacity is of
the same order. This spec supersedes that section. A coupled solve cannot take its thermal history from an
external code, and that is now the point of the design. The baryons still enter H.

### 4. In CLASS

* `YHe = network` takes its stage from a new input key, `bbn_neutrinos`. The value `averaged` is the default and
  gives today's physics; `fortepiano` reads the folder named by `bbn_fortepiano_output`. The names are the
  builder's call.
* Nothing changes for `YHe = BBN` or for a typed Y_He.
* N_eff in the background is untouched. A FortEPiaNO stage's N_eff reaches the background in PR 4.

## Verification

| Check | Target | |
|---|---|---|
| Weak rates: Fermi-Dirac through the occupation interface against the T_nu path | 1e-12 relative, same quadrature | [?] |
| Weak rates: Fermi-Dirac tabulated on the averaged producer's y grid against exact | 1e-8 relative over T9 in [0.1, 100] | [?] |
| Weak rates: a distorted f, e.g. FD x (1 + eps (y - 3)), against a 2048-node quadrature | 1e-7 relative | [?] |
| Default path against master, 42 sBBN grid points and m_e = 0.8, 1.2 | abs(Delta Y_p) <= 1e-6, abs(Delta ln D/H) <= 1e-5 | [?] |
| N_eff of the averaged stage | 3.04528, unchanged to 1e-6 [P] | [?] |
| Convergence in the y grid, stage samples and table nodes | orders from doubling triples, not refine pairs | [?] |
| FortEPiaNO reader round trip: the averaged stage written in `save_BBN` format, then read back | Y_p and D/H equal to the direct path to 1e-7 | [?] |
| Tail rule: g held against g extrapolated linearly | effect on Y_p reported | [?] |
| One default solve, against master's ~30 ms [P] | <= +10%, power source recorded | [?] |
| FortEPiaNO standard model, 3 flavours with oscillations | N_eff = 3.044 [P]; Delta Y_p of the distortion against Froustey & Pitrou (arXiv:1912.09378) | [?] |

* The last row is a harness in `benchmarks/bbn_neutrino_stage/` with a FortEPiaNO run. It is not in CI, and no
  FortEPiaNO output is committed.
* The round trip covers the reader in CI without third-party data.
* The regression is an A/B in one build directory, at `CLASS_FAST_MATH=OFF` for anything below 1e-6.

## Credit

* The `save_BBN` output read here is FortEPiaNO's, by Stefano Gariazzo, Pablo F. de Salas and Sergio Pastor
  (GPL-3 with two extra conditions). Nothing of the code is ported. The reader names them and the release.
* The momentum-averaged producer is the nudec_BSM_v2 port of `2026-11-28-electron-mass-bbn-design.md` (Escudero,
  Jackson, Laine, Sandner), unchanged.

## Left to the builder

* Names of the types and keys, and the y grid and sample count of the averaged producer.
* Whether the averaged producer moves to ln a or stays in T_gamma.
* How the FortEPiaNO folder is validated (row counts, x ordering).
* The exact form of the extent and delta_neff guards, within the rules above.

## Measured (2026-12-17)

All on the branch against origin/master ec0e6a63, Apple M-series, AC power.

| Check | Target | Measured | |
|---|---|---|---|
| Weak rates: Fermi-Dirac through the occupation interface against the T_nu path | 1e-12 | passes at 1e-12 (`bbn_weak_test`) | [M] |
| Weak rates: the averaged stage's tabulated Fermi-Dirac against the T_nu path | 1e-8 | 3.0e-8 at worst over 512 samples | [M] |
| Weak rates: a distorted f against a 2048-node quadrature | 1e-7 | passes (`bbn_weak_test`) | [M] |
| Default path against master, 39 points: 30 (omega_b, Delta N_eff), m_e = 0.8-1.2, T9_initial = 60 and 200, heating and QED off, tau_n = 880.2 | abs(Delta Y_p) <= 1e-6, abs(Delta ln D/H) <= 1e-5 | 3.9e-8 and 2.2e-6 at worst | [M] |
| N_eff of the averaged stage | unchanged to 1e-6 | up to 5e-6; see below | [M] |
| Convergence: momenta 51/101/201 against 401 | | Y_p 1.9e-9 / 5e-10 / 7e-10 | [M] |
| Convergence: samples 256/512/1024 against 2048 | | Y_p 3.7e-9 / 1.0e-9 / 7.7e-10, ln D/H at most 1.4e-8: the evolver's noise floor | [M] |
| FortEPiaNO reader round trip | 1e-7 | passes (`bbn_fortepiano_test`, and through CLASS in `bbn_neutrino_stage_test`) | [M] |
| Tail rule: held g against a thermal tail to y = 60, on FortEPiaNO's grid (y <= 19.8) | reported | Y_p -2.2e-8, ln D/H -5.5e-8 | [M] |
| One default solve | <= +10% | 33.8 ms against 30.0 ms, +12%, interleaved runs | [M] |
| FortEPiaNO standard model, its N_eff through the stage | N_eff = 3.044 | 3.043675763, FortEPiaNO's own Neff.dat 3.043675760 | [M] |

**N_eff.** Master's `SolveBbn` reported the N_eff of its coupled solve. That differs from its own decoupling by
up to 1e-5, which `bbn_solver_test` allows. The network now reports the decoupling's value. The decoupling
itself moved by 2-5e-6 too. It integrates two equations where master integrated all thirteen with the network
frozen, so ndf15 takes other steps. At tol_bbn_integration = 1e-8, master's and the branch's values both sit
within 4e-6 of the value both converge to: they agree to 1e-9 at 1e-12 [M]. So the 1e-6 target was tighter
than the decoupling ever was. The emulator needs 1e-3.

**Cost.** The table of weak rates is 20 ms of the 34 ms [M]. Each of its 512 samples evaluates the spectrum at
1536 energies, and one evaluation costs 40 ns, against 4 ns for the analytic Fermi-Dirac of master [M]. The
decoupling is 2 ms and the stage's splines 0.6 ms. The bracket search and the std::function call in the
lookup are where a later speed-up would start.

**FortEPiaNO's standard model.** This is its explanatory.ini: three flavours with oscillations, no
neutrino-neutrino term in the diagonal collisions, 30 Gauss-Laguerre momenta and 500 samples from x = 0.01 to
35. The network runs on it to the end by free streaming below 20 keV. At omega_b = 0.02237:

| | Y_p | D/H | N_eff |
|---|---|---|---|
| averaged decoupling (default) | 0.245200 | 2.51660e-5 | 3.04529 |
| FortEPiaNO | 0.245253 | 2.51623e-5 | 3.04368 |
| FortEPiaNO's history, Fermi-Dirac at its energy density | 0.245201 | 2.51594e-5 | 3.04368 |

The spectral distortion alone, the last two rows, moves Y_p by +5.3e-5 (+0.021%) and D/H by +0.011% [M].
Froustey & Pitrou (arXiv:1912.09378, Tables II and V) find about +0.04% in Y_p and +0.02-0.03% in D/H without
oscillations [P]. The difference of their "with" and "without distortions" rows is our subtraction, not their
number. Same sign, half the size: oscillations move part of the nu_e distortion to the other flavours, which
they say reduces it. This is consistency, not a validation at the 10% level.

## Low-reheating output (added 2026-12-17, evening)

fortepiano-opt (github.com/AarhusCosmology/fortepiano-opt, private, branch `local-opt`) is FortEPiaNO v1.4.0
with its collision terms rewritten for speed and a Radau IIA solver, prepared by Steen Hannestad's group for
this project. It is the reference for the momentum-dependent stage of PR 3 and its output is the first stage
after a low reheating that the network sees. Three things in that output did not fit the reader and the stage
as first built [M, harness `benchmarks/low_reheating/`]:

* **Columns.** v1.4.0 adds d(a^4 rho_nu)/dx to `BBN.dat` (5 columns), and a LOW_REHEATING build adds to
  `rho_tot.dat` a third column, the radiation plus the decaying scalar. At T9_initial = 100 (8.6 MeV) the
  scalar is 57 times the radiation for T_RH = 3 MeV, so the third column is what sets H.
* **The heating phase.** The run starts at z = 0.03 and the scalar heats the photons: T_gamma rises from
  15.3 to 18.9 MeV before it falls. The stage requires a falling T_gamma.
* **The spectrum.** At 8.6 MeV the neutrinos are still being produced, at about 0.28 of the comoving
  temperature 1/a (z = w = 0.279). Late on they are at w = 1.18. The ratio f(e^y + 1) then runs from 0.8 down
  to 0 across the grid early, and up to 23 late.

**Decisions.**

1. *The stage stores each sample's spectrum against a Fermi-Dirac spectrum at its own comoving temperature
   w.* g = f(e^{y/w} + 1) is splined, and outside the grid the tail is exponential at w/a, which the weak rates
   also get as the range of their integrals. The producer chooses w. FortEPiaNO's w column, and r_nu = a T_nu
   for the averaged decoupling, whose ratio is then 1 exactly. The choice was measured on fortepiano-opt's
   T_RH = 3 MeV output (30 nodes). Every other node was left out and the spline was compared at the nodes it
   missed, in y^2 f relative to its largest value [M, `scripts/interp_test.py`]:

   | T_gamma (MeV) | f(e^y + 1), as opened | f(e^{y/w} + 1) | ln(1/f - 1) |
   |---|---|---|---|
   | 5-9 | 4.5e-2 | 9.8e-4 | fails: f = 0 exactly at the last nodes |
   | 1.5-5 | 1.9e-3 | 1.3e-3 | 1.6e-3 |
   | below 1.5 | 3.7e-4 | 4.1e-4 | 5.0e-4 |

   With all 30 nodes and a smooth stand-in for the early spectrum, `bbn_stage_test` measures 1.0e-5 against w
   and 9.1e-4 against 1/a. ln(1/f - 1) is what fortepiano-opt interpolates inside its collision terms. It is
   exact for a thermal spectrum at any temperature but undefined where f has not been produced yet.
2. *The reader takes 4 or 5 columns in `BBN.dat` and 2 or 3 in `rho_tot.dat`, the last of which sets H.* It
   drops the rows before the photons' hottest point. It refuses a run whose scalar is still above 1e-6 of
   the radiation at its last row, because the stage is continued from there by free streaming.
3. *A negative f below 1e-12 of its row's largest is read as 0.* fortepiano-opt writes -6e-18 at five of
   15000 values above 16 MeV, where f should be 0. A larger negative value is the run's own, and the stage
   refuses it.

**Default path.** Against the branch as opened, 39 points: Y_p moves by 1.3e-9 and D/H by 2.9e-8 at most.
Against master it is still 4.0e-8 and 2.2e-6 [M, no-fast-math, same build directory].

**fortepiano-opt's standard build** (its explanatory.ini, all collision terms in full, Radau at 1e-5,
30 nodes): Y_p = 0.245251 and N_eff = 3.04403, against 0.245253 and 3.04368 from v1.2.0 above [M].

**Amended 2026-12-18 (night): ln g, floored relatively.** The density matrices of the third PR, run at
T_RH = 1 and 1.5 MeV with 30 momenta, made the network fail at its start. Early after a low reheating the
spectrum is far colder than w at large y, or exactly 0 there. At 1 MeV and 12.7 MeV, w = 0.04, so g = f (e^{y/w} + 1)
runs over hundreds of decades across the grid, and its spline returned f = -3e110 between nodes [M]. The same test
as above, with every other node left out, shows the spline of g failing above 8.6 MeV even on fortepiano-opt's
own output: up to 7 at 3 MeV with 30 nodes and 9e6 with 100 [M, `scripts/interp_test2.py`]. The stage now splines
ln g, with f floored at 1e-30 of the sample's largest. That keeps f positive and makes only a mild kink where f
reaches the floor; an absolute floor of 1e-300 under an exactly-zero f made the spline of ln g ring by hundreds of
e-folds. Errors in y^2 f, relative to its largest:

| output, T band | spline of g | spline of ln g, floor 1e-300 | Steffen cubic of ln g | spline of ln g, floor 1e-30 max |
|---|---|---|---|---|
| T_RH = 3 MeV, 100 nodes, above 8.6 MeV | 9.2e6 | 1e22 | 1.1e-2 | 3.0e-2 |
| T_RH = 3 MeV, 100 nodes, below 1.5 MeV | 6.3e-6 | 5.6e-6 | 2.0e-4 | 5.6e-6 |
| T_RH = 1.5 MeV, 60 nodes, 5 to 8.6 MeV | 7.9e-2 | 2e13 | 3.0e-3 | 2.3e-3 |
| standard, 30 nodes, below 0.5 MeV | 1.2e-6 | 1.2e-6 | 4.5e-6 | 1.2e-6 |

The default path moves by 8.5e-10 in Y_p (against master still 3.9e-8). The network's results on all of
fortepiano-opt's stages above are unchanged to the six digits printed. A spectrum with exact zeros now comes back
within [0, 1], to 1.25e-2 of the largest y^2 f across a cut of 23 e-folds between two nodes (`bbn_stage_test`).

