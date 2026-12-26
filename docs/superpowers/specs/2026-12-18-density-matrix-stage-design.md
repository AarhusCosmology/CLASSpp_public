# The neutrino density matrices after a low reheating, in C++ (2026-12-18)

**Status 2026-12-18 (night, 23:30):** built on branch `bbn/density-matrix-stage`, draft PR #541, stacked on
`evolver/radau5` (PR #540), which is stacked on `bbn/neutrino-stage` (PR #538). Thomas Tram asked for this the
evening before: our own 3x3 code, in C++, so that CLASS++ does not depend on Fortran. He was asleep while it was
built, so the decisions are the builder's, each with its reason.

All of FortEPiaNO's default physics is in and agrees with fortepiano-opt to about 1e-6 in N_eff (milestones
below). radau5 has an analytic Jacobian. CLASS runs it with `bbn_neutrinos = density_matrix` and
`bbn_reheating_temperature`. With 60 momenta a point takes about 100-120 s, as fortepiano-opt does; with 30, 9 s (fortepiano-opt 10 s). Open:
speed (decision 10), threads, the mixing parameters as CLASS keys, and handing N_eff and the spectra to the
background (the fourth PR of the plan). Evidence tags: [M] measured here, [C] the code says so, [P] stated
elsewhere and not re-measured, [?] no evidence yet.

## Why

The neutrino stage of PR #538 runs the BBN network on any thermal history and electron-neutrino spectrum. After
a low reheating these come from the neutrino density matrices on a momentum grid, with oscillations, and with the
decaying scalar in the expansion. FortEPiaNO (Gariazzo, de Salas and Pastor, arXiv:1905.11290; Bennett et al.,
arXiv:2012.02726) computes them. fortepiano-opt, Steen Hannestad's group's faster copy (github.com/
AarhusCosmology/fortepiano-opt, private, branch `local-opt`), takes about two minutes per point with 60 momenta
and all collision terms in full [P]. Linking it would bring Fortran, a second OpenMP runtime and a compile-time
switch for the low-reheating mode into the wheels. Its plasma model is also not BbnPlasma. This builds the same
physics natively. FortEPiaNO's own equations (its notes/fortepiano.tex) are the specification, and
fortepiano-opt is the reference to measure against.

## Sources

* The equations: FortEPiaNO's notes, sections "Equations" (H_eff, drho/dx, dz/dx), "FTQED corrections",
  "Collision integrals" (I_sc, I_ann, I_nunu, I_nunubar, the Pi and D functions, the F and Phi functions),
  "Low reheating" (Gamma_phi = 3H(T_RH), drho_phi/dx, the initial rho_phi and t), "Solver and initial
  conditions" and "Momentum grid" (truncated Gauss-Laguerre nodes, y < y_max).
* The code that implements them: fortepiano-opt `sources/equations.f90` (`derivatives`, `dz_o_dx`,
  `drhoy_dx_fullMat`), `interactions.f90` (collision integrands and the fast kernels), `ftqed.f90`,
  `cosmology.f90`. FortEPiaNO is GPL-3; CLASS++ is GPL-3. Where code is ported its authors are credited in
  the file, and its README asks to be cited.

## Decisions

1. **FortEPiaNO's variables.** x = m_e a, y = a p, z = a T_gamma, w = a T_nu (its effective neutrino
   temperature, evolved like z with relativistic electrons), and for the low reheating the scalar's comoving
   density. Per momentum node there are 9 reals: the three diagonal entries divided by the Fermi-Dirac spectrum
   at T = 1/a, and the real and imaginary parts of the three off-diagonal ones. The same variables make every
   intermediate quantity comparable with FortEPiaNO's. The stage's w (PR #538) is this w.
2. **FortEPiaNO's momentum grid**: truncated Gauss-Laguerre nodes below y_max = 20, the collision integrals
   as two-dimensional Gauss-Laguerre sums on the same nodes. The nu-e terms then need no interpolation; the
   nu-nu terms need rho at y4, interpolated as in fortepiano-opt (log-linear, its NUNU_INTERP_MODE 1).
3. **radau5 (PR #540) as the solver**, first with numjac, then with an analytic Jacobian. fortepiano-opt
   measured that DLSODA stalls on this system and is 2e-4 off in N_eff at 1e-6, and that Radau is not [P].
4. **Milestones, each checked against fortepiano-opt run with the same terms switched off**, so that every
   difference has one place to look.
5. **Variables scaled to O(1), and abstol = 1.** The diagonal entries are FortEPiaNO's rho_aa / f_eq (after a
   reheating with a hotter f_eq: last section). The off-diagonal entries are divided by f_eq too, where
   FortEPiaNO keeps them raw. With radau5's weights
   max(|y|, abstol), abstol = 1 makes rtol an absolute error on all of them. That is how FortEPiaNO's
   atol 1e-5 / 1e-6 on its diagonal and off-diagonal variables acts, without a vector of tolerances. The
   scalar is evolved as ln rho_phi, which is linear in time while it decays and has no floor.
6. **The kinematics are cached per x, the kernels per (x, z).** The D functions, energies and weights of the
   Ny^3 neutrino-electron triples depend on x alone. Radau evaluates its three stages at the same three x in
   every Newton iteration of a step, so four of them are kept. The electron distributions enter when the
   electron momentum is summed into ten kernels on the Ny^2 neutrino pairs, at each (x, z), as in
   fortepiano-opt. A Jacobian by differencing then redoes only the matrix part for every column but z's.
7. **Threads through CLASS++'s TaskSystem** (`threads`, CLASS's number_of_threads). The kinematics and kernels
   over y1, the right-hand side over the nodes and the Jacobian over node k are split across the pool. Nothing
   is reduced across threads: N_eff is summed afterwards in node order, so the result is the same to the bit
   for any number of threads [M: identical outputs and step counts with 1, 4, 8]. 30 momenta, all terms: 8.8 s
   on 1 thread, 3.1 s on 4, 2.8 s on 8. 60 momenta at T_RH = 3 MeV: 24.6 s on 8 (121 s of CPU). The serial
   remainder is radau5's LU and the z equation. For sampling with one thread per point, the single-thread cost
   is what counts.

## Milestones

Each is checked against fortepiano-opt with the same physics switched on: 30 momenta, Radau at rtol 1e-6, one
thread, Apple M-series [M, harness `benchmarks/low_reheating`, runs `m1_std`, `m2_std`, `m2_lr3`].

| | physics | N_eff here / FortEPiaNO | z at x = 35 here / FortEPiaNO | time here / FortEPiaNO |
|---|---|---|---|---|
| M1 | nu-e collisions, diagonal only; no mixing | 3.033339 / 3.033339 | 1.399138849 / 1.399138840 | 1.8 s / 4.1 s |
| M2 | + mixing, matter potentials, off-diagonal nu-e | 3.034359 / 3.034359 | 1.399081268 / 1.399081260 | 2.1 s / 4.9 s |
| M2, T_RH = 3 MeV | + the decaying scalar | 2.067477 / 2.067476 | 1.665749737 / 1.665749746 | 4.2 s / 5.5 s |
| M3 | + nu-nu collisions, full matrices | 3.034749 / 3.034749 | 1.399059243 / 1.399059204 | 26.8 s / [?] |
| M3, T_RH = 3 MeV | + the scalar | 2.140262 / 2.140263 | 1.659980309 / 1.659980287 | 45.1 s / [?] |
| M4 | + QED corrections to e^3, no log term | 3.044032 / 3.044032 | 1.397961099 / 1.397961078 | 28.0 s / [?] |
| M4, T_RH = 3 MeV | everything | 2.146234 / 2.146238 | 1.659316159 / 1.659315835 | 52.9 s / [?] |

With the nu-nu terms the BBN network gives Y_p = 0.252950 and D/H = 2.3176e-5 at T_RH = 3 MeV, on our stage and
on FortEPiaNO's alike [M]. The time is in the Jacobian: radau5 differences it with numjac, and with the nu-nu
terms every column costs a full right-hand side (102 Jacobians of 273 columns at 3 MeV, 88% of the 31456
evaluations). An analytic Jacobian is the next step for speed.

8. **The nu-nu terms with two products per triple.** For each (y1, y2, y3) the code forms r2 r4 and r4 r3 and
   nothing else. r4 r2 is the adjoint of r2 r4, and every second factor of F_sc and F_pa is a sum of these, of
   r2, r3 and r4, and of the identity. The second factors are summed over the free momentum before the product
   with the first factor, which depends on (y1, y3) or (y1, y2) only: fortepiano-opt's reordering [P].
   r4 is interpolated as fortepiano-opt does it (its NUNU_INTERP_MODE 1). A y4 off the grid contributes nothing,
   as in FortEPiaNO.

With everything in, the BBN network on our T_RH = 3 MeV stage gives Y_p = 0.252951 and D/H = 2.3193e-5. On
fortepiano-opt's own full run (Steen's proposed settings, Radau at 1e-5) it gives the same, 0.252951 and
2.3193e-5 [M].

9. **QED from the plasma functions at o = x/z, on a sinh grid.** G1, G2, delta rho and the electrons' thermal
   mass are FortEPiaNO's formulas (sources/ftqed.f90) without the logarithmic term, which is off in its
   explanatory and low-reheating examples. The integrals J_a, K_a and their o-derivatives use u = o sinh t and the
   trapezoidal rule. That resolves K_0's logarithmic peak at u ~ o at any o; FortEPiaNO switches to Romberg there.
   The thermal mass shift has a closed form, delta m^2 = 2 pi alpha z^2 (1/3 + 2 K_2(o)). It enters the
   collisions through m2 = x^2 + delta m^2, the key of the kinematics cache. In the matter potential it enters
   consistently in units of z^2. FortEPiaNO's pressure adds the comoving delta m^2 to (y/z)^2 + (x/z)^2 there,
   which looks like a units slip. Its effect, with the coarse electron grid FortEPiaNO uses at z = 0.03, is the
   likely source of the 4e-6 left in N_eff at 3 MeV [?].

10. **An analytic Jacobian for the rho columns.** Every term of the right-hand side is a product of node
    matrices. Its derivative with respect to node k therefore needs the kernels at (i, k) and the partner sums
    that Derivs caches (A, B, C of nu-e; the nu-nu second-factor sums per pair). Node k also enters the nu-nu
    terms as r2, as r3 and through r4's interpolation, so those triples are visited once each for all nine
    directions. The derivatives are formed for the nine complex matrix units at node k, in which the terms are
    linear, and combined into the nine real directions of a Hermitian perturbation; the adjoint comes only after
    that. The z and ln rho_phi columns are differenced, as fortepiano-opt does; nothing depends on w. Against
    central differences the result is right to below 1e-6 of each row's largest entry, standard and at 3 MeV,
    with and without nu-nu, at x = 0.05, 0.3 and 2 [M, `bbn_density_matrix_test`].

    | 30 momenta, all terms, rtol 1e-6 | numjac | analytic | fortepiano-opt |
    |---|---|---|---|
    | standard | 28.0 s, 17618 rhs | 12.1 s, 1945 rhs | 10.1 s |
    | T_RH = 3 MeV | 52.9 s, 32471 rhs | 26.5 s, 3670 rhs | 15.7 s |

    The results are unchanged. A profile of the standard run: 38% in 3x3 products, almost all of them in the
    nu-nu Jacobian, which multiplies dense matrices where the perturbation is one matrix unit. 22% goes to the D
    functions, recomputed at every right-hand side because the cache key x^2 + delta m^2 moves with z. 10% goes
    to exp. Exploiting the units' sparsity and a first-order expansion of the kinematics in delta m^2 are the
    next steps [?].

11. **In CLASS: `bbn_neutrinos = density_matrix` and `bbn_reheating_temperature` (MeV, 0 for none).** The
    precision keys `bbn_density_matrix_momenta` (60), `tol_bbn_density_matrix` (1e-5) and
    `bbn_density_matrix_x_start` (0: 0.01 in a standard history, 0.001 after a reheating) follow fortepiano-opt's
    proposed settings and FortEPiaNO's examples. With 60 momenta N_eff is 0.0026 from its limit at 3 MeV and
    the neutron fraction within 1e-4 [P]. A run goes on past x_end until m_e/T >= 25: after a low reheating z
    ends higher, and at 2 MeV x = 35 is m_e/T = 17.5, which the network rightly refuses to continue by free
    streaming. The stage fixes the radiation content and the electron mass, as a FortEPiaNO stage does. T_RH is
    sampled, so a negative one rejects the point. The mixing parameters are not keys yet: they are FortEPiaNO's
    explanatory values.
12. **The momentum grid from CLASS++'s compute_Laguerre** (Thomas: CLASS++ has the Gauss-Laguerre rules). It used
    the monic recurrence, which grows like N! and overflows a double. Its weights were wrong at N = 121, which 30
    momenta need, and everything was garbage from N = 170 on, while 60 momenta need N ~ 450 [M]. It now uses the
    normalised recurrence with a running scale and the weights in logarithms. Against the old version for
    N <= 100 and alpha = 0 to 4.5 (the ncdm quadratures), the nodes agree to 1e-13 and the weights to 2e-11
    [M]. Its grids are FortEPiaNO's y_grid.dat for 30, 60 and 100 momenta. compute_FermiDirac is not used: it
    stops at order 17.

**The low-reheating series at fortepiano-opt's proposed settings** (60 momenta, rtol 1e-5, all terms; ours with
the structured nu-nu Jacobian, three runs side by side; fortepiano-opt's Radau runs of the evening before, with
x_fin = 60 at 2 MeV) [M]:

| T_RH | N_eff here / fortepiano-opt | Y_p (network) on ours / on its stage | D/H on ours / on its | time here |
|---|---|---|---|---|
| 10 MeV | 3.042673 / 3.042671 | 0.245277 / 0.245277 | 2.5163e-5 / 2.5163e-5 | 119 s |
| 5 MeV | 2.903718 / 2.903713 | 0.247125 / 0.247125 | 2.4904e-5 / 2.4904e-5 | 104 s |
| 3 MeV | 2.137937 / 2.137939 | 0.253021 / 0.253021 | 2.3174e-5 / 2.3174e-5 | 168 s (before the structured Jacobian) |
| 2 MeV | 1.182924 / 1.18293 | 0.260042 / 0.260043 | 2.0834e-5 / 2.0834e-5 | 101 s |

fortepiano-opt took 105-130 s per 60-momentum run with six side by side. Steen's report gives 87-148 s.

The BBN network on our M2 stage at T_RH = 3 MeV gives Y_p = 0.250269 and D/H = 2.2842e-5. On FortEPiaNO's
stage it gives the same to all digits printed [M].

**w differs by 5e-4** (0.99865 / 0.99917 standard, 1.18839 / 1.18891 at 3 MeV), where N_eff, z and f agree. It
follows the same equation, with relativistic electrons, and the electron term at FortEPiaNO's smallest x/z
(3e-4) is negligible. The cause is not found [?]. w only sets the temperature that the stage stores spectra
against, where 5e-4 does not matter. *Found by fortepiano-opt on 18 December [P, its LOCAL_OPT.md]: the original
code took the electron terms of the w equation at x/z = 3.2e-4, not at 0, so that its w rose by 1.5e-5 per unit
of x; this stage was right, and fortepiano-opt now agrees.*

## A scan in T_RH (2026-12-18, 02:45)

60 momenta, rtol 1e-5, all terms, the network at omega_b = 0.02237 and tau_n = 878.4 [M, `runs/scan_n60.txt`,
figure `benchmarks/low_reheating/plots/scan_vs_fortepiano.png`, which overlays the network on fortepiano-opt's
stages at 1.5, 2, 3, 5 and 10 MeV; they lie on the curve]:

| T_RH (MeV) | N_eff | Y_p | D/H | time on 8 threads |
|---|---|---|---|---|
| 0.7 | 0.087948 | 0.268845 | 1.7909e-05 | 26.2 s |
| 1 | 0.238423 | 0.267869 | 1.8341e-05 | 23.0 s |
| 1.25 | 0.424588 | 0.266910 | 1.8877e-05 | 29.1 s |
| 1.5 | 0.654547 | 0.264870 | 1.9489e-05 | 23.6 s |
| 2 | 1.182924 | 0.260042 | 2.0834e-05 | 24.2 s |
| 2.5 | 1.703925 | 0.256022 | 2.2126e-05 | 24.4 s |
| 3 | 2.137935 | 0.253021 | 2.3174e-05 | 24.4 s |
| 4 | 2.675990 | 0.249171 | 2.4417e-05 | 22.2 s |
| 5 | 2.903715 | 0.247125 | 2.4904e-05 | 24.8 s |
| 7 | 3.023254 | 0.245624 | 2.5132e-05 | 27.5 s |
| 10 | 3.042671 | 0.245277 | 2.5163e-05 | 28.3 s |

Below 1.5 MeV only this code has run, because fortepiano-opt was not run there. Below about 1.5 MeV the stage needs
the ln g interpolation of #538 to keep the network alive (decision 1 of that spec, amended 18 December).

## Next: handing the neutrinos to the background (the plan's fourth PR) [?]

A sketch for Thomas to decide on; nothing of it is built. After a low reheating the CMB's N_eff is the strongest
handle on T_RH, and today the background does not see the stage: it keeps N_ur and the ncdm species of the input.
The network sees the stage and the CMB does not.

* **Where the solve happens.** The background is computed before thermodynamics, so the matrices have to be solved
  in the input module, as it already solves the averaged decoupling for a varying m_e (a memo keyed on the inputs,
  `input_module.cpp`). The stage then goes on to thermodynamics, which uses it instead of solving again.
* **Massless neutrinos (N_ncdm = 0).** N_ur = the stage's N_eff. The question is whether that overrides an N_ur in
  the input or refuses one. Refusing follows the "guards must fail" rule; overriding is friendlier for samplers
  that carry N_ur by default.
* **Massive neutrinos.** The mass-basis spectra U^+ rho U at the end of the stage, on its momentum grid, could
  become three ncdm species with tabulated phase-space distributions. CLASS already reads tabulated ones
  (`use_ncdm_psd_files`). Their normalisation is the stage's: a T = 1/a at its end, related to today's T_ncdm
  through z_end and T_cmb. The distortions after a low reheating are large (w = 1.18 at 3 MeV), so a
  Fermi-Dirac spectrum with an N_eff-matched temperature would not do for the free-streaming and the mass.
* **Consistency checks.** omega_b and T_cmb fix eta through z_end, which the network already does. The background
  should reproduce the stage's late rho_nu / rho_gamma to the stage's accuracy.
* **Mixing parameters as keys**, once Delta m^2 matters to the background (the masses).


## fortepiano-opt's changes of 18 December, ported (PR #543, 18 December, afternoon)

Thomas asked for fortepiano-opt's later optimisations in this stage. Its branch `local-opt` moved from 291b5a6 to
79fbe31 [P, its LOCAL_OPT.md and commits]. What each change means here, measured with 50 momenta up to y = 30 on
one thread unless stated [M]:

* **The electron quadrature of the annihilation terms (its `lopt_ann_quad`, ported).** The 1/N^2 error of the
  collision terms was all in the electron integral of nu nubar <-> e+ e-, summed on the neutrino nodes: the
  integral ends between two nodes (where y4 = 0) and has two kinks. It now has its own Gauss-Legendre rule on each
  of its at most three smooth pieces (`AnnihilationOnPieces`, `NeutrinoMatricesInput::annihilation_points`,
  default 8; 0 keeps the nodes, for the comparisons with FortEPiaNO in the unit test). Against fortepiano-opt's
  published runs (T_RH = 3 MeV, y_max 20, the example files' mixing): 20 / 30 / 40 / 60 momenta give 2.137577 /
  2.136608 / 2.136233 / 2.135931, against 2.137579 / 2.136611 / 2.136235 / 2.135934; on the nodes 2.146235 and
  2.137936 (30, 60) against 2.146237 and 2.137939. The constant 2-3e-6 is the original's thermal mass in the
  electron pressure (its notes). 5, 8 and 16 points agree to 2e-6. It is slightly faster than the nodes (83
  against 98 s with 60 momenta).
* **The upper end of the grid.** After a low reheating the photons' comoving temperature is larger (z_end = 2.67
  at 1 MeV, 3.04 at 0.7 MeV), and y_max = 20 was 1.2% low in N_eff at 1 MeV (0.238869 with 60 momenta, against
  0.241829 with 50 up to 30). New precision parameter `bbn_density_matrix_y_max`, default 30 for every T_RH, so
  that the grid does not jump with it.
* **The number of momenta.** 50 up to 30 are within 1.1e-5, 1.8e-4, 2.7e-4 and 2e-5 of 74 up to 30 at T_RH = 1,
  2, 3 MeV and without a reheating, and take what 60 up to 20 took (about 70 s on one thread, 15 s on 8 through
  classy). Default `bbn_density_matrix_momenta` 50 (was 60). Against the old default the error falls everywhere:
  at 3 MeV from 2.6e-3 to about 5e-4, at 1 MeV from 1.2% to 5e-5.
* **Mixing parameters**: NuFIT 6.1 (normal ordering, with SK atmospheric data), as the project's fortepiano-opt
  input, in place of FortEPiaNO's example files. N_eff +4.1e-4 at 3 MeV (2.136779 against 2.136370), as
  fortepiano-opt reports. No CP phase: in this setting it acts in the mu-tau block only (its notes).
* **The w equation (nothing to port).** The original's w was wrong by 5e-4 (above); this stage's was right.
* **The mass basis (nothing to port).** The original's mass-eigenstate files summed the flavour diagonal with a
  transposed matrix; this stage builds U^+ rho U from the full matrix. Its spread of the eigenstates' energy
  densities about their mean is fortepiano-opt's corrected one: +7.3%, +0.8%, -8.1% at 3 MeV and +47.5%, +1.1%,
  -48.6% at 1 MeV, here and there.
* **The end of the run (nothing to port).** fortepiano-opt stops at x = 35, which below about 2.5 MeV leaves
  entropy in the electrons (N_eff 1.6e-4 too high at 1 MeV); this stage runs until m_e/T = 25-30. At 1 MeV it
  gives 0.241829, fortepiano-opt's value with x_fin = 100.
* **The definition of T_RH (kept).** Gamma = (T_RH/0.7 MeV)^2 per second is FortEPiaNO's rounded relation; with
  Gamma = 3 H(T_RH) and g* = 10.75 the T_RH it means is 1.00225 times the input [P]. Kept, so that T_RH means
  what it means in FortEPiaNO; a paper should say so.

Across T_RH with the new defaults [M]: N_eff 0.091384 (0.7 MeV), 0.241829 (1, old mixing), 0.656385 (1.5),
2.136779 (3), 2.903039 (5), 3.042629 (10) and 3.043913 without a reheating (fortepiano-opt: 3.043912).

**A finding on the way.** Twelve momenta up to 30 stall in radau5 at x = 2.7e-3 after a reheating (14 and more
run; so do 12 with the numerical Jacobian, or up to 20). The nu-nu terms take the diagonal at y4 = y1 + y2 - y3
linearly in ln(1/f - 1), as fortepiano-opt does, which for small f is f_k^(1-t) f_(k+1)^t: its derivative grows
as f_k^(-t) when f_k -> 0. In the cold start f/f_eq is 1e-16 to 1e-19, so the right-hand side bends on the scale
of the state itself; the analytic Jacobian is its true derivative there (central differences approach it as their
step falls below the state), and radau5's Newton iteration then loses its footing on too sparse a grid. The unit
test's Jacobian check starts at x = 0.05 for the same reason: before, its differences cannot resolve the state.
The defaults run at every T_RH tried (0.7 to 10 MeV); the 12-momentum tests keep y_max at 20 [M].

## 2026-12-26: the spectrum that divides the state (PR #556)

Decision 5 takes the variables rho / f_eq to be O(1). After a reheating below 1 MeV they are not on a grid wider
than y = 30: the neutrinos' spectrum falls as e^(-y/z) with z up to 4.6 (T_RH = 0.2 MeV), and rho / f_eq reached
4e11 at y = 50 beside coherences of 4 at the same node. Rounding then defeats radau5's Newton iteration, and the
step collapses. Steen Hannestad found this and the cure, dividing by a hotter spectrum f_eq = 1/(e^(y/T_s) + 1) [P].

* **T_s follows T_RH** (`StateTemperature`): max(1, 2.75 (T_RH/MeV)^(-1/3)) after a reheating and 1 without one. The
  scalar starts at the same comoving density for any T_RH, so z after its decay goes as T_RH^(-1/3).
  z_end (T_RH/MeV)^(1/3) is 2.61, 2.67, 2.71, 2.67 and 2.39 at 0.1, 0.2, 0.5, 1 and 3 MeV, so 2.75 is an upper
  bound [M].
* **Not an input, and not one large constant.** A run that samples T_RH cannot set it by hand, and errors are absolute
  below f_eq, so too hot a spectrum loosens the tolerance: with 50 momenta up to 30, T_s = 5 moved N_eff by +2.3e-4 at
  30 MeV and by -4.3e-5 at 3 MeV with the inverted ordering. T_s from T_RH moves it by -2e-7, -2.1e-6 and 2e-7 at 1, 3
  and 5 MeV, by -3.4e-6 and -2.0e-6 at 1.5 and 3 MeV with the inverted ordering, and not at all from 21 MeV up, where
  T_s = 1 [M].
* **The floor of the nu-nu Jacobian's slope stays at 1e-10 of the spectrum at temperature 1** (`R4Scalar`, PR #549).
  At 1e-10 f_eq it rose with T_s above occupations that the state has, and the analytic Jacobian was off by 0.6 of a
  row's largest entry at T_RH = 3 MeV and x = 0.05; now by 1e-3, the error of the differences [M].
* **The cold start is as robust as before with 30 momenta or more** [M]: no failure among 72 values of T_RH from
  1 to 20 MeV each with 30 momenta (to x = 0.05) and with 50 (to x = 0.005, either ordering), in the same number of
  steps as with T_s = 1. Grids of fewer than about 30 momenta fail at some T_RH either way: with 20 up to 30, 5 of
  90 (3 before), and with 16, 28 of 90 (14 before).
* **Tried and dropped: other error weights in radau5 with T_s = 1.** The largest entry of a node's 3x3 matrix, or the
  thermal spectrum at the current z, as the weight of the node's nine variables: 3 to 5 times more steps on wide
  grids, and still no end at T_RH = 0.1 MeV [M].
* **Wide grids** (N_eff): 0.0355224 at 0.5 MeV (65 momenta up to 50) and 0.0026285 at 0.2 MeV (72 up to 60), as with
  T_s = 5 [M]. The default y_max stays at 30, which is 0.5%, 2.9% and 9% low at 0.5, 0.3 and 0.2 MeV [P].
