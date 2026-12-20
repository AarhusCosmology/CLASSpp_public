# The density-matrix neutrinos in the background, the CMB and classy (2026-12-18)

**Status 2026-12-18 (afternoon): built; the results are in "As built" at the end. Amended the same evening:
other radiation after a reheating is refused, and the eigenstates' quadrature is a fixed 6-node Fermi-Dirac
rule with instant freeze-out's T_ncdm and deg_ncdm, the two-moment fit dropped (last two sections).** Approved by Thomas Tram in
conversation. Branch
`bbn/neutrinos-to-background`, stacked on `bbn/density-matrix-stage` (PR #541), as the fourth step of the
low-reheating plan. Thomas decided on 18 December: the massive neutrinos take the stage's own spectra (option b of
the report `benchmarks/low_reheating/stiffness_report/report/report.pdf`), with the fit-plus-table quadrature below
(approach 1); the three neutrinos are one composite species whose temperature and degeneracy are not inputs,
while N_ur, ncdm and every other species stay free for other content (a sterile neutrino, say); and radiation of
those other species during decoupling enters the stage's expansion rate. Evidence tags: [M] measured, [C] the code
says so, [P] stated elsewhere, [?] not yet known.

## Why

With `bbn_neutrinos = density_matrix` the BBN network runs on the neutrinos of the density matrices, but the
background, and so the CMB, keeps the neutrinos of the input. At T_RH = 3 MeV the network sees N_eff = 2.14 and
the CMB 3.044 [M]. The CMB's N_eff is the strongest handle on T_RH, so the model cannot be sampled until both
see the same neutrinos. After a low reheating the neutrinos are also not thermal: at 3 MeV the three flavours
carry N_eff = 0.749, 0.694 and 0.695 [M, fortepiano-opt], with distorted spectra, and a massive neutrino's
number density and free streaming follow its spectrum, not its energy density alone.

## Goals

1. With `bbn_neutrinos = density_matrix`, the three Standard-Model neutrinos of the background are the stage's,
   as one composite species: each mass eigenstate has the stage's spectrum at the end of the stage, whether it is
   massless or massive. Other species, N_ur and ncdm included, keep their meaning and sit beside it.
2. A massive eigenstate costs the perturbations about what a thermal ncdm species costs: few momentum nodes.
3. classy and the `.dat` output give the stage: its history, its final spectra, and N_eff as a derived
   parameter.
4. A sampler can vary T_RH: a run solves the matrices once, however often the input is rebuilt (shooting).

## Non-goals

* The mixing parameters as CLASS keys. The stage keeps FortEPiaNO's explanatory values (normal ordering, no CP
  phase). Inverted ordering, sterile states and a lepton asymmetry come with those keys, later.
* Species whose density cannot be given before the background is solved (`BackgroundDensityOverH0Sq` refuses:
  scalar fields, decaying sectors with integrated densities). They are refused beside the stage until a model
  needs them; then they need a closed form or a fixed point over the background.
* A varying electron mass with this stage (already refused).
* Speed-ups of the stage itself (the report's items a-f), and the ndf15 analytic Jacobian (Thomas: not now).

## Anti-goals

* A temperature or degeneracy of the Standard-Model neutrinos that the input could set: the stage sets them.
* Radiation that the background has during BBN and the stage did not include.
* The CMB and BBN seeing different neutrinos.
* A sampler that stops at a value of T_RH it varies (a bad T_RH rejects the point; structural errors stop the
  run, as now).

## Approaches considered for the massive eigenstates

1. **Chosen: the stage's spectrum, in memory, as the species' distribution, with T_ncdm and deg_ncdm fitted.**
   The fit (number and energy density, so two moments) makes the ratio of the spectrum to the fitted
   Fermi-Dirac close to 1. CLASS++'s automatic quadrature (`qm_auto`) already folds a non-thermal ratio into
   the weights of its Fermi-Dirac Gauss rule (`get_qsampling`, "fold the actual PSD into the stored weights")
   [C], so a near-1 ratio keeps the rule short. This is Thomas's "fit the shape with a free amplitude and
   temperature and treat the residual".
2. The fit alone, Fermi-Dirac with the fitted deg_ncdm and T_ncdm, residual dropped. As fast as a thermal
   species, and almost no code; its error is the residual's effect. Measured against 1 in the tests, and kept
   as an option if it is good enough.
3. A Gauss rule built for each spectrum's own weight. Fewest nodes in principle; new numerics. Only if 1 needs
   too many nodes.

## Design

**The sector** (species/bbn_neutrino_sector.{h,cpp}; designed as a composite, built as ordinary species from
one factory: see "As built" for why). It is created when
`bbn_neutrinos = density_matrix`. It owns the three mass eigenstates: one child per massive eigenstate, an ncdm
subclass with the stage's spectrum, and one massless child (UltraRelativisticSpecies) holding the massless
eigenstates' summed density. There are no couplings (AddCouplingDerivs stays empty): what binds the three is that
one calculation sets their spectra, temperatures and normalisation, as a shared budget binds DNCDMSector [C]. Its
keys:

* `bbn_neutrino_masses = m1, m2, m3` in eV, default `0, 0, 0`. A zero mass is a massless eigenstate. The masses
  are not checked against the stage's splittings (Planck's single 0.06 eV state does not satisfy them either).
* `bbn_reheating_temperature` (MeV, 0 for none) moves from thermodynamics to the sector, which owns the stage.
  A negative T_RH rejects the point (not severe), as now.

**The choice of stage is read before the species are built.** `bbn_neutrinos` is parsed in ReadContext, not
ReadDerived (the checks that need YHe stay in ReadDerived). The background struct carries
`bbn_neutrino_sector`, so that the massless species' factory defaults N_ur to 0 instead of 3.046 while the
sector provides the Standard-Model neutrinos. A given N_ur is other radiation, beside the sector.

**Where the matrices are solved: in the sector's factory**, during ConstructSpecies, behind a memo keyed on
everything the stage depends on (T_RH, momenta, tolerance, x_start, the mixing parameters, and the extra
radiation below). A shooting rebuilds the species at every step and solves the matrices once. The memo keeps
the last three solves (18 December, Thomas): an MCMC with T_RH in its own block returns to the previous T_RH
after a rejected proposal, which a one-solve memo re-solved (14.6 s at 50 momenta on 8 threads, against 0.05 s
for a run that reuses the stage, measured through Cobaya). It also keeps, for the whole process, every key at
which the stage failed with a computation error, and refuses such a key at once with the first message (20
December): CLiENT with T_RH in a block of its own makes 8 cosmologies x 4 nuisance sets = 32 calls at one T_RH on
one rank, and on Grendel about 0.3% of T_RH failed, each call taking as long as the first (4 s for most, up to 3449
s), so that one rank needed 8 to 30 hours for its cluster while the other 95 waited. Failures are few, so all are
kept. A severe error is not: it is the input's structure, the machine or a bug, not a property of the key.

**Other species' radiation enters the stage's expansion.** The sector's factory runs after every species with a
closed-form density and before the ultra-light axion and NEDE, which then see the sector's density through its
`BackgroundDensityOverH0Sq` (the sum of its children). At every scale factor of the stage it adds, to its
rho_tot, the density of every species built before it, through `BackgroundDensityOverH0Sq` [C], except the
photons (the stage's own) and species of EnergyType::Matter (the network adds the baryons; matter is 1e-7 of
the radiation at an MeV). A species that cannot give that density stops the run, with a message naming it and
the stage. CLASS's a is 1 today, the stage's a is not: a_CLASS = a_stage T_cmb / z_end, with z_end the photons'
a T_gamma once the pairs are gone. So the extra density in the stage's comoving units is
(pi^2/15) z_end^4 R(a_stage T_cmb / z_end), with R(a) = a^4 rho_extra(a) / rho_gamma,0 (constant for radiation).
z_end depends on the extra radiation, weakly, so it is a fixed point: the factory starts from a stage at 12
momenta (a fraction of a second), solves at full resolution, and solves once more if the z_end found moves the
extra density by more than 1e-4 of itself [?: how often, measured]. The stage's rho_rad samples then hold the
extra density at the final z_end exactly, so that the network's expansion rate is the background's.

**What the stage hands over.** NeutrinoMatricesResult gains the final density matrices at every momentum (nine
reals each). From them: the mass-basis diagonal f_i(y) = (U^+ rho U)_ii for i = 1, 2, 3, with U from the stage's
angles, and each eigenstate's N_eff_i. After m_e/T = 25 the matrices only free-stream, so these are the spectra
today in the comoving momentum y, and p_today = y T_cmb / z_end.

**A massive eigenstate: a subclass of NCDMSpecies** (species/ncdm_bbn_eigenstate_species.{h,cpp}), built through
the deferred construction that the decaying-ncdm species use: it sets its distribution, then builds the
quadrature and the mass. Its distribution is `deg = A`, `T_ncdm = T_fit / z_end`, `f0(q) = r(q T_fit) / (e^q + 1)`,
where A and T_fit are the two-moment fit (number and energy density) of f_i(y) by A / (e^{y/T_fit} + 1)
(replaced the same evening by instant freeze-out's values, A = 1 and T_fit = (4/11)^{1/3} z_end, with a fixed
6-node Fermi-Dirac rule: see the last section), and
r(y) = f_i(y) (e^{y/T_fit} + 1) / A. r is a cubic spline of ln r in y between the stage's nodes, held at its end
values outside them; not a spline of f, which rang for cold spectra (PR #538). Its quadrature strategy is
`qm_auto`, which folds r into the weights of the Fermi-Dirac Gauss rule [C].

**Thermodynamics runs the network on the sector's stage** (a name pick, all_species_ "BbnNeutrinos", as
thermodynamics already picks DRMD), and no longer solves it. The network's delta_neff is 0 with this stage: the
extra radiation is in the stage's rho_rad. Its radiation check becomes: the background's N_eff at BBN minus the
sector's and minus the extra radiation the stage included must be below 1e-3. That catches a species built after
the sector (the closure, say) that is radiation then.

**Output (classy and files).** The stage stays with the sector.
* `get_bbn_neutrinos()`: one row per stage sample: `x`, `T_g [MeV]`, `z`, `w`, `rho_nu/rho_g`.
* `get_bbn_neutrino_spectra()`: one row per momentum node at the end: `y`, `f_e`, `f_mu`, `f_tau` (flavour
  diagonal), `f_1`, `f_2`, `f_3` (mass basis); the fits (A, T_fit) and z_end as notes.
* `write bbn_neutrinos = yes` writes `<root>bbn_neutrinos.dat` and `<root>bbn_neutrino_spectra.dat`.
* Derived parameters: `Neff_bbn_stage`, the three neutrinos' N_eff; the background's `Neff` adds the rest.
Both getters refuse, as get_bbn() does, when there is no sector.

## Tests

1. **A standard history matches today's CLASS.** Stage without reheating, 60 momenta: N_eff of the background
   within 2e-4 of 3.044, and the lensed C_l within 1e-3 of N_ur = 3.044 (all massless) and of Planck's
   baseline (N_ur = 2.0328, m_ncdm = 0.06 eV, T_ncdm = 0.71611) [?].
2. **The quadrature.** For T_RH = 0.7, 1, 1.5, 2, 3, 5 and 10 MeV and the eigenstates' spectra: the nodes
   qm_auto chooses (background and perturbations) against a thermal species, and the error of rho_ncdm(a),
   P(k) and the C_l against a dense reference (qm_trapz, 200 nodes), for approach 1 and for the fit alone
   (approach 2). Reported in this spec; approach 2 becomes an option if its errors are below the tolerances.
3. **The fit and the ratio.** The ln r spline reproduces the stage's spectra at the nodes to rounding and at
   mid-points (every-other-node test) to 1e-4 for every T_RH above.
4. **Refusals**: a species without a closed-form density beside the sector; radiation at BBN that the stage
   did not include; a bbn_neutrino_masses list that is not three non-negative numbers.
4b. **Extra radiation**: N_ur = 0.5 beside the sector at T_RH = 3 MeV and in a standard history: the stage's
   N_eff moves (faster expansion), the network's Y_p moves as with the averaged stage, and the fixed point on
   z_end converges as stated.
5. **The memo**: a theta_s shooting with the stage solves the matrices once (a counter); a stage that fails
   with a computation error is refused at once the second time, quoting the first message; a severe error is not
   remembered.
6. **BBN is unchanged**: Y_p and D/H as on #541 for the same stage.
7. **classy**: both getters, their columns and row counts; `Neff_bbn_stage` equals `Neff`; the `write` files.

## Left to the builder

The names of private members and helpers; the memo's form; how the result is shared (a shared pointer to a const
result is the natural one); test tolerances where marked [?], set from what is measured and reported here. Calls
made by the builder and open to Thomas's review: the key `bbn_neutrino_masses` and its default (massless); the
names of the getters, files and `Neff_bbn_stage`; the 1e-4 criterion of the z_end fixed point.

## As built (2026-12-18)

**Not a composite: ordinary species from one factory** (a change from the design above, made while building).
In CLASS++ a CompositeSpecies is a sector whose members couple other than through gravity, and the modules
find massless and ncdm species at the top level: the perturbations' list of massless species decides their
approximations (fluid, radiation streaming), the initial neutrino fraction and the tensor sources, and the
background's ncdm list the ncdm output. A massless child inside a composite would have lost all of that. After
the stage the eigenstates only free-stream, so they are sectors of their own: `BbnNu1`, `BbnNu2`, `BbnNu3`
(ncdm, `BbnNeutrinoEigenstate`) for the massive eigenstates and `BbnNuMassless` (`BbnNeutrinoMassless`, the
massless species' equations) for the rest. One factory, `BbnNeutrinoSector::CreateAll`, makes them all from one
solve, which they share; their temperature and degeneracy are no keys, and an instance key that would set them
(`bbn_nu_3.T`, `.deg`, `.m`, `.Omega`, `.ksi`, a psd file) is refused. Thermodynamics finds the stage by the
species' names.

**The mass eigenstates, not the average, by default** (Thomas asked, 18 December). Once the collisions and the
matter potentials are gone, the vacuum Hamiltonian is diagonal in the mass basis, so each eigenstate's spectrum
is a constant of the free streaming. Stopping the stage at m_e/T = 25-30 instead of 45-55 moves the mass-basis
spectra by 1.4e-7 at T_RH = 3 MeV and 7e-11 in a standard history, and each eigenstate's N_eff by less than
1e-6; the mass-basis off-diagonals are already below 7e-6 of the diagonal [M]. Nothing moves neutrinos between
eigenstates after decoupling, so averaging has no process behind it; after a 3 MeV reheating the eigenstates
carry N_eff = 0.765, 0.718, 0.655 [M, 60 momenta], and averaging would give the heaviest (3, normal ordering)
9% too much. `bbn_neutrino_eigenstates = averaged` gives each the mean, for comparison. (The stage itself
cannot be run past x ~ 100: the oscillation stiffness grows until radau5's Newton iteration fails [M]. It stops
at m_e/T = 25, x ~ 40-50.)

**CLASS's normalisation.** NCDMBaseSpecies's distribution carries 2/(2 pi)^3 (neutrinos and antineutrinos over
the phase-space measure); the eigenstate's does too. Without it a 0.06 eV eigenstate came out 124 times too
dense.

**The fixed point on z_end** (replaced the same evening, see the amendment at the end) moves more than the design
assumed: with N_eff = 0.5 beside the neutrinos, z_end
moves by 2.4% at T_RH = 3 MeV (1.6593 to 1.6989), and the neutrinos' N_eff falls from 2.138 to 2.025, the
faster expansion leaving less time to produce them [M]. The predictor (20 momenta) is a secant iteration on
z_end(z) - z, to 2e-5; the full stage then re-solves while the estimate leaves H wrong by more than 1e-4 at the
end of the stage (1e-4 of H moves the production by at most 1e-4, a twentieth of the 60-momentum grid's
error in N_eff). Cost at 60 momenta, one thread, T_RH = 3 MeV: 94 s without other radiation, 194 s with
N_eff = 0.5 beside (four predictor solves and two full ones: the 20-momentum z_end misses the 60-momentum one
by enough for a second) [M]. Without other radiation, the common case once N_ur defaults to 0, there is no
fixed point and no cost. A predictor closer to the full grid (a last step at 30 momenta, or a Richardson
extrapolation of z_end in the number of momenta) would save the second full solve [?].

**BBN's radiation check** compares the background's N_eff at BBN with the neutrinos as the background integrates
them (each massive eigenstate's own quadrature, `BbnNeutrinoSector::BackgroundNeff`), plus the other radiation the
stage included. Against the stage's own N_eff instead, the check fired on quadrature error: with three 0.2 eV
eigenstates at T_RH = 0.7 MeV the background's quadrature gave 0.0899 against the stage's 0.0885 [M]. The check is
for radiation the stage left out; the quadrature's accuracy is measured below.

**The quadrature (approach 1 against a dense reference and against the fit alone).** 30 momenta, the eigenstates'
default `qm_auto` (A), a trapezoidal grid of 120 nodes to q = 30 (B, the reference) and the fit alone, the
residual dropped (C, approach 2, by a temporary switch not in the code) [M, 2026-12-18]. Largest relative
differences of the lensed C_l to l = 2500 and of P(k) to k = 5 h/Mpc:

| T_RH | masses (eV) | nodes A, background/perturbations | A vs B: TT, EE, phiphi, P(k) | C vs B: TT, EE, phiphi, P(k) |
|---|---|---|---|---|
| none | 0, 0, 0.06 | 9/4 | 6e-6, 3e-5, 5e-6, 3e-5 | 2e-5, 3e-5, 5e-6, 3e-5 |
| none | 0.2 each | 9/4 | 1e-4, 5e-5, 5e-5, 3e-4 | 9e-5, 4e-5, 6e-5, 3e-4 |
| 10 MeV | 0, 0, 0.06 | 9/4 | 7e-6, 3e-5, 4e-6, 2e-5 | 8e-6, 3e-5, 5e-6, 2e-5 |
| 10 MeV | 0.2 each | 9/4 | 1e-4, 5e-5, 5e-5, 2e-4 | 1e-4, 4e-5, 6e-5, 2e-4 |
| 3 MeV | 0, 0, 0.06 | 43/3 | 8e-6, 2e-5, 1e-5, 4e-5 | 9e-6, 2e-5, 3e-5, 4e-5 |
| 3 MeV | 0.2 each | 21-43/3 | 2e-4, 1e-4, 2e-4, 4e-4 | 1e-4, 2e-4, 2e-4, 3e-4 |
| 1.5 MeV | 0, 0, 0.06 | 252/3 | 2e-6, 5e-6, 2e-6, 6e-6 | 5e-5, 1e-4, 8e-5, 1e-4 |
| 1.5 MeV | 0.2 each | 61-252/3 | 4e-5, 2e-5, 1e-5, 6e-5 | 3e-4, 7e-4, 5e-4, 9e-4 |
| 0.7 MeV | 0, 0, 0.06 | 642/3 | 1e-6, 3e-6, 2e-7, 2e-6 | 5e-5, 1e-4, 7e-5, 1e-4 |
| 0.7 MeV | 0.2 each | 17-642/5 | 5e-6, 5e-6, 6e-6, 1e-5 | 3e-4, 8e-4, 5e-4, 1e-3 |

So: approach 1 takes 3 to 5 perturbation nodes, as a thermal species does, and its error is that of CLASS's
ncdm quadrature for thermal neutrinos (the "none" rows; CLASS's default tolerances) at every T_RH. The fit alone
is as good from 3 MeV up and up to ten times worse below 1.5 MeV: the residual matters there, and approach 2 is
not kept. After a low reheating the background quadrature takes many more nodes (43 at 3 MeV, 642 at 0.7 MeV),
because its test function is built for a near-thermal spectrum; a run with 30 momenta still takes 3-5 s on
8 threads.

**Against today's CLASS** (60 momenta, 8 threads, 16 s a point) [M]: a standard history with massless neutrinos
gives N_eff = 3.04391 (1.01649, 1.01454, 1.01289 in the eigenstates); its lensed C_l are within 1.3e-4 of
N_ur = 3.044 with the averaged stage's Y_He, which is what N_eff 3.04391 against 3.044 and the two stages'
Y_He give. Planck's baseline (`bbn_neutrino_masses = 0, 0, 0.06`) gives eigenstate 3 Delta N_eff = 1.01289 and
m/omega = 93.00 eV (93.14 eV thermal), 9 and 4 nodes, and lensed C_l within 9e-4 and P(k) within 9e-4 of
N_ur = 2.0328 with one thermal 0.06 eV species.

**Tests.** `test-bbn-neutrino-sector` (12 momenta, 3 s): the species built, no default N_ur, the background's
N_eff equal to the stage's, the derived Neff_bbn_stage, the stage solved once across a theta_s shooting and two
cosmologies, eigenstate 3's quadrature within 1e-4 of the stage, `averaged`, N_ur = 0.5 counted exactly with the
neutrinos lower and Y_He higher by more than 0.004, and eight refusals (masses, instance keys, keys of an
eigenstate not built, a decaying dark matter beside, a bad option). `test-bbn-neutrino-stage` no longer refuses
N_ur beside the density matrices. `python/test_class.py::test_bbn_neutrinos_are_the_background_neutrinos`: the
getters' columns, Neff and Neff_bbn_stage, flavours and eigenstates holding the same neutrinos, the refusals.
All 98 unit tests pass; of the Python tests on BBN, N_eff, ncdm and neutrinos 18 pass and one fails,
`test_tensor_massive_ncdm_matches_reference`, which compares with the old installed classyref and fails locally
on master too (reference_local_python_suite_baseline). clang-format, clang-tidy (whole tree, CI's checks) and
doxygen are clean.


## Amendment: no other radiation after a reheating (18 December, evening)

Thomas decided [conversation, 18 December]: in the standard history nothing changes; after a reheating other
radiation specified by its amount today is refused, and models that say where such radiation comes from are built
when one is needed.

**Why.** CLASS gives a species' density relative to today's photons. The stage needs it in its own comoving
units, which takes z_end, the stage's own output, so the first build solved a fixed point. The cost was the
smaller problem. The scalar heats the photons and not the other radiation, so how much of it there was during the
reheating, which is what the stage needs, depends on where it comes from, and its amount today does not say. The
fixed point silently assumed radiation that was there before the scalar decayed. At T_RH = 3 MeV, N_eff = 0.5
today then means radiation eleven times denser than the scalar at the stage's start (x = 0.001), equal to it only
at x = 0.011 [M: the scalar's comoving density there is 0.050, the radiation's 0.567 with z_end = 1.66], while the
stage's initial conditions assume that the scalar dominates. Radiation made by the scalar's decay with the same
amount today would be far less dense early, and would give the neutrinos a different expansion. A new meaning for
N_ur would hide this choice, and the photons at the stage's start (z = 0.03 by convention) give no physical
reference for an early amount; only the scalar or its decay do.

**As built.**
* After a reheating the sector's factory refuses, before the stage is solved, every species built before it
  that is not matter and whose radiation exceeds N_eff = 1e-3 at any of the probe scale factors (1e-13 to 1e-8),
  naming it. 1e-3 is the threshold of BBN's radiation check (thermodynamics_module.cpp), up to which radiation
  may be missing from the stage; below it the stage takes none. The stage refuses other radiation with a
  reheating too (`SolveNeutrinoMatrices`).
* Standard history: no predictor and no fixed point. One solve with the standard history's z_end, 1.39797
  (`kStandardZEnd`; measured 1.3979681 with 50 momenta), and a second with the first's own z_end only if the first
  left H wrong by more than 1e-4 at the end of the stage. With N_eff = 0.5 and 2 beside the neutrinos z_end moves
  by 3.3e-5 and 8.3e-5 relative, which leaves H within 3.5e-5: one solve each [M, 50 momenta up to 30]. The
  12-momentum unit test needs one too.
* Tests: the sector's unit test refuses N_ur = 0.5 and a 1 eV ncdm after a reheating at 3 MeV, and the python test
  refuses N_ur = 0.3 there.

## Amendment: a fixed quadrature for the eigenstates (18 December, evening)

Thomas, 18 December: the automatic quadrature can pick a different discretisation of momentum space when T_RH or
the masses change smoothly, which puts discontinuities into a likelihood, so the default should be a fixed rule,
such as Fermi-Dirac's with 6 nodes. He also proposed choosing T_ncdm (and deg_ncdm) so that the residual
r = f / (deg FD(q)) is as close to a polynomial as possible, for example by matching the tail of f to Fermi-Dirac,
so that few nodes do.

**The automatic rule does jump** [M, `get_qsampling` on the eigenstates' spectra, 50 stage momenta up to 30]: at
T_RH = 1 MeV the background takes 31 to 581 nodes as T moves by a few per cent, at 0.7 MeV 41 to 626, and the
Fermi-Dirac rule never reaches its 1e-5 test tolerance within 17 nodes; at 3 MeV and without a reheating 6 to
11 nodes, steadily.

**Matching the tail does not pay** [M]. The tail of f is not one exponential: the local temperature
-1/(d ln f/dy) keeps rising towards the end of the grid, by 3 to 8% from y = 10 to 29 without a reheating (the
hottest neutrinos are heated most) and by 2% at 1 MeV, where the spectrum is a superposition of neutrinos made at
different comoving temperatures. The residual at low T_RH is far from a polynomial whatever T is: at 1 MeV,
r(0) : r(5) : r(10) = 0.43 : 0.13 : 0.19 with the two-moment T, and polynomials of degree 1 to 6 miss it by
20-70% of its largest value (2e-4 without a reheating, 2e-2 at 3 MeV). With T from the slope over the last fifth
of the grid (a temporary switch, not kept) fixed rules are as accurate as with the moments below 3 MeV and worse
above, up to 4e-4 in EE at 10 MeV with three 0.2 eV states (7e-5 with the moments).

**A fixed 6-node Fermi-Dirac rule with the two-moment T is enough** [M, classy, against a trapezoid of 160 nodes
to q = 40 with the same spectrum; largest relative differences of the lensed C_l to l = 2500 and of P(k) to
k = 5 h/Mpc at z = 0]:

| T_RH | masses (eV) | FD 6 nodes: TT, EE, phiphi, P(k) | FD 4 | FD 8 |
|---|---|---|---|---|
| none | 0, 0, 0.06 | 4e-6, 5e-6, 3e-6, 2e-5 | 8e-6, 2e-5, 1e-5, 2e-5 | 3e-6, 4e-6, 1e-6, 1e-5 |
| none | 0.2 each | 4e-5, 7e-5, 2e-5, 3e-4 | 2e-4, 2e-4, 1e-4, 2e-4 | 1e-5, 2e-5, 8e-6, 2e-4 |
| 10 MeV | 0.2 each | 5e-5, 7e-5, 2e-5, 3e-4 | 2e-4, 2e-4, 1e-4, 2e-4 | 2e-5, 2e-5, 1e-5, 2e-4 |
| 3 MeV | 0, 0, 0.06 | 2e-6, 6e-6, 6e-7, 5e-6 | 1e-4, 2e-4, 7e-5, 7e-5 | 2e-6, 4e-6, 2e-6, 7e-6 |
| 3 MeV | 0.2 each | 4e-5, 5e-5, 9e-6, 5e-5 | 2e-4, 5e-4, 6e-5, 1e-4 | 2e-5, 3e-5, 1e-5, 1e-4 |
| 1.5 MeV | 0.2 each | 1e-5, 3e-5, 7e-6, 4e-5 | 1e-4, 3e-4, 2e-5, 6e-5 | 5e-6, 5e-6, 4e-6, 4e-5 |
| 1 MeV | 0.2 each | 8e-6, 2e-5, 3e-6, 8e-6 | 5e-5, 1e-4, 1e-5, 2e-5 | 2e-6, 5e-6, 5e-7, 9e-6 |
| 0.7 MeV | 0.2 each | 3e-6, 5e-6, 5e-6, 6e-6 | 2e-5, 5e-5, 3e-6, 8e-6 | 3e-6, 5e-6, 3e-6, 6e-6 |

That is the level of CLASS's default quadrature for thermal neutrinos (the "none" rows of the table above:
1e-4, 5e-5, 5e-5, 3e-4); the two references, for the two choices of T, differ by up to 1e-4 in P(k) with
0.2 eV states, so 1e-4 there is the comparison's own floor. The background with 6 nodes: N_eff within 3e-5,
Omega_ncdm within 7e-5 from 3 MeV up and 3e-4 at 1 and 0.7 MeV (3.5e-7 absolute at 1 MeV; 8 nodes: 5e-5). The
automatic rule's hundreds of background nodes at low T_RH were never needed for these: they come from its 1e-5
criterion on a q^4-weighted test integral. A run takes the same time as with the automatic rule (0.2-0.3 s
through classy once the stage is solved).

**The two-moment fit against instant freeze-out's values.** Thomas: keep the fit only if it does better than
T_ncdm = (4/11)^{1/3}, deg_ncdm = 1. T_ncdm and deg_ncdm only change the variable q = y / T and the prefactor
deg T^4 of CLASS's integrals, so the distribution is the stage's either way and only the nodes move. With 6 nodes
the two are equal within the comparison's noise at every T_RH and both mass sets [M, same comparison]: worst
4e-5, 7e-5, 2e-5, 2e-4 with instant freeze-out's values against 4e-5, 7e-5, 2e-5, 3e-4 with the fit; N_eff
within 3e-5 and Omega_ncdm within 3.4e-4 with either. In the stage's y the two temperatures are close: 1.91
against 1.86 at 1 MeV, 1.18 against 1.21 at 3 MeV. The fit is dropped.

**As built.** `BbnNeutrinoEigenstate` takes T_ncdm = (4/11)^{1/3} and deg_ncdm = 1, and its distribution is
their Fermi-Dirac times the stage's ratio r = f (e^{y/T} + 1) with T = (4/11)^{1/3} z_end in y. It sets
`quadrature_strategy` = 5 (Fermi-Dirac) and `momenta_bins` = `momenta_bins_bg` = 6 unless its instance keys give
them (`kQuadratureNodes`); `NCDMBaseSpecies`'s three quadrature members are protected for this. The rule's nodes
are fixed in q = p / T_ncdm, and the stage's spectrum follows T_RH smoothly, so the sampling does too. The
Fermi-Dirac rule supports 1 to 17 nodes; more need another strategy. Verified through classy with no keys set:
the rows above for instant freeze-out's values.

## Amendment: the tables' notes in python (18 December, evening)

Thomas asked for the output tables' notes in python; the spectra's note holds z_end, which maps y to today's
momentum (p = y T_cmb / z_end), and the eigenstates' N_eff. Every getter built on an OutputTable
(get_background, get_thermodynamics, get_bbn, get_bbn_neutrinos, get_bbn_neutrino_spectra, get_primordial,
get_transfer, get_perturbations) now returns a `classy.Table` (`src/classy/_table.py`): a dict subclass, so that
indexing, iteration, `list()` and `isinstance(..., dict)` are unchanged, with the notes as the tuple `notes`.
The type is plain Python, imported once by the core as the exceptions are; an empty get_transfer() is an empty
Table too. The columns stay zero-copy views of the table. Tables pickle with their notes.

## Amendment: the masses from their sum and the ordering (18 December, evening)

Thomas decided [conversation, 18 December]: the density matrices already assume the measured mass splittings,
so the input is the sum of the masses and the ordering, with the normal ordering and its smallest sum as the
default. A sum below the ordering's smallest is allowed (a sampler may start at Sigma m_nu = 0) although it
breaks that assumption; the project's runs use the physical prior.

**As built.**
* Keys `bbn_neutrino_mass_sum` (eV; default the ordering's smallest sum) and `bbn_neutrino_ordering`
  (`normal`, the default, or `inverted`) replace `bbn_neutrino_masses`, so that the masses always agree with
  the splittings the stage oscillates with. A negative sum is a computation error (a sampler's rejected point).
* The ordering sets the stage's mixing (`SetNeutrinoMixing`): NuFIT 6.1 for the normal ordering, as before;
  for the inverted ordering NuFIT 6.0's best fit with SK atmospheric data (JHEP 12 (2024) 216, table 1:
  sin^2 theta_12 = 0.308, sin^2 theta_13 = 0.02231, sin^2 theta_23 = 0.550, Delta m^2_21 = 7.49e-5,
  Delta m^2_32 = -2.484e-3 eV^2), since nu-fit.org's 6.1 table could not be read from here [?: replace with
  6.1's when read]. The ordering is part of the stage's memo key; the sum is not, so varying it reuses the
  stage.
  **2026-12-19 (26.7.4): both orderings take NuFIT 7.0** (Esteban et al., arXiv:2612.27390, table 2, the
  variant "with ATM-tables": Super-Kamiokande, IceCube 2024 and ORCA, the successor of "with SK atmospheric
  data"). Normal: sin^2 theta_12 = 0.3038, sin^2 theta_13 = 0.02237, sin^2 theta_23 = 0.480, Delta m^2_21 =
  7.449e-5, Delta m^2_31 = 2.506e-3 eV^2. Inverted: 0.3034, 0.02244, 0.548, 7.437e-5, Delta m^2_32 =
  -2.505e-3 eV^2. The smallest sums become 0.058691 eV (0, 8.63, 50.06 meV) and 0.099351 eV (49.30, 50.05,
  0 meV). NuFIT 6.1's inverted-ordering table, read meanwhile over plain http, was never used.
* `NeutrinoMasses(sum, dm21, dm31)`: above the smallest sum the lightest mass (m1 for the normal ordering, m3
  for the inverted) is found by bisection so that the masses add up to the sum and keep both splittings
  [M, to 1e-13]; at the smallest sum the lightest is massless (0.0588 eV normal: 0, 8.68, 50.11 meV; 0.0989 eV
  inverted: 49.08, 49.84, 0 meV); below it the smallest sum's masses are scaled by sum / minimum, which is
  continuous at the minimum and reaches zero masses at a sum of 0. An eigenstate with zero mass joins the
  massless species, so the default builds two ncdm species (2 and 3, or 1 and 2 in the inverted ordering).
* The inverted ordering's stage at 12 momenta gives N_eff 3.043946 against 3.043940 in a standard history [M].

## Amendment: a BBN likelihood for Cobaya (18 December, evening)

Thomas asked for a BBN likelihood for the MCMC over T_RH. Builder's calls, each with its reason:

* **Where:** `classy.bbn_likelihood.BBN`, shipped in the classy package (`src/classy/bbn_likelihood.py`), so
  that it is versioned with the network whose derived parameters it reads, and reached in Cobaya as
  `likelihood: {classy.bbn_likelihood.BBN: null}`. It imports Cobaya only when it is used.
* **Helium's convention:** observed Y_p is quoted as the baryon fraction in 4He, 4 n_He4 / n_b (PDG review,
  below), while `YHe` is the mass fraction that recombination needs, 0.5-0.6% smaller [M: 0.24638 against
  0.24505 at CLASS's default omega_b]. New derived parameter `Yp_nucleon`, the network's 4 Y_He4.
* **Data:** the PDG's recommended values (B.D. Fields, P. Molaro, S. Sarkar, "Big-Bang Nucleosynthesis",
  revised August 2025, in the 2026 Review): D/H = (25.08 +- 0.29) x 10^-6 (12 absorbers, S = 1.08, eq. 24.2) and
  Y_p = 0.245 +- 0.003 (eq. 24.3) [P, read from the review].
* **Theory errors**, in quadrature, as fixed fractions of the measured values so that the normalisation does
  not move with the parameters: D/H 3%, half the 2.44-2.58e-5 span of published codes and rate sets against
  which the network's REACLIB rates give 2.498e-5 (the review: the d+d rates leave the predictions less
  precise than the measurement); Y_p 5e-4. Both are options, as are the data, `use_deuterium` and
  `use_helium`. [?: Thomas's choice of the D/H theory error; 3% is the builder's.]
* **Checked** through Cobaya 3.6.2 (Python 3.10, classy built for it): the likelihood receives D_H and
  Yp_nucleon from classy and equals the stated Gaussian to 1e-10; at T_RH = 3 MeV its log-likelihood is -7.6
  (Y_p 0.2544). Test: `python/test_cobaya.py`.
