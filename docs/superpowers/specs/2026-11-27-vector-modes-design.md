# Vector modes

**Status (2026-11-27):** built and verified, branch `vector-modes` on master 25a5f45c (after the
TAM hierarchy, #510). Changed from the design while building: the ur hierarchy follows the
photons' basis (departure 7); classy's `raw_cl` takes a `mode`. Results under Verification.

**Credit.** Vector modes in CLASS are Cyril Pitrou's work: the equations, both photon bases,
the tight-coupling scheme, the `iso` and `oct` initial conditions and the vector spectrum,
released in class_public v3.4.0 and described in Khalife & Pitrou, arXiv:2410.03612. This
port moves them into the CLASS++ species structure and fixes what the verification below
finds. The code, the commits and the PR credit him the same way.

Evidence tags: **[M]** measured here, **[C]** the code says so (CLASS++ or class_public
v3.4.x), **[P]** stated in a paper, not re-measured, **[?]** no evidence yet.

## Goal

Parity with class_public v3.4. There is no concrete model behind this. Done means: every
figure of 2410.03612 for the `iso` and `oct` initial conditions could be produced with
CLASS++, that is
- the time evolution of V, v_b, v_γ, v_ν, the neutrino quadrupole N₂ and the slip δv at
  given k (`k_output_values`);
- the vector TT, TE, EE and BB spectra on their own (`clv.dat`, classy), and the lensed total
  with scalars and tensors;
- `r_v` and `n_v` as input, for a fit.

The third initial condition of the paper (SMD) is not in class_public. It needs a species
whose anisotropic stress switches on at z*, which is a model, so it is out.

## Scope

**In:** photons in both bases, baryons, ur, ncdm (`vector_method = massless | exact`),
the two initial conditions, the primordial vector spectrum, sources, transfer, spectra,
`k_output_values` and `wTk` output, classy.

**Out:**
- Every other species. dr, idr, dncdm and the rest do not source V, as in class_public.
  They get vector hierarchies the day a concrete model needs them. Until then they are
  silently absent, as their tensor modes are today; dncdm with `vector_method = exact` is
  an error, as with tensors.
- SMD (above).

## What exists today

`perturb_init` stops on vector modes ("Vectors not coded yet") **[C]**. Behind that stop is
the skeleton from before class_public v3.4.0: photons in the optimal basis and baryons, no
initial conditions, no sources, no ur. The port replaces it.

The skeleton also shares three indices between modes: `index_tp_t1_` (scalars and vectors),
`index_tt_t1_` (scalars and vectors) and `index_tt_b_` (vectors and tensors) **[C]**. With
two of those modes in one run, the later definition overwrites the earlier one. class_public
v3.4.0 gave vectors their own indices; so will we.

## Design

The vector modes follow the tensor modes as CLASS++ structures them today.

**Photons.** Both leaves implement the vector hooks with Pitrou's equations: the optimal
basis of 1305.3261 (F_l^(1), G_l^(1), stored raw, from l = 0), and TAM (Θ_l^(1) from l = 1,
E_l^(1) and B_l^(1) from l = 2, with ₛκ_l^m at m = 1 from the existing `Coefficients`).
`PhotonsSpecies` gains pure photon-only vector hooks, as for tensors, so that the module
never reads a photon multipole:
- the hierarchy's start when tight coupling ends, from the tight-coupled state (photon
  dipole and quadrupole);
- the photon dipole (the drag on the baryons, and output);
- the polarisation source P^(1);
- the anisotropic stress in the equation of V;
- the photon columns of the vector `k_output` table.

TAM runs one multipole beyond `l_max_g_vec` and `l_max_pol_g_vec`: Θ₁ … Θ_{L+1} are as many
as F₀ … F_L. This is the reason the tensors got +2, and class_public's convention.

**Baryons and tight coupling.** The vector baryon velocity stays in the module, as the
scalar baryon–photon system does. While tight coupling is on, its slot holds the velocity of
the tight-coupled fluid, and the baryon and photon velocities follow from the slip
(2410.03612 §2.2.4). The triggers are the scalar ones, as in class_public.

**ur.** One module-owned vector hierarchy, as for tensors. It holds ur, plus ncdm in the
massless approximation (the default), weighted by 3P. It is written in the photons' basis
(the photon leaf supplies its collisionless equations), as in class_public: for m = 1 the
optimal basis is not exact in curved space even for unpolarised radiation, unlike m = 0 and
m = 2 (departure 7). The hierarchy is dropped while radiation streaming is on, as in
class_public.

**ncdm, `vector_method = exact`.** `NCDMBaseSpecies` gets the vector hooks the tensor ones
have: registration, derivatives, initial conditions, the contribution to the anisotropic
stress. The q-dependence of the metric terms is derived here, not copied: class_public marks
its synchronous-gauge term "TBC", and the two gauges disagree on where ε/q goes **[C]**. The
gauge test below decides.

**Metric.** V in both gauges, V′ = −2aHV − 3Π/k (2410.03612 eq. 2.12). As in class_public,
the synchronous gauge is a change of frame for the velocities, v^sync = v^newt − V. The
skeleton's h_v goes.

**Initial conditions.** `ic_v = iso, oct` (class_public's key and default `iso`):
2410.03612 §3.1 and §3.2, written in the synchronous frame and moved once into the Newtonian
frame. Start time: also om·τ < `start_vectors_at_omega_tau` (0.01, class_public's key and
value), because V starts as 1 − c_H τ.

**Sources, transfer, spectra.** Vector temperature has a j = 1 and a j = 2 term, with their
own indices. The polarisation source keeps the CMBFAST sign, as for scalars and tensors. The
spectra add the vector BB integrand, which the skeleton lacks; vectors contribute nothing to
lensing or number counts. `clv.dat` is written when more than one mode is present (it is
missing today) **[C]**.

**Primordial.** `r_v`, `n_v`, `alpha_v`: A_v = r_v A_s, the same for both initial
conditions.

**Output.** The vector `k_output` table gets class_public's TAM columns (V, θ_b, the Θ_l and
E₂, B₂, the N_l) whatever the basis, and the slip δv. `wTk` adds V, θ_γ, θ_b and θ_ur to the
transfer tables (`tk_v`). classy: `get_perturbations()['vector']`, and
`raw_cl(lmax, mode='total' | 'scalar' | 'vector' | 'tensor')` for one mode's C_l.

## Where CLASS++ departs from class_public

Each was checked against class_public v3.4.3 on the same settings. The class_public builds:
`benchmarks/vectors/cp_v343_fix` (fixes 1 and 2), `cp_v343_ncdm` (and the ncdm terms of 5).

1. **Newtonian initial conditions.** class_public adds V to θ_b and to the neutrino dipole
   twice in Newtonian gauge. Vector C_l then differ between the gauges by 83 % (iso) and by
   a factor of 10⁶ (oct) **[M, `benchmarks/vectors/gauge_check.py`]**. With the second
   addition removed, EE and BB agree between the gauges to ≤ 6e-4 **[M]**.
2. **A stale V′ in the Newtonian source.** class_public's j = 1 temperature source reads V′
   from the metric workspace, which at that point holds the last derivative call's value, not
   the source time's. With `dy[V]` instead, its iso TT gauge gap falls from 1.5 % to 3e-4
   **[M]**. CLASS++ recomputes the metric at the source time.
3. **Late vector temperature sources.** class_public drops them above
   `transfer_neglect_late_source`. The late source is V′e^{−κ} on the j = 1 radial function
   in Newtonian gauge but kVe^{−κ} on the j = 2 one in synchronous gauge, so the cut changes
   the gauges differently: with fixes 1 and 2, class_public's oct TT gauge gap is 1.1 % median
   (10 % max) with the cut and 6.7e-4 (1.2 % max) without it **[M, `gauge_check2.py`]**. Vectors keep their
   late temperature sources. What remains of the TT gap is the time sampling of these two
   forms: `perturb_sampling_stepsize` 0.06 → 0.0075 takes the CLASS++ oct gap from 5.8e-4 to
   6.9e-5 median (7.6e-3 → 5.3e-4 max, l ≤ 1500); transfer-side precision and the tight-coupling
   triggers do not move it **[M, `tt_gap_ladder*.py`]**.
4. **The TAM polarisation closure.** Eq. (10) of 2005.12119 closes E and B with
   (l + 3) cot_K, a 1/(l − 2) term and an E–B term m q/l, whatever m. class_public's vector
   closure uses (l + 2), 1/(l − 1) and 2q/l **[C]**: those are the temperature ones for m = 1,
   and coincide with eq. (10) only for m = 2. CLASS++ follows the paper.
5. **ncdm (`vector_method = exact`).** In the synchronous gauge the metric changes momenta by
   dq/dτ = −q h′ᵢⱼnⁱnʲ/2 whatever the mass (Ma & Bertschinger, astro-ph/9506072), so the V term
   of Ψ₁ is the massless one times −¼ dln f₀/dln q, as for the scalar and tensor ncdm in both
   codes. class_public's vector term carries an extra q/ε (marked "TBC") and its Newtonian
   term lacks the matching ε/q of the boost, so it is gauge-consistent but differs: up to
   0.3 % (median, m = 0.5 eV, oct), 1e-4 at m = 0.06 eV **[M, `ncdm_qeps.py`]**. CLASS++
   moves each momentum bin to the Newtonian frame with its own ε/q, in the initial
   conditions and in V′ and d(ε/q)/dτ. Two traps for this comparison: the gauges use
   different momentum grids by default (`tol_ncdm_synchronous` 4 bins, `tol_ncdm_newtonian`
   8), so a gauge test needs one `tol_ncdm`; and class_public's grid does not converge
   (`tol_ncdm` 1e-7 → 1e-8 moves its oct C_l by 0.34 %; CLASS++'s by 3e-7), which is the
   remaining 0.36 % between the codes **[M, `ncdm_qladder.py`]**.
6. **Radiation streaming.** class_public's baryon equation assumes a vanishing photon dipole
   in the synchronous frame, but its sources and output assume one in the Newtonian frame,
   as the paper says (Θ_l = 0 for l ≥ 1) **[C]**. CLASS++ uses the paper's choice in both.
   Radiation streaming starts after reionization, so this should not show **[?]**.
7. **None for ur** (the design said ur would stay optimal under TAM). With TAM photons and an
   optimal ur hierarchy, oct EE at l = 2 moved by 57 % at Ω_k = 0.05 and depended on the
   gauge **[M]**: for m = 1 the optimal basis's free streaming is not exact in curved space.

8. **The l interpolation.** The oct spectra have deep troughs (D_l^EE 40 times below the
   peak at l = 300). Against `l_linstep = 2`, CLASS++'s default step of 50 with the cubic
   spline was 13 % off there (BB, l = 516; 1e-3 median), class_public's step of 40 7 % **[M,
   `lstep.py`]**. The vector spectra now use the acoustic spline of the scalar ones, BB
   included: 7 % (BB) and 1.3 % (TT) at no cost, iso unchanged within 2e-4. `l_linstep = 10`
   takes oct to 4e-4 for +50 % run time; the l list is shared by all modes, so it would also
   slow the scalars of a run with both. It stays a user choice, documented.

## Approaches rejected

- **Porting class_public's vector code as one block in the module**, behind
  `switch (hierarchy)`, as it is there. The TAM PR moved every photon multipole out of the
  module; this would put them back.
- **A species-owned ur vector hierarchy.** The massless approximation mixes ur and ncdm in one
  hierarchy, which belongs to no single species. The tensor modes already own it in the module.
- **Vector hierarchies for every free-streaming species now.** Nothing would test them.

## Verification

Results on 2026-11-27, CLASS++ binary FAST_MATH=OFF; scripts in `benchmarks/vectors/`.

1. **Gauge invariance [M].** Flat, both bases, l ≤ 500: EE and BB ≤ 3e-6, TT 6e-5 (iso) and
   1e-3 (oct), the time sampling of departure 3. Ω_k = ±0.05 with TAM: EE and BB ≤ 3e-6 up to
   l = 400, TT ≤ 1.6e-3. ncdm exact (m = 0.5 eV, one `tol_ncdm`): EE and BB 1e-6. The optimal
   basis in curved space is gauge dependent (EE at l = 2: 15 %, oct, Ω_k = 0.05).
2. **The two bases [M]** with long hierarchies in flat space: ≤ 1e-6 (TT 4e-8). In curved
   space the optimal basis moves EE at l = 2 by −13 %/+10 % (iso) and −52 %/+86 % (oct) at
   Ω_k = ±0.05. The default stays `optimal` in curved space too, with no switch and no warning:
   who runs vector modes in curved space chooses `hierarchy = tam` (explanatory.ini says why).
3. **class_public v3.4.3** with fixes 1 and 2, synchronous gauge, flat, massless neutrinos,
   late sources kept in both [M, `trough*.py`]: with `l_linstep = 2` in both codes, oct agrees
   to ≤ 3e-4 at every l, troughs included; at the defaults iso agrees to 1e-3 and oct to 2e-4
   at l = 100 but by 2–5 % in its troughs at l = 300–600, which is each code's l interpolation
   (departure 8).
4. **CAMB 2.0.5 [M, `camb_vec.py`].** Its regular vector mode is `iso` with the same
   normalisation (σ = V = 1 initially, A_v = r_v A_s, n_v = 0 scale invariant): TT ≤ 7e-4
   at every l from 2 to 1300, EE, BB and TE 1e-3 for 50 ≤ l ≤ 700. At low l polarisation
   differs by 1–2.5 %, where CLASS++ is converged to 2e-3 and CAMB's own EE at l = 2 moves
   by 19 % with its AccuracyBoost.
5. **Scalars and tensors untouched [M]:** the 32 output files of five A/B runs (synchronous
   and Newtonian, open and closed, tensors exact with TAM) byte-identical to master.
6. **Tight coupling [M, `tca_continuity.py`].** Every k_output column is continuous to
   ≤ 3e-7 where tight coupling ends, in both bases and gauges, except B₂: it is second order
   in 1/κ′, like Θ₃ and E₃, so first-order tight coupling leaves it at zero, and it relaxes to
   (k/3κ′)E₂ within a fraction of τ_c. It enters no source.
7. **Tests.** C++: the m = 1 coefficients (flat and curved) and the tight-coupled state read
   back the same in both bases (`photons_tam_test`); gauge invariance, the bases, curved
   space, exact ncdm and CAMB's TT (`vector_modes_test`, 2.6 s). classy (`test_vectors.py`):
   the modes add up to the total, gauge invariance at l_max 100, the k_output columns, the
   input errors.
8. **The paper [M, `paper_quantities.py`].** Every quantity of the iso and oct figures of
   2410.03612 comes out of classy: the time evolution at k = 0.01 and 0.1, the slip for the
   magnetic field, vector BB alone and lensed with scalars and tensors, each mode's D_l.

Found on the way, not part of this work:
- The tensor C_l depend on `l_max_tensors` far below it: flat BB at l = 300 moves by 2.5 %
  between l_max_tensors 500 and 1000, by 17 % at l = 490; curved space is worse **[M]**. The
  scalar modes have `k_max_tau0_above_l_max` for this; tensors and vectors do not. Vectors
  are stable in flat space, but in open space the top 10 % of their l range is affected.
  Doubling `k_max_tau0_over_l_max` removes it below l = 400 **[M]**: issue #512.
- `l_linstep = 1` gets the run killed, on master too **[M]**.
