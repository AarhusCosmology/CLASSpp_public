# Precision files

CLASS++ ships one set of compiled defaults (`include/precision.h`) and a small
number of `.pre` files that override them. Pass one as the second argument:

```
./class my_model.ini pre/precision_precise.pre
```

Every number quoted in these files was measured, not estimated. The metric is

> **S** = the standard deviation of Δχ² against a converged reference, over 120
> draws from the Planck 2018 `base_mnu` posterior, through the Planck 2018
> `plik_lite` TTTEEE likelihood.

A constant offset in Δχ² cancels in the posterior and is not penalised; what
biases parameters is how Δχ² *varies* across the parameter space, and S measures
exactly that. S ≈ 2 × the induced parameter bias in σ, so S = 0.5 is roughly a
0.1σ shift. The reference is itself converged to S = 0.008.

| file | S | speed vs defaults | use it for |
|---|---|---|---|
| *(compiled defaults)* | 0.387 ³ ⁴ ⁵ ⁶ ⁷ ⁸ ⁹ ¹⁰ ¹¹ | 1.00× | everything |
| `precision_precise.pre` | 0.009 | ~60× slower | reference-grade, for convergence tests |
| `precision_pre_2026_08_21.pre` | 1.725 | 2.2× slower | reproducing results from before 2026-08-21 |
| `precision_pre_2026_10_09.pre` | 0.387 | 2% faster on one thread | reproducing results from 2026-08-21 to 2026-10-09 |
| `precision_pre_2026_10_21.pre` | 0.387 ³ | 15% slower on one thread, 20% with halofit | reproducing results from 2026-10-09 to 2026-10-21 |
| `precision_pre_2026_10_27.pre` | 0.387 ³ | 8% slower on one thread, 61% on w0waCDM | reproducing results from 2026-10-21 to 2026-10-27 |
| `precision_pre_2026_11_05.pre` | 0.387 ³ | as fast | reproducing results from 2026-10-27 to 2026-11-05 |
| `precision_pre_2026_11_16.pre` | 0.387 ³ | 2% slower on one thread | reproducing results from 2026-11-05 to 2026-11-16 |
| `precision_pre_2026_11_27.pre` | 0.387 ³ | as fast; with tensors 17% faster | reproducing results from 2026-11-16 to 2026-11-27 |
| `precision_pre_2026_12_23.pre` | 0.387 ³ | as fast | reproducing results from 2026-11-27 to 2026-12-23 |
| `precision_pre_2026_12_30.pre` | 0.387 ³ | as fast; with dark radiation (`idr`) 5 to 7 times slower | reproducing results from 2026-12-23 to 2026-12-30 |
| `act_dr6.pre` | — ¹ | 1.8× slower ² | ACT DR6 and SPT-3G D1: temperature, polarisation and lensing |

¹ Not scored on `plik_lite`. Its own metric is the distance to a converged reference
through ACT-lite, SPT-3G D1 lite, ACT DR6 + Planck PR4 lensing and the φφ part of SPT-3G
MUSE, at a ΛCDM point and at the best fit of self-interacting neutrinos + DRMD to the H0
World Cup data, as the bound it gives on the parameter shift. For the four likelihoods
together: 0.12σ and 0.16σ, against 0.19σ and 0.22σ for the defaults. The version before
2026-10-29 was 0.14σ and 0.54σ: its neutrino lines, the defaults of 2026-08-21, put all
three self-interacting neutrinos on a short hierarchy. ACT-lite uses no multipole above
ℓ = 6325 although it asks for 9001; the file's header says how to cut the request. See
`docs/superpowers/specs/2026-10-29-act-dr6-small-scale-preset-design.md` (and, for the
first version, `docs/superpowers/specs/2026-09-30-act-dr6-precision-design.md`).
² ΛCDM at `l_max_scalars = 6327`, one thread, both sides, on 2026-12-26: 1.8 s against 1.0 s. It was
3.3 s until that day, half of it `accurate_lensing`, which the file no longer sets (footnote ¹⁰).
³ Measured on the defaults of 2026-08-21. On 2026-10-09 three neutrino knobs went
back to their earlier values (see the table under **Tensors** below); S has not been
re-measured since.
⁴ On 2026-10-21 the cuts on the scalar CMB transfer functions became l-dependent: the
transfer stage is 25% faster and, on Planck PR4 CamSpec + ACT DR6 lensing + DESI DR2, the
cosmological bias of the defaults went from 0.175 to 0.153σ. Not re-measured on
`plik_lite`. Every preset above pins the constant cuts it was measured with. See
`docs/superpowers/specs/2026-10-21-transfer-neglect-per-l-design.md`. The same day the
linear sources were continued past the last perturbation mode: the CMB lensing source,
which had stopped there and left C_L^φφ 2–3% low at L ~ 3000, and the linear spectrum
halofit and HMcode integrate, which let the non-linear floor come down from 5 to 2/Mpc.
On the same likelihoods the bias went to 0.148σ. In runs without a non-linear method it
moves lensed TT and EE by at most 4e-5 and 7e-6, so the measured presets are not pinned
for it; the `precision_pre_*` files are. See
`docs/superpowers/specs/2026-10-21-lensing-source-extrapolation-design.md`.
⁵ On 2026-10-27 four things changed. The C_l are interpolated in ℓ by a spline built for the
acoustic oscillation, and `l_linstep` went from 40 to 50 (4% faster on one thread). The
radiation-streaming and visibility triggers went from 26 and 0.008 to 45 and 2e-3: lensed EE
had been 8.3e-3 off a converged reference, 2.3σ for a cosmic-variance-limited measurement, and
is 1.2e-3 off now. The flat-space Bessel functions are sampled at 12 points per period instead
of 8. Dark energy fluids run the explicit rkdp45 perturbations evolver, as accurate as ndf15
and 35% faster on w0waCDM.

Against a reference converged further than the one above, on the same likelihoods, the
cosmological bias of the defaults is now 0.138σ for ΛCDM (0.077 before) and 0.144σ for
w0waCDM (0.137). The spread of Δχ² is 0.42 (0.72) and 0.41 (0.84). ΛCDM runs at the same speed
on one thread. The lower bias before came from the cheap triggers cancelling the error of the
Bessel interpolation and of three other transfer-stage discretizations.

The same day the k range of the scalar C_l stopped following the lensing headroom, which went
from 500 to 1000 multipoles (see **Tensors** below). `act_dr6` and `precise` set their own
`l_linstep`, triggers and headroom. The
`precision_pre_*` files pin the old values, and their headers say how to restore the old k range
and the fluid's evolver. See `docs/superpowers/specs/2026-10-27-precision-sync-design.md`.

⁶ On 2026-11-05 the metric drivers of the ncdm hierarchy began to be normalised to the ρ+p of
the background grid (`ncdm_driver_normalisation`). The quadrature had missed it by 2e-3 on the
default synchronous grid, so the neutrinos did not conserve energy and momentum. For one
0.06 eV neutrino at the Planck best fit the C_l move by at most 1.5e-4 and P(k) by 1.7e-4, all
of it towards a 32-bin Laguerre grid, which the default grid now matches to 2e-5; for 1 eV, TT
at ℓ < 20 moves by 2.9e-3. One thread is as fast. A decaying ncdm (`ncdm_decay_dr`) is normalised
on its single grid: for a production-like parent (Γ = 1e5, 0.3 eV, 16 trapezoid bins) synchronous TT
at ℓ < 20 was 1.2e-3 off a 32-bin Laguerre grid and is 8e-6 off now, 1.7% slower. Not re-measured on
`plik_lite`. The same day,
in Newtonian gauge only, modes with k < 5 a₀H₀ began to be integrated at a tolerance tighter by
(k / 5 a₀H₀)² (`tol_perturb_newtonian_k_over_a0H0`): the comoving density cancels δ against
3aHθ/k² there, and P(k) at k = 1e-5 h/Mpc was 18% off synchronous for a 1 eV neutrino. A
Newtonian CMB + P(k) run is 1% slower. See #497.

⁷ On 2026-11-16 `start_small_k_at_tau_c_over_tau_h` went back from 0.006 to 0.0015, its value
before 2026-08-21 and the value of class_public. The later start saves no run time, and it left
the lensed EE of ΛCDM 0.32% off a converged reference at ℓ = 6. It is 0.11% off now. TE at
ℓ < 30 and P(k) at k < 1e-3/Mpc were 0.14% and 1.5e-4 off a run that starts at τ_c/τ_H = 1e-4,
and are 0.01% and 3e-5 off now. Tensor TT and BB at ℓ = 2 were 0.16% and 0.35% off a run that
starts at 4e-4, and are 0.03% and 0.07% off now. Above ℓ = 30 the C_l change by less than 2e-7,
so S does not change. One thread is as fast. See the table under **Tensors** below.

The same day `l_switch_limber` went from 40 to 30, the value of class_public. C_L^φφ at
L = 30–39 is 7e-4 off a run without Limber, against 1.6e-4 with 40. At L < 30 and L ≥ 40 the
two are equally far off, and the lensed TT and EE differ by 2e-6. One thread is 2% faster.
`act_dr6` and `precise` keep 40.

⁸ On 2026-11-27 the k range of the tensor and vector C_l began to follow the scalar form,
k_max τ0 = max(1.8 l_max, l_max + 1500) instead of 1.8 l_max (`k_max_tau0_above_l_max_tensors`,
`k_max_tau0_above_l_max_vectors`). The source of the gravitational waves is not damped, so the
tail of the Bessel functions above ℓ carries tensor power up to the cut of the B transfer
function, about ℓ + 1400 in k τ0. At `l_max_tensors = 500`, tensor BB at ℓ = 200, 300 and 400 was
1e-2, 3e-2 and 8e-2 off a reference without transfer cuts, and is 1e-3, 2e-3 and 6e-3 off now:
the cut sets that error, and it does not depend on `l_max_tensors`. Vector EE was up to 5% off at
ℓ ≤ 450 for `l_max_vectors = 500`, 1.4e-4 now. Scalars do not change, so S does not. A lensed
run with scalars and tensors is 20% slower on one thread and 17% on eight. See
`docs/superpowers/specs/2026-11-27-tensor-vector-k-range-design.md`.

⁹ On 2026-12-23 `transfer_neglect_late_source` went from 400 to 1200: the ℓ above which the CMB
polarisation sources after the end of the visibility peak are neglected. Against a run without
the cut, EE was up to 1.1e-3 off at ℓ = 400–800 and 2.5e-4 at ℓ = 801–1500, and tensor BB 1.5e-3
at ℓ = 400–800. All spectra are within a few 1e-6 now. One thread is as fast. The same day the late
temperature sources T1 and T2, which obeyed the same cut, began to be kept at every ℓ: TT changes
by 1e-4, up to 3e-4 in closed space, and the preset does not restore that.
Not re-measured on `plik_lite`. See
`docs/superpowers/specs/2026-12-23-transfer-bessel-projection-design.md`.

¹⁰ On 2026-12-26 the default lensing mode got a tapered upper limit and corrected weights at θ = 0,
at the same cost. Against a full-sky quadrature, at `l_max_scalars = 3000`, lensed TT was 8e-4 off
at ℓ = 2500–3000 and is 6e-5 off now, and BB 7e-3 and is 9e-4. At ℓ = 3500–5000 of `act_dr6.pre`
TT was 2e-2 off and is 4e-5. The bias on Planck + ACT + SPT + DESI does not change (0.177σ). No
preset restores the old quadrature. See
`docs/superpowers/specs/2026-12-26-fast-lensing-quadrature-design.md`.

¹¹ On 2026-12-30 `idr_streaming_approximation` was switched on. It concerns only runs with
interacting dark radiation (`N_idr`, `xi_idr`): P(k) moves by up to 3e-4 for ΔN_eff = 3 and by 2e-5
for 0.34, TT and EE by at most 2e-5. `precise` keeps it off. The same day grey-body and
thermal-axion ncdm, and dark radiation without `idm_dr`, went from ndf15 to rkdp45. See
`docs/superpowers/specs/2026-12-30-dark-radiation-and-ncdm-evolver-defaults-design.md`.

## Two things these files do not cover

**Low-ℓ EE.** `plik_lite` starts at ℓ = 30, so nothing below that entered the
objective these settings were tuned on. `precise` leaves `k_step_super` at a
cheap rung, which puts the ℓ = 2–29 EE residual at 1.14× the full-sky cosmic
variance of a multipole. τ is measured there. Set `k_step_super = 0.002` before
pairing it with a low-ℓ EE likelihood (Planck lowE, SRoll2); it costs about 10%. **The compiled defaults do not have
this problem** — they carry `k_step_super = 0.002` for exactly this reason.

**Nonlinear.** `non linear = none` throughout. The halofit and HMcode knobs were
never exercised and are at their own defaults. Linear P(k) *was* measured: the
defaults are accurate to ~0.2% rms over 10⁻³ < k < 10 h/Mpc. An rms hides the high-k
end, though: with massive neutrinos the defaults of 2026-08-21 were 3.8e-3 low at
k = 5/Mpc, which is why three neutrino knobs went back on 2026-10-09. The *nonlinear*
spectrum is a different matter. Until #399, `nonlinear_min_k_max = 5` truncated the
integrals halofit needs, costing 5–9% at k ≳ 0.5 /Mpc. Since 2026-10-21 the linear
spectrum is continued past the last mode in its high-k form and trusted up to
`k_max_extrapolated` = 70/Mpc, so the floor came down to 2/Mpc and P_NL stays within
6e-4 of modes solved to 70/Mpc up to z = 3. Only `act_dr6.pre` touches these knobs: it
solves the modes to 10/Mpc, because the continuation has the high-k form of cold dark matter,
which dark acoustic oscillations break.

**What the presets still carry.** The compiled defaults hold eight knobs back from
the campaign's configuration (table above). `precise` no longer overrides
`k_max_tau0_over_l_max`, because a reference-grade preset that is 12% wrong on
tensor BB is not a reference; that cost S 0.0083 → 0.0087. Its header names the
low-ℓ EE knob it still leaves cheap, and the line that fixes it.

`precision_fast.pre` and `precision_tuned.pre` were removed on 2026-10-27. They
were the campaign's own settings (S 0.554 at 2.4× the speed of the defaults of the
time, and 0.301 at 1.7× slower), so they reintroduced the low-ℓ EE, P(k)-truncation,
lensing-headroom and tensor-BB issues, and since then the defaults have become fast
enough that they no longer earned their place.

**Tensors.** The campaign scored scalars only, at ℓ ≥ 30, with no `mPk`. **Eight**
knobs are therefore held at their pre-2026-08-21 values in the compiled defaults,
because that objective could not constrain them:

| knob | what it would have broken |
|---|---|
| `k_step_super` | low-ℓ EE, hence τ — the residual reached 1.6× cosmic variance |
| `k_min_tau0` | P(k) below k ≈ 3×10⁻⁴ h/Mpc, to 2.5% |
| `delta_l_max` | lensing headroom — the lensed spectrum degrades to 7% at the top of the requested range (1000 since 2026-10-27) |
| `k_max_tau0_over_l_max` | tensors need a wider k range per ℓ than scalars; a tensor scenario went to 2.5% |

| `ncdm_fluid_trigger_tau_over_tau_k`, `l_max_ncdm`, `tol_ncdm_synchronous` | P(k) with massive neutrinos: 1.3e-3 low at k = 1/Mpc, 3.8e-3 at k = 5/Mpc (restored 2026-10-09) |
| `start_small_k_at_tau_c_over_tau_h` | low-ℓ EE, hence τ: 0.32% off at ℓ = 6 instead of 0.11%, for no gain in run time (restored 2026-11-16) |

Each was caught by running the reference-comparison workflow and asking, for
every failing scenario, whether the new defaults are *closer to a converged
reference* than the old ones — not merely different from them.

Since 2026-10-27 the scalar k range follows the multipoles asked for, not the lensing headroom
above them: k_max τ0 = max(`k_max_tau0_over_l_max` l_max, l_max + `k_max_tau0_above_l_max`).
`act_dr6` and `precise` take the new rule (`precise` 30% faster, the same spectra to 0.1 CV).
Since 2026-11-27 the tensors and vectors take the same form with their own margin, 1500
(`k_max_tau0_above_l_max_tensors`, `_vectors`): at 1.8 l_max alone tensor BB at `l_max_tensors =
500` was 3% low at ℓ = 300 (footnote ⁸).

A fifth, `tight_coupling_trigger_tau_c_over_tau_k`, was **split by mode** instead
of held back. It cost 14% on tensor BB over ℓ = 100–300 at the campaign's value,
because while the tight-coupling approximation is on the tensor equations set the
photon polarisation quadrupole — the entire B-mode source — identically to zero,
and unlike the scalar case there is no higher-order closure to fall back on
(every `tight_coupling_approximation` scheme gives bit-identical tensor output;
the selector is only ever consulted from the scalar branch). Scalars keep the
loose, measured-good 0.04; tensors get their own
`tight_coupling_trigger_tau_c_over_tau_k_ten`, still 0.01. Splitting rather than
reverting keeps 26% of the runtime, and follows the `_ten` convention CLASS
already uses for `l_max_g_ten` and `l_max_pol_g_ten`.

## Reproducing these numbers

The harness lives on the **`benchmarks/precision-campaign`** branch, under
`benchmarks/precision/` — it is deliberately kept off `master`, like
`benchmarks/class-public-comparison`. `s23_write_pre.py` regenerates this
directory; `paths.py` takes its locations from the environment. The campaign
report explains the method and the measurement behind every claim above:

<https://claude.ai/code/artifact/bc8ddc19-fd2d-4de7-a05c-58c974af45b9>
