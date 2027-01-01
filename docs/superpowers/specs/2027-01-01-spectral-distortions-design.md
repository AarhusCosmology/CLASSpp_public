# Spectral distortions of the CMB, up to their anisotropies (2027-01-01)

**Status 2027-01-01:** stages 1 and 2 built on branch `spectral-distortions`, revised after an independent review. Stages 3 and 4 are outlined here and get a
spec of their own before they are built. Evidence tags: [M] measured here, [C] the code says so, [P] the literature says
so, [?] not checked.

## Why

FOSSIL, a spectrometer for 50 GHz to 2 THz, is one of four candidates for ESA's M8 mission; the studies run in 2027 and
the selection is expected in 2030 (ESA, 2026-11-19). It expects sigma(mu) = 1.5e-8 from the monopole spectrum and 5e-9
with spatial information (arXiv:2609.17618) [P]. LambdaCDM gives mu = 1.9e-8 [M]. CLASS++ could not compute any of this.

The goal is stage 4, the anisotropies of the distortions: their cross-correlation with the CMB temperature and
polarisation probes primordial non-Gaussianity at k ~ 10 to 1e4 / Mpc and heating that differs from place to place.
It needs the mean distortion as a source, and a mean distortion computed in another way as a check. That is stage 1.

| Stage | What | State |
|---|---|---|
| 1 | heating history, mu, y and the spectrum Delta I(nu) of the sky average | built |
| 2 | the channels of FOSSIL | built |
| 3 | the acoustic heat from the photon hierarchy | measured, and not needed for mu: not built |
| 4 | anisotropies, with the frequency hierarchy | outlined |

## Credit

The heating history follows the distortions module of class_public v3 by Nils Schoeneberg and Matteo Lucca
(arXiv:1910.04619). The thermalisation is Jens Chluba's Green's function (arXiv:1304.6120), computed with his CosmoTherm,
and the definition of mu and y over the channels of an instrument is that of Chluba & Jeong (arXiv:1306.5751). New here:
the spectrum straight from the Green's function, the fit in place of tables for each detector, and the calibration of
z_th.

## Stage 1: the sky average

**Heat.** d(Q/rho_g)/dln(1+z) from three sources: acoustic waves (the analytic formula in k_D, with the amplitude
1/(1 + 4 f_nu/15), f_nu the share of the radiation that streams freely), the adiabatic cooling of the baryons (negative), and decaying or annihilating dark matter.
1/k_D^2 is integrated by the module itself from z = 5e6 down, so 'compute damping scale' is not needed.

**Baryons and the amplitude** (added in 27.6.1). The energy of the waves also falls as (1+R)^(-1/2), R = 3 rho_b/(4 rho_g), while the baryons get heavier (Hu &
Sugiyama, astro-ph/9407093). class_public leaves that out. Measured against the heat from the photon perturbations themselves, with polarisation [M]:

| z | 15000 | 10000 | 5000 | 3000 | 2000 | 1500 |
|---|---|---|---|---|---|---|
| real heat of all waves over the formula, without the factor | 0.965 | 0.949 | 0.909 | 0.875 | 0.871 | 0.921 |
| with it | 0.986 | 0.980 | 0.968 | 0.967 | 1.006 | 1.108 |
| with it, both only for k > 0.12/Mpc | 0.986 | 0.982 | 0.959 | 0.928 | 0.890 | 0.857 |

The formula only has waves with k > 0.12/Mpc (`k_min_acc_diss`). For those it is too high at late times, because matter weakens the driving of waves that enter the
horizon late: with omega_cdm = 0.001 and the same R the last row is 1.001 at z = 5000, and 0.940 without the factor [M, in review]. The waves that are left out
compensate for part of that, so the agreement of the second row at z = 2000 to 3000 is partly luck. The factor lowers mu by 0.4% and y by 7.6% (6.6% of the part from acoustic waves).

**Spectrum.** Delta I(nu) = integral of heat x [V(z) G(nu, z) + (1 - V E)/4 x temperature shift], where G is the
tabulated Green's function, E its energy and V = exp(-(z/z_th)^2.5). Energy is conserved by construction.

**mu, y, g** are the least-squares fit of the three known shapes to this spectrum over the channels. The rest is the
residual distortion, given as a spectrum.

Approaches considered:

| Approach | For | Against |
|---|---|---|
| Port class_public's module | same numbers to all digits | tables per detector, made by a Python script that the C code runs; its principal components only matter with an instrument's noise; 4100 lines |
| Branching ratios (z_mu,y and visibility) | ten lines | mu off by 15% (sharp transition: 1.63e-8 against 1.91e-8 [M]) |
| **Green's function and a fit (chosen)** | any channels, no scripts, the residual comes for free, 550 lines | a 0.25 MB data file |

The fit is not an approximation to class_public's scheme but the same thing: orthogonalising the shapes and projecting
each redshift equals a least-squares fit, and the fit is linear in the heat. It reproduces the branching ratios of its
PIXIE table to 2e-5, with its z_th and its temperature of the table [M].

**The data file.** CosmoTherm's table has 4190 frequencies and 11.7 MB. 150 frequencies, uniform in ln x, reproduce it to
3e-6 with a cubic spline [M]. It is stored as a pure number, divided by 2(kT)^3/(hc)^2 at the table's own 2.726 K.

**z_th = 2.0e6.** The energy in the table's distortion and in its temperature shift add up to the injected energy, to
1e-4 at every redshift, for this value and no other [M]. class_public's PIXIE table was made with 2.021e6, whatever the
cosmology [M], while its code computes 1.98e6 for the approximate schemes [C]. Our mu is 0.9964 of
class_public's in LambdaCDM. The parts [M]: 0.21% from 2.021e6 against 2.0e6; 0.05% because class_public takes the table,
made at 2.726 K, as one for 2.7255 K; 0.05% from the dependence of z_th on the cosmology; 0.04% from the heat.
The scaling with omega_b, Y_He and T_cmb is
the one of class_public; that the table's cosmology is the one where the scaling is 1 is an assumption [?].

**Results** [M], for h = 0.6736, omega_b = 0.02237, omega_cdm = 0.12, A_s = 2.1e-9, n_s = 0.9649, PIXIE:

| | CLASS++ mu, y | class_public mu, y |
|---|---|---|
| LambdaCDM, without the factor (1+R)^(-1/2) below | 1.8997e-8, 3.432e-9 | 1.9066e-8, 3.435e-9 |
| the same with alpha_s = 0.01 | 2.8958e-8, 3.758e-9 | 2.9090e-8, 3.761e-9 |
| LambdaCDM, with the factor | 1.8920e-8, 3.172e-9 | |
| annihilation = 1e-6 m^3/s/kg, alone, Galli et al. 2013 deposition | 3.016e-9, 3.920e-10 | 3.027e-9, 3.923e-10 |

A run with output = Sd takes 17 ms. Four times more redshifts move mu by 6e-5 and y by 1.4e-4, four times more
wavenumbers move neither by more than 1e-5.

**Known limit.** y depends on the smallest wavenumber of the acoustic integral: 0.06 instead of class_public's 0.12 / Mpc
raises y by 11% and leaves the average mu alone [M]. The formula does not hold for modes that enter the horizon near recombination. It
is hidden under y ~ 1e-6 from reionization and clusters, and stage 3 would remove it.

**Varying constants.** A different m_e or alpha changes the heat through the Thomson rate, but z_th and the Green's function
are those of today's constants. From the rates of Compton and double Compton scattering, 5% in m_e should move mu by about
1% [?].

**Not in stage 1:** the y of reionization and of clusters (not a linear calculation), energy from evaporating or accreting
primordial black holes (it changes recombination too, so it belongs in the thermodynamics), isocurvature modes (refused),
and a heat term of other species: I know of none here that puts energy into the plasma, but did not go through them all
[?].

## Stage 2: FOSSIL

`sd_detector_name = FOSSIL` gives 130 channels of 15 GHz between 50 GHz and 2 THz, as in the mission paper, which does not
list them: taking their centres, 57.5 to 1992.5 GHz, is our choice. The edges, 50 to 2000 GHz, would give a mu 1.7% lower
[M]. Any other channels can be typed. mu is 1.990e-8 with FOSSIL's channels and 1.892e-8 with PIXIE's [M]: the residual
distortion projects differently, so a mu is only comparable with one over the same channels. PIXIE's are class_public's 66
frequencies from 30 to 1005 GHz. Noise and foregrounds belong in a likelihood, and the mission paper gives no noise per
channel as numbers.

## Stage 3: the acoustic heat from the hierarchy (outline)

The heat is a quadratic form in the photon multipoles, (Theta_1 - v_b/3)^2, Theta_2^2 and the polarisation terms, weighted
with kappa' and the primordial spectrum (Chluba, Khatri & Sunyaev, arXiv:1202.0057) [P]. Two regimes:

- z < 1e5 or so, where modes of k < ~100 / Mpc dissipate: from the hierarchy, as a source function integrated over k.
- earlier: the analytic formula, which is tight coupling and gets better with redshift.

**Settled 2027-01-01: not built.** With the factor for the baryons (stage 1) the formula is good to 2% for z > 1e4, so the average mu and mu x T from non-Gaussianity do
not need this. The mu x T and mu x E of LambdaCDM do: they come from the average y (see the other design).
The heat after z = 1020, which is left out, would add 2.1e-10 to the average y of 3.2e-9 [M]. What else would gain is y x T and y x E on large scales, with f_NL as well
(stage 4, step E), and isocurvature modes or new physics in the photon-baryon fluid at z < 1e5.

## Stage 4: anisotropies (outline)

The frequency hierarchy of Chluba, Ravenni & Kite (arXiv:2210.09327, 2210.15308, 2212.02817, improved in 2602.14963)
expands the photon spectrum in the temperature shift, y, mu and a few boosted y shapes, and gives each amplitude its own
Boltzmann hierarchy [P]. In CLASS++ terms:

1. **The mean distortion as an ODE** of about ten amplitudes over redshift. Its check is stage 1: the same heat must give
   the same spectrum.
2. **Hierarchies for the amplitudes**, one per shape, beside the photons'. Thomson scattering and streaming are the
   photons' own; the amplitudes mix only through Compton scattering, a matrix in frequency [P]. Their sources are the mean distortion times the potentials and the baryon velocity, and
   the perturbed heat. The back-reaction on the baryons and the metric should be negligible [?].
3. **Transfer functions and C_l** of mu x T, mu x E, y x T and the rest: new source types, the existing line-of-sight code.
4. **Primordial non-Gaussianity**: mu x T from f_NL, whose source is the modulation of the small-scale heat.

What stage 1 already prepares: the heat is a table by source that the ODE can read, and the module is built after the
primordial spectrum. What it does not: the perturbations module runs before this one, so the mean distortion has to move
ahead of it or into the thermodynamics. That is the first decision of the stage-4 spec.

## Verification

`unittests/source/distortions_test.cpp`: class_public's mu and y in three cases to 0.2 to 0.5% (but for the baryons' factor), the acoustic heat against
that of the photon perturbations at z = 5000 for two baryon densities, our own mu to 5e-4,
fluid dark radiation, energy in the spectrum against the heat to 1e-3 (5e-5 found [M]; this checks units and
interpolation, not z_th), independence of the other outputs, and the refused inputs. `python/test_class.py` checks the
classy interface. `scripts/make_distortions_greens_function.py` refuses to write a table that breaks the accuracy or the
energy conservation above.
