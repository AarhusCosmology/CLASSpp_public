# The scalar field where it oscillates, tracks, or closes the budget (2026-12-27)

**Status 2026-12-27:** built, items 1, 2, 4 and 5 of issue #586. Evidence tags: [M] measured here, [C] the code says so,
[P] the literature says so, [?] not checked. Unless said otherwise the field is V = m^2 f^2 (1 - cos phi/f)^n with
Theta_i = 2.7 and f_peak = 0.1, at fixed 100 theta_s = 1.0411.

## 1. An oscillating field

With n = 2 and the peak at log10 z = 3.5, TT was 1800 (l = 10) to 7 (l = 220) times LambdaCDM's, without a message [M].
Three things were behind it:

| | TT/LambdaCDM at l = 10, 30, 220 |
|---|---|
| as it was: 4.5 rows of the background table per period today | 1806, 7006, 7.1 |
| table step 1e-3 (3e-4 and 1e-4 are the same) | 76, 100, 1.13 |
| and ten times finer source sampling (twenty times is the same) | 21, 29, 1.04 |
| what remains | the field's own parametric resonance |

**Table and sources.** The field now asks for twenty rows and twenty source samples per period, through the two hooks the
quartic scalar-tensor field already uses. The frequency comes from the energy, not from V'' at the present phi, which is 0
at the minimum for n > 1: omega = (pi/2) sqrt(2E)/(A I_n), with A the turning point and
I_n = sqrt(pi) Gamma(1 + 1/2n)/Gamma(1/2 + 1/2n). It is exact at small amplitude, m for n = 1 and 0.8472 sqrt(lambda) A for
n = 2 [M]. An n = 3 field keeps its table (4605 rows) [M].

**A field that is too fast is refused.** The table needs 100 omega/H rows. The limit is omega = 2000 H, 200,000 rows. At
log10 z = 3.5 that refuses n = 1, 1.5 and 1.6 and accepts 1.7 [M]. The refusal sits in the background equations, so the
integration never gets to the expensive part.

**The resonance is refused.** An oscillating field makes its own perturbation grow in a narrow band of k. For n = 2 this is
Lame's equation (Greene et al., hep-ph/9705347) [P], and the field reproduces it: with 200 modes per decade the largest
delta_phi sits at k/(a omega) = 1.53, inside the band 1.45 to 1.55 [M]. The contrast reaches 2e5, 4e9 and 4e28 today for
log10 z = 3.2, 3.5 and 4 [M]. The real field fragments long before. The rule is the one of the scalar-tensor field (0.1 of
everything else in the 00 equation, after z = 3, for k > 10 aH), with one more condition: a density contrast ten times that
of the rest. A heavy n = 1 field is dark matter and has a large share by right.

- One mode is placed on the band, where omega/H is largest. `ResonantWavenumber` moved from `ModifiedGravity` to
  `BaseSpecies` for that, since any oscillating field may need it. It applies above omega/H = 25, where the growth can
  reach one e-fold per e-fold; n = 2.5 and 3 stay below that.
- The centre of the band is a fit to Floquet exponents, k/(a omega) = 1.5 - 0.17 (n - 2) + 0.064 (n - 2)^2, 0.3% off for n
  = 1.2 to 2.2 [M]. For n != 2 the band moves in k and sweeps over the modes.
- For n = 2 the edge is a single step between log10 z = 3.28 and 3.32, the same for `mPk`, `tCl`, all outputs, and in the
  Newtonian gauge [M].
- Accepted points: n = 1.7 to 2.1 and 3 against a grid four to eight times denser in k agree to 3e-4 in TT at l > 100, EE
  to 8e-4 and P(k) to 2e-4; TT at l < 100 to 2e-3 at n = 1.7, 1e-3 at 1.8 and 6e-4 above [M].
- An independent check: an n = 1 field with m = 100, 700 and 1800 H0 and 1% of the density today, against the ultra-light
  axion species of the same mass. For k >= 0.1/Mpc, P(k) differs by (1 - f)^2, with f its share of the matter, because P(k)
  counts the ultra-light axion as matter and the scalar field not, and beyond that by 2e-3 or less [M].

**Rejected:** following every field by an effective fluid (the ultra-light axion does that for n = 1; for other n it is a
different model, `pheno_axion`); a smaller default table step (it does not help the resonance, and costs every run).

## 2. A field that closes the budget

`Omega_scf < 0` left H(z = 0)/H0 at 0.962 (exponential) and 1.014 to 1.018 (axion at fixed theta_s) [M].

- The exponential's tuned parameter was never shot when the field closed the budget, against explanatory.ini 8f. It is now.
- The axion's was, but against the closure value of the first guess of h. The residual now takes each build's own value.
- The first step for a tuned initial phi had the wrong sign (the density falls with phi) and the search could walk away from
  the root. It is the frozen field's slope now, Omega V'/V.

A pure exponential on the attractor scales with the radiation and the matter. Asked to close the budget it ran with a density
43% off in H; now the search either finds a solution with N_eff ~ 80 (if `YHe` is given) or fails, in BBN or in the search [M].
Tracking fields whose potential has a minimum can close it (lambda = 8, alpha = 2, A = 0.01, B tuned: w = -0.999 today [M]).

Where V or V' is 0 at the given initial phi, the frozen field has no such slope, and the search starts as before.

## 3. A density out of reach

A heavier axion starts to roll earlier and has less density today, so f and Theta_i set a largest density. Beyond it the
search doubled the mass, and every trial took longer. The limit on omega/H ends each trial early: seven points on both
sides of the largest density, taken from an integration outside CLASS, are now solved or refused within 1 s [M]. The
error of a one-parameter search names the target.

## 4. The attractor

`Neff()` missed two thirds of a tracking field. The function was right; the field did not start on its track. On the
attractor Omega_phi = 4/lambda^2 with a third of it in V, so V = 12 rho_r/(3 lambda^2 - 12) with rho_r in CLASS units (H^2 =
rho). The code had 4 in place of 12, and the field had to catch up; it had by z = 1e9 [M]. For lambda = 17.3
Neff() goes from 3.120 to 3.269, 0.223 above LambdaCDM's 3.046 [M].
