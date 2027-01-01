# Defaults for dark radiation and collisionless ncdm

**Status, 2026-12-30:** shipped with 27.1.0. [M] was measured here (M3 Pro), [C] is stated by the code.

## Problem

A profile of every model in `python/scenarios.py` showed that some models take 2 to 25 times as long as LCDM without
physics that asks for it [M]:

- Dark radiation (`N_idr`): 3.9 s in the perturbations on one thread. Its streaming approximation existed, but was off
  by default, as in class_public. The hierarchy was then followed to today at every k.
- Grey-body and thermal-axion ncdm: 0.7 s. They refused rkdp45, "since this sector adds stiffness". It does not:
  they only bring another f0(q) to the equations of `NCDMSpecies`, which does use rkdp45 [C].

## What changed

1. **`idr_streaming_approximation = 1`** (`rsa_idr_MD`) is the default. The conditions stay as they were: free-streaming
   radiation, k tau > 50, after the photons' own free streaming, and `nindex_idm_dr` >= 2 beside `idm_dr`.
2. **The approximation waits for the self-interaction as well.** Its start was found from the scattering off `idm_dr` alone.
   A self-interaction (`b_idr`) that lasts longer was ignored. The start now follows the larger of the two rates.
3. **rkdp45 for grey-body and thermal-axion ncdm, and for `idr` without `idm_dr`.** Without `idm_dr` nothing
   scatters, not even the radiation off itself (`IDM_DR_IDR_Species::AddCouplingDerivs`) [C], and the equations are
   those of `ur`. This holds for every input, which is what an opt-in asks for. Beside self-interacting neutrinos the
   same species let the run take etd, for the same reason.
4. **The state at a switch of approximation belongs to that moment, for every evolver.** Found in review. What makes the new
   variables from the old ones reads the background, the metric and the tight-coupling shear from the workspace.
   ndf15 ends with a call at the end of its interval, which updates them; rkdp45, tsit5 and etd leave them at the last
   output time before it. The perturbation module now makes that call itself. This part shipped first, with 26.11.3 (#605).
5. **The streaming dark radiation counts in the total density and pressure,** as photons and ur do. Also found in review. The C_l
   and P(k) do not notice, but H_T_Nb' (`extra metric transfer functions`, N-body gauge) does.

6. **Strong self-interaction.** For `b_idr = 1e20` and `nindex_idm_dr = 2` a run hung, from two causes.
   - ndf15 never let a step below 1e-15 grow, by a rule of the original port of ode15s. The rule is gone.
   - The rate enters the perturbations capped at 1e9 aH, as that of self-interacting neutrinos (Thomas Tram's
     proposal). It damps the multipoles l >= 2 only, and leaves about k/R of the shear at a rate R, so that
     waves are damped by about (k/aH)^2 / 1e9. The drag between idr and idm_dr is not capped: it exchanges momentum, and
     has its tight-coupling scheme. The start of the streaming approximation uses the full rate.

## Accuracy

The approximation against the full hierarchy, both with `tol_perturb_integration = 1e-6`, largest relative
difference [M]:

| model | TT | EE | phiphi | P(k) |
|---|---|---|---|---|
| N_idr = 0.34: curved, tensors, w0wa, HMcode to k = 10/Mpc | 2e-6 | 3e-7 | 7e-6 | 2e-5 |
| N_idr = 0.34, massive neutrinos, Newtonian gauge | 2e-6 | 4e-7 | 1e-5 | 3e-5 |
| N_idr = 1.5 | 7e-6 | 1e-6 | 4e-5 | 1e-4 |
| N_idr = 3.044, no other neutrinos | 2e-5 | 2e-6 | 6e-5 | 2e-4 |
| the same, Newtonian gauge | 2e-5 | 3e-6 | 9e-5 | 3e-4 |
| idm_dr, nindex 4 | 2e-7 | 2e-8 | 1e-6 | 3e-6 |

Number counts move by 2e-5. The density transfer function `d_idr` loses its small oscillations inside the horizon, and is then
the same as `d_ur` and `d_g`, which have had this approximation all along.

H_T_Nb' at z = 0 with the approximation is about 1% from the full hierarchy for k > 0.02 h/Mpc in both gauges, at a tolerance of
1e-6. Before change 5 it was a factor 0.59 for N_idr = 3.044 in synchronous gauge, and 4.4 in Newtonian gauge [M]. Open: at the
default tolerance H_T_Nb' in Newtonian gauge is wrong by a factor of about 2 for ordinary neutrinos (N_ur = 3.044) as well [M].

The evolvers at the default tolerance, against ndf15 at 1e-7: largest difference in TT, EE, phiphi, P(k) [M]:

| model | rkdp45, before change 4 | rkdp45 | ndf15 |
|---|---|---|---|
| LCDM + 0.06 eV | 5e-6, 2e-5, 2e-6, 3e-5 | 3e-6, 2e-5, 3e-8, 1e-6 | 2e-4, 9e-5, 5e-6, 4e-5 |
| ncdm, 5 eV | 2e-5, 3e-5, 8e-4, 3e-3 | 2e-6, 3e-5, 2e-7, 9e-7 | 7e-5, 9e-5, 2e-5, 9e-5 |
| axion, 5 eV, g* = 11 | 1e-5, 3e-5, 3e-4, 2e-3 | 2e-6, 3e-5, 2e-7, 8e-7 | 9e-5, 1e-4, 3e-5, 2e-4 |
| the same, Newtonian gauge | 1e-3, 1e-3, 1e-3, 5e-3 | 1e-3, 1e-3, 3e-4, 4e-4 | 5e-4, 1e-3, 1e-4, 7e-4 |

So rkdp45 is as good as ndf15 or better, but for the hot axion in Newtonian gauge, where TT is 1.4e-3 off instead of 5e-4.

The cap: for `b_idr = 1e17` and 1e18, where the uncapped equations can still be solved, TT, EE, phiphi and P(k) move by at most 2e-6.
For `b_idr = 1e25` they agree with `idr_nature = fluid`, the exact limit, to 7e-6, also for N_idr = 3, in Newtonian gauge and
to k = 10/Mpc (`tol_perturb_integration = 1e-6`) [M].

## Rejected

- **rkdp45 beside `idm_dr`.** For `nindex_idm_dr = 0` and `a_idm_dr = 1e4` it takes 27 s where ndf15 takes 1.1 s [M].
- **rkdp45 for `dr_psd`, `dcdm_wdm` and `dcdm_wdm_dr`.** It is 5 to 6 times faster at the parameters of `scenarios.py` [M],
  but a decay rate can be anything. `evolver_perturbations = 2` is there for a run that stays in a known range.

`pre/precision_pre_2026_12_30.pre` restores the first change. `precision_precise.pre` keeps the approximation off.
