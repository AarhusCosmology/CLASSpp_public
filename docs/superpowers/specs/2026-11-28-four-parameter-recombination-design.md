# Four-parameter modified recombination history (2026-11-28)

**Status 2026-11-28:** built as designed on branch `thermo/four-parameter-recombination`. The second of the
H0 World Cup (arXiv:2607.13283) models that CLASS++ lacked; the first is the sign-switching cosmological constant
(#517). Evidence tags: [M] measured here, [C] the code says so, [P] the literature says so. Harness:
`benchmarks/four_parameter_recombination/`.

## The model

Mirpoorian et al. (arXiv:2411.16678, sec. II C) approximate the ionization histories of recombination with
primordial magnetic fields by a shift of the standard history plus a Gaussian bump. The World Cup prints it as
(eq. mod_rec)

    x_e(z) = x_e^(0)(z - Delta z) [1 + A_gauss exp(-(z - z_gauss)^2 / (2 sigma_gauss^2))]

where x_e^(0) is the standard history. The World Cup samples Delta z in [-100, 100], A_gauss in [0.01, 0.5], z_gauss
in [500, 1500] and sigma_gauss in [10, 500] [P]. No code is public. `schoeneberg/class_public_versions` has only the
m_e-BBN and WZDR branches, and class_public v3.4 has no hook for x_e [M].

**The printed sign of Delta z is not the one of Mirpoorian's fits.** Both papers print x_e^(0)(z - Delta z), where
Delta z > 0 moves recombination to higher z. Mirpoorian's fits have Delta z < 0, "favoring earlier recombination", and
their x_e figure (`recom_fits3`, Planck + DESI + PP M_b: Delta z = -39.1, A = 0.30, z_b = 928, sigma = 163) is
reproduced by x_e^(0)(z + Delta z) [1 + A ...], to 0.03 or better in Delta x_e/x_e at z = 700 to 1600 [M]. The
printed form gives +0.45 to +1.2 where the figure has -0.12 to -0.25 [M]. Their code used z + Delta z.

The World Cup's posterior, Delta z = 2.9 +- 3.4, cannot tell which form their CLASS v3.3 used, and the symmetric prior
makes the Bayesian evidence the same for both. **CLASS++ implements the printed form**: Delta z > 0 moves
recombination earlier by Delta z. Mirpoorian's quoted Delta z values change sign in this convention.

## Why it is a goal

The H0 World Cup models are wanted in CLASS++ so that all of them can later be ranked by Bayesian evidence with
CLiENT. The keys follow the World Cup's sampled parameters.

## Approaches

1. **Rewrite the recombination table once it is solved (chosen).** Baryon clumping already does this: it averages
   the zones' tables and rebuilds each row with `thermodynamics_recfast_store_row`. The rewrite runs before
   reionization is merged in. It is one pass over the table and touches nothing else.
2. **Inside the recombination ODE.** This does not work for the shift. With Delta z > 0, x_e^(0)(z - Delta z) is the
   solution at a redshift the integration has not reached yet.
3. **On the merged thermodynamics table.** The bump would multiply the reionized x_e, and the tail that reionization
   starts from would have to be taken apart again.

## Design

- Keys `modrec_Delta_z`, `modrec_A_gauss`, `modrec_z_gauss` and `modrec_sigma_gauss`. Delta z = 0 and A = 0 by
  default, which skips the rewrite. A given `modrec_A_gauss` requires the other two; sigma must be positive, and
  A > -1 keeps x_e positive.
- The rewrite runs at the end of `thermodynamics_recombination`, after clumping's average, so it works with RECFAST,
  HyRec, varying constants and clumping alike. Reionization starts from the rewritten tail, and the bump does not
  touch the reionized x_e.
- The argument z - Delta z is clamped to the table's range [0, z_initial). The table is flat at both ends (the
  residual ionization below, full ionization above), so the clamp is invisible.
- **T_b is the standard history's.** T_b and dT_b/dz are kept; w_b, c_b^2 and kappa' are rebuilt from the new x_e.
  Thomas chose the least invasive option. Had T_b followed the modified x_e through Compton heating, it would move by
  ~1e-4 at z = 1000, 2-4% at z = 200 and up to 12% at z = 50 at the edges of the prior [M] (stand-alone integration of
  the Compton equation on a standard table). Only c_b^2 and reionization heating read T_b; none of the World Cup's
  data sees it.
- **x_e is not capped.** At the World Cup's z_gauss ~ 1464, x_e^(0) = 0.92, so A = 0.5 gives x_e = 1.37, more than
  the 1 + 2 f_He = 1.16 electrons per hydrogen nucleus there are [M]. That is the World Cup's model.
- `perturbed recombination = yes` is refused: its delta x_e equations linearise the standard rates around the
  background x_e, which is no longer a solution of them.

## Verification

All [M], from `benchmarks/four_parameter_recombination/checks.py` (`checks.out`) unless named otherwise.

- C++ unit test `test-modified-recombination`: without reionization, the table's x_e equals the formula applied to
  a standard run's x_e to 1e-12, at z = 0 to 19950 and Delta z = +-100, so across both clamps. kappa' scales with
  x_e and T_b is unchanged. It refuses a bump without z_gauss and sigma_gauss, sigma = 0, A = -1 and perturbed
  recombination. Flipping the sign of the shift in the library makes it fail. classy regression
  `test_four_parameter_recombination_shift_and_bump`: the shift moves z_rec, the bump multiplies x_e by 1 + A at its
  centre, and the reionized x_e at z = 2 is untouched by a bump that is 18% there.
- Mirpoorian's best fit with Delta z = +39.1 gives Delta x_e/x_e = -0.105, -0.160, -0.247, -0.231, -0.188, -0.107
  and -0.007 at z = 700, 800, 920, 1000, 1200, 1400 and 1600. Their figure shows -0.12, -0.17, -0.25, -0.23, -0.20,
  -0.08 and -0.01, read by eye at a slightly different cosmology. T_b is unchanged above z = 50.
- With A = 0, z_rec moves by 0.96 Delta z (+48.1 for Delta z = 50, -48.0 for -50), z_* likewise, and the drag
  redshift by 0.89 Delta z. At fixed 100 theta_s = 1.04110 and fixed omega_b and omega_cdm, Delta z = +40 raises H0
  from 68.06 to 76.56 km/s/Mpc, and Delta z = -40 lowers it to 59.96.
- With RECFAST, HyRec and RECFAST with clumping (b = 0.5), x_e matches the formula applied to the run without the
  model to 7e-13 at z = 600 to 1500.
- Runs without the keys, against master 189e9187 built in the same directory: lensed TT, EE, TE, phi-phi and P(k)
  are unchanged (difference 0 under the rtol 1e-4 criterion).
- Cost: background plus thermodynamics takes 11.7 ms with the model and 12.7 ms without (medians of 30, AC power)
  (`timing.py`), so the extra pass over the table is lost in the noise.
