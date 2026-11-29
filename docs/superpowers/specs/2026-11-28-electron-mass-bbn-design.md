# BBN and neutrino decoupling with a varying electron mass (2026-11-28)

**Status 2026-11-28:** built as designed on branch `bbn/varying-electron-mass` (stacked on #518), with one
addition: the N_eff shift is remembered across the steps of a shooting (see the background section). The third of
the H0 World Cup (arXiv:2607.13283) models that CLASS++ lacked. Evidence tags: [M] measured here, [C] the code says
so, [P] the literature says so, [?] no evidence. Harness: `benchmarks/electron_mass_bbn/`; the numbers are in
section "Measured" and asserted in `unittests/tools/bbn_{plasma,weak,solver}_test.cpp`.

## The model

The World Cup's varying-electron-mass model (sec. `ssec:me`) is the H0 Olympics one: m_e takes the value
m_e^early/m_e^late before an instantaneous transition and the laboratory value after it. CLASS++ has it since #441
(`varying_fundamental_constants = instantaneous`, `varying_me`), for recombination. What it lacks is BBN. The World
Cup takes Y_He from a PRIMAT table over (omega_b, m_e) and the N_eff shift from the neutrino-decoupling code of
Escudero, Jackson, Laine and Sandner (arXiv:2511.04747, `nudec_BSM_v2`). Schöneberg's `class_public_versions`, branch
`class-bbn-me`, carries both tables [C].

Today CLASS++ ignores m_e in BBN: Y_He is the standard one at any m_e. The effect is not small. Schöneberg's points
give Delta Y_He = -0.0163 at m_e = 0.8 and +0.0210 at m_e = 1.2 (omega_b = 0.0224, mass fraction) [M], 1.5-2 sigma of
the CMB's own Y_p constraint. The N_eff shift is 3.0444 + 0.0659 (m_e - 1) + 0.0278 (m_e - 1)^2, a function of m_e
alone to 1e-7 [M] (fit to his `meBBN_2025_primat_linx_Neff.dat`), so -0.012 to +0.014 over the prior.

## Why it is a goal

The H0 World Cup models are wanted in CLASS++ so that all of them can later be ranked by Bayesian evidence with
CLiENT. An emulator needs a smooth response to m_e, and the response must be the physics, not a table that only one
data set needs.

## Approaches

1. **A correction table on top of the sBBN table.** Resample Schöneberg's scattered PRIMAT points once onto a regular
   (omega_b, m_e) grid, and add Y(omega_b, m_e) - Y(omega_b, 1) to whatever sBBN table is in use. A cubic in
   (omega_b, m_e) fits his points to 1e-5 rms [M], so this is accurate and smooth. It covers Y_He only and the box of
   the table only.
2. **A faithful port.** Absolute Y_He from his scattered points by his inverse-distance weighting (radius 0.1 in raw
   (omega_b, m_e) units, power 8). This reproduces the World Cup's chains, but the interpolation is off by up to
   4e-4, and its slope is a staircase: dY/dm_e swings between -0.46 and +0.86 where the true slope is 0.097 [M]. It
   also refuses Delta N_eff != 0 at BBN.
3. **m_e in the solved BBN network, with neutrino decoupling (chosen by Thomas, one PR).** The network
   (`YHe = network`, spec `2026-09-06-bbn-nuclear-network-design.md`) already integrates the plasma and the weak
   rates; m_e enters both. It gives Y_p and D/H for any omega_b, Delta N_eff and tau_n. On its own it cannot give the
   N_eff shift, because it decouples the neutrinos instantaneously (deviation 2 of that spec) and has no QED
   equation of state (deviation 1). Hence the second half of this design: a momentum-averaged neutrino decoupling
   in the network, which supplies both, and a seam that carries the shift into the background.

Thomas, 2026-11-28: "3.04 and the correct response to new physics is enough". The design does not aim at 3.0440.

## Design

### m_e in the network

`BbnInput::electron_mass` is m_e at BBN over the laboratory value, default 1.

- **Weak rates** (`tools/bbn_weak`). The integrals are in units of m_e: energies eps = E/m_e, q = Q/m_e,
  z = m_e/T. At a mass ratio r the rate is K r^5 I(Q/(r m_e), r m_e/T, r m_e/T_nu): the phase space scales as m_e^5,
  and K = 1/(tau_n I_decay(Q/m_e)) stays normalised at the LABORATORY mass, because tau_n is measured today. The
  Coulomb factor depends on eps only and keeps its form. Q = m_n - m_p does not change.
- **Plasma** (`tools/bbn_plasma`). z = m_e/T in the e+- integrals uses the BBN mass.
- **Not changed:** the atomic masses (they enter rho_b, the omega_b-to-eta conversion and the Y_p mass fraction,
  each by Z delta m_e / m_atom ~ 5e-5 relative [C]), the nuclear rates, alpha.

### Neutrino decoupling in the network

A port of the momentum-averaged approach of `nudec_BSM_v2` (Escudero, Jackson, Laine, Sandner, arXiv:2511.04747; GPL-3
like CLASS++; credited in the code and the commit). Of its four modes, mode 3: one neutrino temperature for all
flavours (oscillations equilibrate them) and no chemical potential.

- **One new state variable**, r_nu = a T_nu / T_initial. It starts at 1, because the neutrinos are in equilibrium at
  T9 = 100 (Gamma/H ~ 200). Its equation is dr_nu/dt = (a/T_initial) (delta rho_nu/delta t) / (d rho_nu/d T_nu): the
  -H T_nu of free streaming cancels, so r_nu moves only through heating. T_nu was T_initial/a before.
- **The energy transfer** is eqs. (2.22)-(2.28) of 2511.04747 with mu = 0 and T_nue = T_numu:
  delta rho_nu/delta t = (32 G_F^2/pi^5) sum over e, mu, tau of [(X_a f_a1 + Y_a f_a2)(T^9 - T_nu^9)
  + (7/4)(X_a f_s1 + Y_a f_s2) T^4 T_nu^4 (T - T_nu)], with X_a = 4(g_L^2 + g_R^2) and Y_a = 4 g_L g_R. The
  coefficients f(m_e/T) carry the full electron-mass dependence; they are the paper's tabulation, shipped unchanged
  as `bbn/neutrino_decoupling_rates.dat` (precision key `neutrino_decoupling_rates_file`). Taking them as functions
  of the BBN m_e over T is what makes the N_eff shift respond to m_e.
- **The photon temperature** loses that energy: -delta rho_nu/delta t joins the numerator of dT/dt.
- **QED equation of state** to O(e^3), eqs. (D.9)-(D.22) of 2511.04747: P = T^4 [P_0 + e^2 P_2 + e^3 P_3] with
  P_2 = -(1/2)(1/3 + K) K and P_3 = J^{3/2}/(3 sqrt 2 pi), and its first two temperature derivatives. The special
  functions K, k, J, j, j' of m_e/T are integrals over Fermi-Dirac occupations, done on the same Gauss-Legendre grid
  as the free e+- integrals. This replaces deviation 1 of the network spec, which dropped the QED correction because
  no formulation could be verified: here thermodynamic consistency (rho = T dP/dT - P and the derivative) is the
  check, plus the e^2 limit -5/288 e^2 T^4.
- **Library switches** `BbnInput::neutrino_heating` and `BbnInput::qed_plasma`, both on. With both off the network is
  the old one. They exist for the tests, which decompose N_eff against the literature.
- **Extra radiation** (`delta_neff`) keeps its meaning beyond the three Standard-Model neutrinos, and keeps the
  instantaneous-decoupling temperature T_initial/a.
- **N_eff** is reported: `BbnResult::neff_standard` from rho_nu/rho_gamma at the end, (8/7)(11/4)^{4/3} rho_nu/rho_gamma.
- **A decoupling-only entry**, `SolveNeutrinoDecoupling(input)`, runs the same right-hand side with the network
  frozen and no baryons, and needs no reaction-rate file. It is what the background shift uses.

### The N_eff shift in the background

Delta N_eff(m_e) = N_dec(m_e) - N_dec(1): the change relative to the laboratory electron mass, so that whatever N_eff
the user set (3.046 by default) stays the Standard-Model reference, and our ~3.04 never enters a LambdaCDM run.

- It is computed in the input module, in `ReadContext`, before the species are built. The varying-constant keys are
  read there now rather than in `ReadDerived`.
- It is carried by the massless neutrinos: `UltraRelativisticSpecies::CreateAll` adds it to whatever N_ur, Omega_ur
  or omega_ur gave. A run with no massless species and a negative shift is refused rather than given a negative
  density. Putting the shift into massless rather than heated massive neutrinos changes Omega_ncdm h^2 by
  Delta N/N ~ 0.4% of 0.0006 [C], invisible.
- Schöneberg shoots N_ur against a `Delta_Neff` target instead. Rejected: it reruns the background per step for a
  shift that depends on m_e alone.
- Every step of a `100*theta_s` shooting rebuilds the input, so the shift is remembered (the last m_e and BBN
  precision settings, behind a mutex): one pair of decoupling solves per run, ~5 ms [M].

### Thermodynamics

- **m_e at BBN** is m_e at z_bbn (`FundamentalConstantsAt(RedshiftOfBbn())`). A transition inside the window that
  the network integrates (T9 from `bbn_T9_initial` to `bbn_T9_final`) is refused: m_e would not be constant through
  BBN.
- **`YHe = network`** passes the BBN m_e, and delta_neff = N_eff(z_bbn) - 3.046 - Delta N_eff(m_e): the shift is
  already in the network's own neutrinos, and must not be counted twice.
- **`YHe = BBN`** (the sBBN table, the default) refuses m_e != 1 at BBN: the table assumes the laboratory mass, and a
  silent standard Y_He is what this design removes. A typed Y_He is left alone; the N_eff shift still applies.
- The alpha correction (`bbn_alpha_sensitivity`) is unchanged and still multiplies whichever Y_He BBN gives.

## Credit

The neutrino decoupling and the QED equation of state are a port of `nudec_BSM_v2` by Miguel Escudero, Greg
Jackson, Mikko Laine and Stefan Sandner (arXiv:2511.04747, https://github.com/MiguelEA/nudec_BSM, GPL-3): the
momentum-averaged equations, the QED pressure to O(e^3) and its derivatives, and the rate-coefficient table, shipped
unchanged as `bbn/neutrino_decoupling_rates.dat`. CLASS++ added the coupling to the BBN network (the r_nu state and
the heating term in the photon temperature), the electron mass in the weak rates, and the background seam. The
validation tables are Nils Schöneberg's for the World Cup (`schoeneberg/class_public_versions`, branch
`class-bbn-me`); they are not shipped.

## Not modelled

The neutrino chemical potential and T_nue != T_numu (modes 4 and 1 of nudec), spectral distortions in the n <-> p
rates, alpha in the network and the decoupling, finite-nucleon-mass and thermal radiative corrections to the weak
rates (as before). D/H, He3/H and Li7/H come from the network only, as before.

## Verification

- QED equation of state: rho and d rho/dT against finite differences of P; the m_e -> 0 limit of P_2 [unit].
- N_eff decomposition at m_e = 1 against the literature (Mangano et al. 2005; Bennett et al. 2020; Escudero 2020):
  instantaneous 3.000, QED only ~3.011, heating only ~3.034, both ~3.044 [unit].
- Delta N_eff(m_e) against Schöneberg's nudec-v2 table at m_e = 0.8, 0.9, 1.1, 1.2 [unit].
- Delta Y_p(omega_b, m_e) against his PRIMAT table [unit], and Y_p against `sBBN_2017.dat` within the old 5e-4
  acceptance target [unit].
- In CLASS: the shift reaches N_eff, a LambdaCDM run is unchanged, the guards fail [Python suite].

## Measured (2026-11-28, Apple M-series, AC power)

| Quantity | Reference | Measured | |
|---|---|---|---|
| N_eff, instantaneous decoupling, free plasma | 3.000 | 3.00097 (the finite start, as the old aT deficit) | [M] |
| + QED equation of state only | +0.0092 to +0.0104 [P] | +0.00962 | [M] |
| + neutrino heating only | ~+0.035 [P] | +0.03500 | [M] |
| both, the network's N_eff | 3.0440 [P]; nudec v1 at mu = 0: 3.045 [P] | **3.04528**, the same from T9 = 60 to 200 | [M] |
| Delta N_eff(m_e) against Schöneberg's nudec-v2 table | -0.01204 (0.8), +0.01427 (1.2) | -0.01235, +0.01464: 2.6% larger at every m_e | [M] |
| Delta Y_p(m_e) against his PRIMAT table, omega_b = 0.0224 | -0.01625 (0.8), +0.02095 (1.2) | -0.01623, +0.02094: 0.2% or better | [M] |
| Delta ln(D/H)(m_e), same | -0.1187 (0.8), +0.0826 (1.2) | -0.1154, +0.0805: 3% | [M] |
| Y_p against `sBBN_2017.dat`, 20 grid points, tau_n = 880.2 | old network: mean +9.3e-5, max 2.2e-4 | mean +1.5e-4, max **1.9e-4** | [M] |
| heating + QED at omega_b = 0.0224 | | Y_p +7.1e-5, D/H +0.48% | [M] |
| QED closed forms against finite differences of P | | 1e-8 to 3e-7 for T9 = 1e4 to 0.5 | [M] |
| `SolveBbn`, best of 5 | | 25.0 ms old physics, 30.8 ms with both | [M] |
| `class`, `output =` empty, best of 9 | | table 11 ms, network 40 ms, network at m_e = 1.1 45 ms | [M] |
| LambdaCDM C_l (`YHe = BBN`) against the #518 binary | | bit-identical | [M] |

The 2.6% on Delta N_eff is 4e-4 in N_eff at the edge of the World Cup's prior. nudec's default mode carries a
neutrino chemical potential, which ours does not; that is the likeliest cause [?]. The reference code itself was not
run here (the session could not execute downloaded code); its table was.

Not covered: a run with no massless neutrinos (N_ur = 0, three massive ones) and m_e < 1 is refused, because the
shift is carried by N_ur. Heating the massive neutrinos instead would lift that, at the cost of touching the NCDM
temperature.
