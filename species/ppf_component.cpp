#include "ppf_component.h"

#include <cmath>

#include "background_module.h"
#include "perturbations_module.h"

void PpfComponent::Close(const Background& own,
                         double Gamma,
                         double cs2,
                         double c_gamma_over_c,
                         double k,
                         double a,
                         double a_prime_over_a,
                         const precision* ppr,
                         const double* y,
                         const BackgroundModule& bgm,
                         perturb_workspace* ppw) {
  const double a2             = a * a;
  const double k2             = k * k;
  const double* pvecback      = ppw->pvecback.data();
  const double rho_plus_p_own = own.rho + own.p;

  // The closure is defined relative to the rest of the universe. ppw->rho_plus_p_tot holds every
  // species' tally, this component's background rho + p included: subtract it.
  const double rho_plus_p_tot_rest = ppw->rho_plus_p_tot - rho_plus_p_own;

  const double s2sq               = ppw->s_l[2] * ppw->s_l[2];
  const double c_gamma_k_H_square = pow(c_gamma_over_c * k / a_prime_over_a, 2) * cs2;
  const double X                  = c_gamma_k_H_square;
  const double X_prime =
      -2 * X * (a_prime_over_a + pvecback[bgm.index_bg_H_prime_] / pvecback[bgm.index_bg_H_]);

  /** Background of the rest (_t) and of the component, with their derivatives, and Y, Z. */
  const double rho_own_prime = -3 * a_prime_over_a * rho_plus_p_own;
  const double rho_t         = pvecback[bgm.index_bg_rho_tot_] - own.rho;
  const double p_t           = pvecback[bgm.index_bg_p_tot_] - own.p;
  const double rho_t_prime   = -3 * a_prime_over_a * (rho_t + p_t);
  const double p_t_prime     = pvecback[bgm.index_bg_p_tot_prime_] - own.p_prime;
  const double Y             = 4.5 * a2 / k2 / s2sq * (rho_t + p_t);
  const double Y_prime = Y * (2. * a_prime_over_a + (rho_t_prime + p_t_prime) / (rho_t + p_t));
  const double Z       = 2. / 3. * k2 * pvecback[bgm.index_bg_H_] / a;
  const double Z_prime = Z * (pvecback[bgm.index_bg_H_prime_] / pvecback[bgm.index_bg_H_] -
                              a_prime_over_a);

  /** The metric: in the synchronous gauge alpha = alpha_0 - Gamma/aH, with alpha_0 that of the rest. */
  const bool synchronous = ppw->scalar_ctx.gauge == static_cast<int>(possible_gauges::synchronous);
  const double alpha_0 =
      synchronous ? (y[ppw->pv->index_pt_eta] +
                     1.5 * a2 / k2 / s2sq *
                         (ppw->delta_rho + 3 * a_prime_over_a / k2 * ppw->rho_plus_p_theta)) /
                        a_prime_over_a
                  : 0.;
  const double metric_euler =
      synchronous ? 0. : k2 * y[ppw->pv->index_pt_phi] - 4.5 * a2 * ppw->rho_plus_p_shear;
  /* theta_t and its derivative, from the Euler equation of the rest */
  const double theta_t = ppw->rho_plus_p_theta / rho_plus_p_tot_rest;
  const double theta_t_prime =
      -a_prime_over_a * theta_t -
      (p_t_prime * theta_t - k2 * ppw->delta_p + k2 * ppw->rho_plus_p_shear) / rho_plus_p_tot_rest +
      metric_euler;

  /** S, the source of Gamma' (eq. 15 of 0808.3125): S = (rho + p)(theta_t + k^2 alpha)/Z. The
      totals leave this component out: that is the whole point of the PPF scheme. Through alpha it
      depends on Gamma, S = S_0 - B Gamma (B = 0 in the Newtonian gauge). */
  const double S_0 = rho_plus_p_own * (theta_t + k2 * alpha_0) / Z;
  const double B   = synchronous ? rho_plus_p_own * k2 / a_prime_over_a / Z : 0.;

  /** Gamma' = aH [S/(1 + X) - (1 + X) Gamma] is too stiff for an explicit method when X is large.
      There Gamma follows its quasi-static value Gamma_qs = S/(1 + X)^2 within 1/((1 + X) aH), so
      for X > X_max = c_gamma_k_H_square_max the closure takes Gamma = Gamma_qs, and the evolved
      variable y follows it (y' = Gamma_qs'), so that it leaves that regime in equilibrium. Between
      X_max/2 and X_max the closure's Gamma moves from y to Gamma_qs, w y + (1 - w) Gamma_qs, with w
      a C2 step from 1 to 0: everything stays continuous.
      This replaces Gamma = Gamma' = 0 above X_max, whose jump in Gamma' ndf15 could not step over,
      and which was not small at a sharp sign switch of Lambda: aH jumps there, modes left the cut
      in the middle of the switch with y = 0, and their Gamma' was aH S/(1 + X) where it should
      nearly vanish, 1e-3 of the PPF momentum (P(k) moved by 1e-3 at k ~ 0.02/Mpc with X_max).
      Gamma and Gamma' of the closure are a function of the state and its true derivative, and PPF
      defines delta rho and theta from the Einstein equations for any Gamma(tau): those, the
      Einstein equations and the spectra stay consistent everywhere. delta p below differentiates
      the theta formula after Gamma's own equation was put in, which holds for X < X_max/2 only;
      between X_max/2 and X_max the component's Euler equation is off by O(1/X) of its small
      momentum. delta p reaches only h'' under tight coupling and the output. */
  const double X_max = ppr->c_gamma_k_H_square_max;
  double w           = 1.;
  double dw_dX       = 0.;
  if (X >= X_max) {
    w = 0.;
  }
  else if (X > 0.5 * X_max) {
    const double u = (X_max - X) / (0.5 * X_max);  // 0 at X_max, 1 at X_max/2
    w              = u * u * u * (10. - 15. * u + 6. * u * u);
    dw_dX          = -30. * u * u * (1. - u) * (1. - u) / (0.5 * X_max);
  }
  const double one_plus_X_sq = (1. + X) * (1. + X);
  /* Gamma_qs (1 + X)^2 = S = S_0 - B (w y + (1 - w) Gamma_qs) */
  const double Gamma_qs = (S_0 - B * w * Gamma) / (one_plus_X_sq + B * (1. - w));
  const double Gamma_c  = w * Gamma + (1. - w) * Gamma_qs;
  const double S        = S_0 - B * Gamma_c;

  const double alpha       = alpha_0 - (synchronous ? Gamma_c / a_prime_over_a : 0.);
  const double alpha_prime = synchronous ? -2. * a_prime_over_a * alpha + y[ppw->pv->index_pt_eta] -
                                               4.5 * (a2 / k2) * ppw->rho_plus_p_shear
                                         : 0.;
  const double S_prime     = -Z_prime / Z * S +
                             1. / Z * (rho_own_prime + own.p_prime) * (theta_t + k2 * alpha) +
                             1. / Z * rho_plus_p_own * (theta_t_prime + k2 * alpha_prime);
  const double Gamma_qs_prime = S_prime / one_plus_X_sq -
                                2. * S * X_prime / (one_plus_X_sq * (1. + X));

  // y', the evolved variable's derivative, and the closure's Gamma' (the derivative of Gamma_c)
  ppw->Gamma_prime_ppf       = w * a_prime_over_a * (S / (1. + X) - (1. + X) * Gamma) +
                               (1. - w) * Gamma_qs_prime;
  const double Gamma_c_prime = w * ppw->Gamma_prime_ppf + (1. - w) * Gamma_qs_prime +
                               dw_dX * X_prime * (Gamma - Gamma_qs);
  const double Gamma_prime_plus_a_prime_over_a_Gamma = Gamma_c_prime + a_prime_over_a * Gamma_c;
  // delta and theta, in either gauge
  ppw->rho_plus_p_theta_ppf = rho_plus_p_own * ppw->rho_plus_p_theta / rho_plus_p_tot_rest -
                              k2 * 2. / 3. * a_prime_over_a / a2 /
                                  (1 + 4.5 * a2 / k2 / s2sq * rho_plus_p_tot_rest) *
                                  (S - Gamma_prime_plus_a_prime_over_a_Gamma / a_prime_over_a);
  ppw->delta_rho_ppf        = -2. / 3. * k2 * s2sq / a2 * Gamma_c -
                              3 * a_prime_over_a / k2 * ppw->rho_plus_p_theta_ppf;

  /** The pressure perturbation, from the Euler equation of the component. */
  /** Analytic derivative of the equation for rho_plus_p_theta_ppf above. */
  const double rho_plus_p_theta_prime =
      Z_prime * (S - 1. / (1. + Y) * (S / (1. + 1. / X) + Gamma_c * X)) +
      Z * (S_prime + Y_prime / (1. + Y * Y + 2 * Y) * (S / (1. + 1. / X) + Gamma_c * X) -
           1. / (1. + Y) *
               (S_prime / (1. + 1. / X) + S * X_prime / (1. + X * X + 2 * X) + Gamma_c_prime * X +
                Gamma_c * X_prime)) -
      k2 * alpha_prime * rho_plus_p_own - k2 * alpha * (rho_own_prime + own.p_prime);

  ppw->delta_p_ppf = (rho_plus_p_theta_prime + 4 * a_prime_over_a * ppw->rho_plus_p_theta_ppf -
                      rho_plus_p_own * metric_euler) /
                     k2;
}
