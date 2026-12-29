#include "scalar_field.h"

#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <utility>

#include "background_module.h"
#include "errors.h"
#include "parser.h"
#include "perturbations.h"
#include "perturbations_module.h"
#include "species_input.h"

ScalarFieldSpecies::ScalarFieldSpecies(const background& pba,
                                       double omega0_scf,
                                       std::vector<double> scf_parameters,
                                       int scf_tuning_index,
                                       bool attractor_ic_scf,
                                       double phi_ini_scf,
                                       double phi_prime_ini_scf,
                                       ScalarFieldPotential potential,
                                       double beta,
                                       std::string instance_name)
    : BaseSpecies(instance_name.empty() ? "ScalarField" : instance_name, EnergyType::Other),
      pba_(pba), Omega0_scf_(omega0_scf), scf_parameters_(std::move(scf_parameters)),
      scf_tuning_index_(scf_tuning_index), attractor_ic_scf_(attractor_ic_scf),
      phi_ini_scf_(phi_ini_scf), phi_prime_ini_scf_(phi_prime_ini_scf),
      potential_(std::move(potential)), beta_(beta),
      column_tag_(instance_name.empty() ? "scf" : std::move(instance_name)) {}

ScalarFieldSpecies::InputKeys ScalarFieldSpecies::InputKeys::Legacy() {
  return {/*instance_name=*/"",
          "Omega_scf",
          "scf_potential",
          "scf_parameters",
          "scf_tuning_index",
          "scf_shooting_parameter",
          "attractor_ic_scf",
          "m_axion",
          "f_axion",
          "n_axion",
          "Theta_initial_scf",
          "f_peak_scf",
          "z_peak_scf",
          "log10_z_peak_scf",
          "scf_shooting_ln_m",
          "scf_shooting_ln_f",
          "scf_shooting_Omega"};
}

ScalarFieldSpecies::InputKeys ScalarFieldSpecies::InputKeys::Instance(const std::string& name) {
  // The dot fields drop the legacy key's _scf / _axion suffix, as the ncdm fields do.
  const std::string p = name + ".";
  return {name,
          p + "Omega",
          p + "potential",
          p + "parameters",
          p + "tuning_index",
          p + "shooting_parameter",
          p + "attractor_ic",
          p + "m",
          p + "f",
          p + "n",
          p + "Theta_initial",
          p + "f_peak",
          p + "z_peak",
          p + "log10_z_peak",
          p + "shooting_ln_m",
          p + "shooting_ln_f",
          p + "shooting_Omega"};
}

double ScalarFieldSpecies::V_scf(double phi) const {
  return potential_.V(phi, scf_parameters_);
}
double ScalarFieldSpecies::dV_scf(double phi) const {
  return potential_.dV(phi, scf_parameters_);
}
double ScalarFieldSpecies::ddV_scf(double phi) const {
  return potential_.ddV(phi, scf_parameters_);
}

void ScalarFieldSpecies::SetBackgroundInitialConditions(const BackgroundICContext& ctx) {
  /** - Fix initial value of \f$ \phi, \phi' \f$
   * set directly in the radiation attractor => fixes the units in terms of rho_ur
   *
   * TODO:
   * - There seems to be some small oscillation when it starts.
   * - Check equations and signs. Sign of phi_prime?
   * - is rho_ur all there is early on?
   */
  double* pvecback_integration = ctx.pvecback_integration;
  const double rho_rad         = ctx.rho_rad;
  double scf_lambda            = scf_parameters()[0];
  if (attractor_ic_scf()) {
    const double attractor_denom = 3 * pow(scf_lambda, 2) - 12;
    if (attractor_denom < 0) {
      /** - --> If there is no attractor solution for scf_lambda, assign some value. Otherwise would give a nan.*/
      pvecback_integration[bi_phi_index()] = 1. / scf_lambda;  //seems to the work
      if (pba_.background_verbose > 0) {
        printf(" No attractor IC for lambda = %.3e ! \n ", scf_lambda);
      }
    }
    else {
      /* On the attractor Omega_phi = 4/lambda^2, a third of it in V: with rho_rad in CLASS units
         (H^2 = rho) and V in M_pl^2/Mpc^2 (rho = V/3), V = 12 rho_rad/(3 lambda^2 - 12). */
      pvecback_integration[bi_phi_index()] = -1. / scf_lambda *
                                             log(rho_rad * 12. / attractor_denom) * phi_ini_scf();
    }
    pvecback_integration[bi_phi_prime_index()] = 2 * ctx.a_ini *
                                                 sqrt(V_scf(pvecback_integration[bi_phi_index()])) *
                                                 phi_prime_ini_scf();
  }
  else {
    // Printed for every build, and a shoot builds the field a dozen times: only on request.
    if (pba_.background_verbose > 0) {
      printf("Not using attractor initial conditions\n");
    }
    /** - --> If no attractor initial conditions are assigned, gets the provided ones. */
    pvecback_integration[bi_phi_index()]       = phi_ini_scf();
    pvecback_integration[bi_phi_prime_index()] = phi_prime_ini_scf();
  }
  class_test(!isfinite(pvecback_integration[bi_phi_index()]) ||
                 !isfinite(pvecback_integration[bi_phi_prime_index()]),
             "initial phi = %e phi_prime = %e -> check initial conditions",
             pvecback_integration[bi_phi_index()],
             pvecback_integration[bi_phi_prime_index()]);
}

void ScalarFieldSpecies::ComputeBackground(double a, const double* pvecback_B, double* pvecback) {
  const double phi                  = pvecback_B[index_bi_phi_scf_];
  const double phi_prime            = pvecback_B[index_bi_phi_prime_scf_];
  pvecback[index_bg_phi_scf_]       = phi;
  pvecback[index_bg_phi_prime_scf_] = phi_prime;
  pvecback[index_bg_V_scf_]         = V_scf(phi);
  pvecback[index_bg_dV_scf_]        = dV_scf(phi);
  pvecback[index_bg_ddV_scf_]       = ddV_scf(phi);
  pvecback[index_bg_rho_] =
      ((1. - 2. * beta_) * phi_prime * phi_prime / (2. * a * a) + V_scf(phi)) / 3.;
  pvecback[index_bg_p_] = ((1. - 2. * beta_) * phi_prime * phi_prime / (2. * a * a) - V_scf(phi)) /
                          3.;
  pvecback[index_bg_p_prime_scf_] = 0.;
}

void ScalarFieldSpecies::BackgroundDerivs(double /*tau*/,
                                          const double* y,
                                          double* dy,
                                          const double* pvecback) {
  const double a         = pvecback[bgm_->index_bg_a_];
  const double H         = pvecback[bgm_->index_bg_H_];
  const double phi       = y[index_bi_phi_scf_];
  const double phi_prime = y[index_bi_phi_prime_scf_];
  /** phi'' + 2*a*H*phi' + a^2*dV = 0 */

  /* The table and the sources need twenty points per period (BackgroundTableStep), so a field
     that oscillates much faster than H is out of reach: at omega/H = 2000 the table has 200,000
     rows. */
  constexpr double kMaxOscillationsOverH = 2000.;
  const double oscillations              = OscillationsOverH(a, H, phi, phi_prime);
  class_test(oscillations > kMaxOscillationsOverH,
             "scalar field '%s' oscillates at omega = %.3g H at z = %.3g (more than %g H), too "
             "fast to follow with the Klein-Gordon equation. 'm_ula' (for n = 1) and "
             "'fluid_equation_of_state = pheno_axion' describe such a field as a fluid",
             name().c_str(),
             oscillations,
             1. / a - 1.,
             kMaxOscillationsOverH);

  dy[index_bi_phi_scf_]       = phi_prime;
  dy[index_bi_phi_prime_scf_] = -a * (2. * H * phi_prime + a * dV_scf(phi) / (1. - 2. * beta_));
}

double ScalarFieldSpecies::OscillationsOverH(double a,
                                             double H,
                                             double phi,
                                             double phi_prime) const {
  if (!potential_.oscillation_frequency) {
    return 0.;
  }
  const double phi_dot = phi_prime / a;
  return potential_.oscillation_frequency(0.5 * phi_dot * phi_dot + V_scf(phi), scf_parameters_) /
         H;
}

double ScalarFieldSpecies::OscillationsOverH(const double* pvecback) const {
  return OscillationsOverH(pvecback[bgm_->index_bg_a_],
                           pvecback[bgm_->index_bg_H_],
                           pvecback[index_bg_phi_scf_],
                           pvecback[index_bg_phi_prime_scf_]);
}

double ScalarFieldSpecies::SourceSamplingRate(const double* pvecback) const {
  /* Twice the frequency omega/(2 pi): twenty source samples per period (BaseSpecies). */
  return OscillationsOverH(pvecback) * pvecback[bgm_->index_bg_a_] * pvecback[bgm_->index_bg_H_] /
         _PI_;
}

double ScalarFieldSpecies::BackgroundTableStep(const double* pvecback) const {
  /* As for the quartic scalar-tensor field (ScalarTensorSpecies::BackgroundTableStep). An
     (1 - cos)^2 field peaking at log10 z = 3.5 has 4.5 rows per period today at the default step,
     and that put TT three orders of magnitude off. The period in ln a is 2 pi H/omega. */
  constexpr double kRowsPerPeriod = 20.;
  const double oscillations       = OscillationsOverH(pvecback);
  return (oscillations > 0.) ? 2. * _PI_ / (kRowsPerPeriod * oscillations) : 0.;
}

void ScalarFieldSpecies::ProcessBackgroundTable(const double* background_table,
                                                int n_rows,
                                                int row_stride,
                                                const double* /*z_table*/) {
  /* The resonance grows by at most exp(0.04 omega/H) per e-fold, most where omega/H is largest. A
     field that never makes that one factor of e needs no mode of its own: an n = 3 field, whose
     omega/H does not grow, stays far below it. The band moves in k as a^((4 - 2n)/(n + 1)); it
     stands still for n = 2. */
  constexpr double kMinOscillationsOverH = 25.;
  k_resonance_                           = 0.;
  if (!potential_.oscillation_frequency || !potential_.resonance_k_over_omega) {
    return;
  }
  double fastest = kMinOscillationsOverH;
  for (int i = 0; i < n_rows; ++i) {
    const double* row         = background_table + static_cast<size_t>(i) * row_stride;
    const double oscillations = OscillationsOverH(row);
    if (oscillations > fastest) {
      fastest      = oscillations;
      k_resonance_ = potential_.resonance_k_over_omega(scf_parameters_) * oscillations *
                     row[bgm_->index_bg_a_] * row[bgm_->index_bg_H_];
    }
  }
}

void ScalarFieldSpecies::RefuseResonance(const PerturbLayout& layout,
                                         const double* y,
                                         const perturb_workspace* ppw) const {
  /* Oscillating in a well steeper than a parabola, the field amplifies its own perturbation in a
     narrow band of k: for n = 2 by exp(0.04 omega/H) per e-fold, 1e10 to 1e28 until today for a
     field that peaks at log10 z = 3.5 to 4. Nothing in linear theory stops that, where the real
     field fragments and goes on as radiation of the same small density. As for the scalar-tensor
     field (ScalarTensorSpecies::RefuseResonance, which has the measurements behind the limit), a
     point is refused once the field outweighs a tenth of everything else in the 00 Einstein
     equation in a mode inside the horizon after z = 3.

     A heavy n = 1 field is dark matter and has a large share by right. Gravity alone cannot make
     its contrast much larger than that of the matter, so the resonance is told by a density
     contrast more than ten times that of everything else. */
  constexpr double kCheckFromA        = 0.25;
  constexpr double kMinKOverAH        = 10.;
  constexpr double kMaxResonanceShare = 0.1;
  constexpr double kMinContrastRatio  = 10.;
  const PerturbScalarContext& ctx     = ppw->scalar_ctx;
  if (k_resonance_ == 0. || ctx.a < kCheckFromA || ctx.k < kMinKOverAH * ctx.a_prime_over_a) {
    return;
  }
  const double* pvecback = ppw->pvecback.data();
  const double delta_rho = StressEnergy(layout, ppw->pv.get(), y, pvecback, ppw).delta_rho;
  const double rest      = ppw->delta_rho - delta_rho;
  const double rho       = Rho(pvecback);
  const double rho_rest  = pvecback[bgm_->index_bg_rho_tot_] - rho;
  class_test(fabs(delta_rho) > kMaxResonanceShare * fabs(rest) &&
                 fabs(delta_rho) * rho_rest > kMinContrastRatio * fabs(rest) * rho,
             "the perturbation of the oscillating scalar field '%s' at k = %g/Mpc is %.3g times "
             "that of everything else at z = %.3g (more than %g): its parametric resonance has "
             "grown it beyond linear perturbation theory, as it does in a (1 - cos)^n potential "
             "with n near 2",
             name().c_str(),
             ctx.k,
             fabs(delta_rho / rest),
             1. / ctx.a - 1.,
             kMaxResonanceShare);
}

double ScalarFieldSpecies::PPrime(double a,
                                  double H,
                                  const double* pvecback_B,
                                  const double* /*pvecback*/) const {
  const double phi       = pvecback_B[index_bi_phi_scf_];
  const double phi_prime = pvecback_B[index_bi_phi_prime_scf_];
  return phi_prime * (-(1. - 2. * beta_) * phi_prime * H / a - 2. / 3. * dV_scf(phi));
}

void ScalarFieldSpecies::FinalizeBackground(double a,
                                            double H,
                                            const double* pvecback_B,
                                            double* pvecback) {
  pvecback[index_bg_p_prime_scf_] = PPrime(a, H, pvecback_B, pvecback);
}

void ScalarFieldSpecies::AddBackgroundOutput(OutputTable& row, const double* pvecback) const {
  row.AddNote(
      "The units of phi, tau in the derivatives and the potential V are the following:\n"
      "--> phi is given in units of the reduced Planck mass m_Pl = (8 pi G)^(-1/2)\n"
      "--> tau in the derivative of V(phi) is given in units of Mpc.\n"
      "--> the potential V(phi) is given in units of m_Pl^2/Mpc^2.");
  const std::string& t = column_tag_;
  row.Set("(.)rho_" + t, Rho(pvecback));
  row.Set("(.)p_" + t, P(pvecback));
  row.Set("(.)p_prime_" + t, pvecback[index_bg_p_prime_scf_]);
  row.Set("phi_" + t, pvecback[index_bg_phi_scf_]);
  row.Set("phi'_" + t, pvecback[index_bg_phi_prime_scf_]);
  row.Set("V_" + t, pvecback[index_bg_V_scf_]);
  row.Set("V'_" + t, pvecback[index_bg_dV_scf_]);
  row.Set("V''_" + t, pvecback[index_bg_ddV_scf_]);
}

void ScalarFieldSpecies::PrintBackgroundDetails(const double* pvecback_today,
                                                double rho_crit_today) const {
  if (name() == "ScalarField") {
    printf("    Scalar field details:\n");
  }
  else {
    printf("    Scalar field '%s' details:\n", name().c_str());
  }
  printf("     -> Omega_%s = %g, wished %g\n",
         column_tag_.c_str(),
         Rho(pvecback_today) / rho_crit_today,
         GetOmega0());
  printf("     -> parameters: [%s] = \n", potential_.parameter_names.c_str());
  printf("                    [");
  for (size_t i = 0; i < scf_parameters_.size(); i++) {
    printf("%s%g", i == 0 ? "" : ", ", scf_parameters_[i]);
  }
  printf("]\n");
}

void ScalarFieldSpecies::RegisterTransferSourceIndices(int& index_tp,
                                                       const SourceRequestContext& ctx) {
  class_define_index(index_tp_delta_, ctx.wants_density, index_tp, 1);
  class_define_index(index_tp_theta_, ctx.wants_velocity, index_tp, 1);
}

void ScalarFieldSpecies::RegisterPerturbationIndices(BaseSpecies::PerturbLayout& base,
                                                     perturb_vector* /*pv*/,
                                                     const precision* /*ppr*/,
                                                     int& index_pt,
                                                     const perturb_workspace* /*ppw*/,
                                                     int /*gauge*/) {
  auto& layout = static_cast<PerturbLayout&>(base);

  layout.idx_phi = index_pt;
  ++index_pt;

  layout.idx_phi_prime = index_pt;
  ++index_pt;
}

void ScalarFieldSpecies::PerturbDerivs(const BaseSpecies::PerturbLayout& base,
                                       double /*tau*/,
                                       const double* y,
                                       double* dy,
                                       const perturb_parameters_and_workspace& ppaw) const {
  const auto& layout              = static_cast<const PerturbLayout&>(base);
  const perturb_workspace* ppw    = ppaw.ppw;
  const PerturbScalarContext& ctx = ppw->scalar_ctx;

  /* Use BackgroundModule's canonical pvecback slots for background quantities */
  const double phi_prime_bg = ppw->pvecback[index_bg_phi_prime_scf_];
  /* The Type 3 coupling multiplies the kinetic term by 1 - 2 beta, which divides the gradient and
     the potential here as it divides dV/dphi in BackgroundDerivs. */
  const double one_m_2b = 1. - 2. * beta_;
  const double a2_dV    = ctx.a2 * ppw->pvecback[index_bg_dV_scf_] / one_m_2b;
  const double omega2   = (ctx.k2 + ctx.a2 * ppw->pvecback[index_bg_ddV_scf_]) / one_m_2b;

  const double a_prime_over_a    = ctx.a_prime_over_a;
  const double metric_continuity = ctx.metric_continuity;

  if (ctx.gauge == static_cast<int>(possible_gauges::synchronous)) {
    dy[layout.idx_phi]       = y[layout.idx_phi_prime];
    dy[layout.idx_phi_prime] = -2. * a_prime_over_a * y[layout.idx_phi_prime] -
                               metric_continuity * phi_prime_bg - omega2 * y[layout.idx_phi];
  }
  else {
    /* In Newtonian gauge, evolve q = delta_phi' - phi'_bg (psi + 3 phi)
       instead of delta_phi'. The background KG equation removes the otherwise
       required psi' term exactly:

         delta_phi' = q + phi'_bg (psi + 3 phi)
         q' = -2 H q - [(k^2 + a^2 V_,phiphi) delta_phi
                        - a^2 V_,phi (3 phi - psi)]/(1 - 2 beta).

       Thus free-streaming anisotropic stress enters only through the algebraic
       psi constraint; no shear time derivative is needed. */
    const double phi = y[ppw->pv->index_pt_phi];
    const double psi = ppw->pvecmetric[ppw->index_mt_psi];
    const double q   = y[layout.idx_phi_prime];

    dy[layout.idx_phi]       = q + phi_prime_bg * (psi + 3. * phi);
    dy[layout.idx_phi_prime] = -2. * a_prime_over_a * q - omega2 * y[layout.idx_phi] +
                               a2_dV * (3. * phi - psi);
  }
  RefuseResonance(layout, y, ppw);
}

void ScalarFieldSpecies::FillSources(const BaseSpecies::PerturbLayout& base,
                                     const double* y,
                                     const double* /*dy*/,
                                     PerturbSourceContext& ctx) const {
  const double* pvecback = ctx.ppw->pvecback.data();
  const auto se          = StressEnergy(base, ctx.ppw->pv.get(), y, pvecback, ctx.ppw);
  const double R         = RhoPrimeOverRho(pvecback, ctx.a_prime_over_a);
  /* with the shift to the N-body gauge */
  ctx.SetSource(index_tp_delta_, se.delta_rho / se.rho - R * ctx.theta_over_k2);
  ctx.SetSource(index_tp_theta_, se.rho_plus_p_theta / (se.rho + se.p) + ctx.theta_shift);
}

void ScalarFieldSpecies::ApplyInitialConditions(const BaseSpecies::PerturbLayout& base,
                                                double* y,
                                                const PerturbIcContext& ctx) {
  if (ctx.index_ic != ctx.p_mod->index_ic_ad_) {
    return;
  }
  const auto& layout = static_cast<const PerturbLayout&>(base);
  if (layout.idx_phi >= 0) {
    y[layout.idx_phi] = 0.;
  }
  if (layout.idx_phi_prime >= 0) {
    y[layout.idx_phi_prime] = 0.;
  }
}

void ScalarFieldSpecies::PerturbSynchronousToNewtonian(const BaseSpecies::PerturbLayout& base,
                                                       double* y,
                                                       const PerturbIcContext& ctx) {
  const auto& l          = static_cast<const PerturbLayout&>(base);
  const double* pvecback = ctx.ppw->pvecback.data();
  const double phi_prime = pvecback[index_bg_phi_prime_scf_];
  const double dV        = pvecback[index_bg_dV_scf_] / (1. - 2. * beta_);
  if (l.idx_phi >= 0) {
    y[l.idx_phi] += ctx.alpha * phi_prime;
  }
  if (l.idx_phi_prime >= 0) {
    /* Transform the synchronous delta_phi' into the Newtonian q state. Using
       alpha' = psi - H alpha cancels psi explicitly and avoids requiring the
       initial total shear here. */
    const double phi    = y[ctx.ppw->pv->index_pt_phi];
    y[l.idx_phi_prime] += (-3. * ctx.a_prime_over_a * phi_prime - ctx.a * ctx.a * dV) * ctx.alpha -
                          3. * phi_prime * phi;
  }
}

void ScalarFieldSpecies::AddTransferOutput(OutputTable& row,
                                           const double* tk,
                                           const PerturbationsModule& /*mod*/,
                                           file_format fmt,
                                           BaseSpecies::TransferColumnSection section) const {
  if (fmt != file_format::class_format) {
    return;
  }
  if (section != TransferColumnSection::velocity && index_tp_delta_ >= 0) {
    row.Set("d_" + column_tag_, tk[index_tp_delta_]);
  }
  if (section != TransferColumnSection::density && index_tp_theta_ >= 0) {
    row.Set("t__" + column_tag_, tk[index_tp_theta_]);
  }
}

void ScalarFieldSpecies::AddPerturbationOutput(OutputTable& row,
                                               const BaseSpecies::PerturbLayout& base,
                                               double /*tau*/,
                                               const double* y,
                                               const PerturbationsModule& mod,
                                               const perturb_workspace* ppw) const {
  const auto se = StressEnergy(base, ppw->pv.get(), y, ppw->pvecback.data(), ppw);
  double delta  = se.delta_rho / se.rho;
  double theta  = se.rho_plus_p_theta / (se.rho + se.p);
  ToNewtonianGauge(delta, theta, mod, ppw);
  row.Set("delta_" + column_tag_, delta);
  row.Set("theta_" + column_tag_, theta);
}

double ScalarFieldSpecies::DeltaPhiDot(const PerturbLayout& layout,
                                       const perturb_vector* pv,
                                       const double* y,
                                       const double* pvecback,
                                       const perturb_workspace* ppw) const {
  if (ppw->scalar_ctx.gauge == static_cast<int>(possible_gauges::synchronous)) {
    return y[layout.idx_phi_prime];
  }
  return y[layout.idx_phi_prime] + 3. * pvecback[index_bg_phi_prime_scf_] * y[pv->index_pt_phi];
}

BaseSpecies::StressEnergyContribution ScalarFieldSpecies::StressEnergy(
    const BaseSpecies::PerturbLayout& base,
    const perturb_vector* pv,
    const double* y,
    const double* pvecback,
    const perturb_workspace* ppw) const {
  const auto& layout = static_cast<const PerturbLayout&>(base);
  StressEnergyContribution se;

  // rho, p: inline from Rho/P (both read pvecback slots)
  se.rho = pvecback[index_bg_rho_];
  se.p   = pvecback[index_bg_p_];

  const double phi_prime = pvecback[index_bg_phi_prime_scf_];
  const double dV        = pvecback[index_bg_dV_scf_];
  const double a2        = ppw->scalar_ctx.a2;
  const double k2        = ppw->scalar_ctx.k2;

  const double phi_dot   = DeltaPhiDot(layout, pv, y, pvecback, ppw);
  const double kinetic   = (1. - 2. * beta_) / a2 * phi_prime * phi_dot;
  const double potential = dV * y[layout.idx_phi];
  se.delta_rho           = (kinetic + potential) / 3.;
  se.delta_p             = (kinetic - potential) / 3.;
  se.rho_plus_p_theta    = (1. / 3.) * k2 / a2 * phi_prime * y[layout.idx_phi];
  if (layout.idx_theta_coupled >= 0) {
    se.rho_plus_p_theta -= 2. * beta_ / (3. * a2) * phi_prime * phi_prime *
                           y[layout.idx_theta_coupled];
  }

  // rho_plus_p_shear: always 0 for scalar field
  se.rho_plus_p_shear = 0.;

  return se;
}

void ScalarFieldSpecies::CopyPerturbationsAcrossSwitch(const BaseSpecies::PerturbLayout& old_base,
                                                       const BaseSpecies::PerturbLayout& new_base,
                                                       const double* old_y,
                                                       double* new_y,
                                                       const PerturbSwitchContext& /*ctx*/) const {
  const auto& old_l = static_cast<const PerturbLayout&>(old_base);
  const auto& new_l = static_cast<const PerturbLayout&>(new_base);
  if (old_l.idx_phi < 0 || new_l.idx_phi < 0) {
    return;
  }
  new_y[new_l.idx_phi]       = old_y[old_l.idx_phi];
  new_y[new_l.idx_phi_prime] = old_y[old_l.idx_phi_prime];
}

// ── Shooting hooks ────────────────────────────────────────────────────────────

std::vector<ShootingTarget> ScalarFieldSpecies::GetShootingTargets() const {
  if (needs_shooting_) {
    return shooting_targets_;
  }
  return {};
}

void ScalarFieldSpecies::ComputeShootingGuess(const SpeciesBuildContext& ctx,
                                              std::vector<double>& guess,
                                              std::vector<double>& dxdy) const {
  // The peak shoot seeded its three unknowns when it was built (CreateAxionFromPeak).
  if (!peak_guess_.empty()) {
    guess.insert(guess.end(), peak_guess_.begin(), peak_guess_.end());
    dxdy.insert(dxdy.end(), peak_dxdF_.begin(), peak_dxdF_.end());
    return;
  }
  // The guess is potential-specific, so it lives in the potential bundle. The
  // default bundle reproduces the historical lambda/Omega guess; the composite's
  // 1EXP bundle returns the frozen-field V0 guess (~3 H0^2 Omega).
  const auto [xguess, dxdF] =
      potential_.shooting_guess(Omega0_scf_, ctx.pba->H0, scf_parameters_, scf_tuning_index_);
  guess.push_back(xguess);
  dxdy.push_back(dxdF);
}

double ScalarFieldSpecies::ComputeShootingResidual(const ShootingResidualContext& ctx,
                                                   const ShootingTarget& target) const {
  const background& ba     = *ctx.pba;
  const double Omega_today = Rho(ctx.bg_today) / (ba.H0 * ba.H0);
  // The peak shoot (this build may have its unknowns already set, so the target is
  // recognised by its unknown's key, which every build of the field knows). Each
  // residual is in the units the data see it in: Omega for the peak's height and
  // the closure, ln a for its place.
  if (!peak_ln_m_key_.empty()) {
    if (target.unknown_param == peak_Omega_key_) {
      return Omega_today - Omega0_scf_;
    }
    const auto peak = bgm_->PeakOfEnergyFraction(*this);
    class_test(!peak.has_value(), "scalar field '%s' has no density anywhere", name().c_str());
    if (target.unknown_param == peak_ln_m_key_) {
      return std::log(peak->a) - target.target_value;
    }
    if (target.unknown_param == peak_ln_f_key_) {
      return peak->f - target.target_value;
    }
    throw std::logic_error("scalar field '" + name() + "' has no peak target for '" +
                           target.unknown_param + "'");
  }
  // This build's own Omega, not target.target_value: a field that closes the budget has to meet the
  // closure value, which changes with h when 100*theta_s is shot at the same time.
  return Omega_today - Omega0_scf_;
}

// ── Factory ───────────────────────────────────────────────────────────────────

namespace {

struct AxionShape {
  double n     = 1.;
  double theta = 0.;
};

// The keys the axion field takes however it is parametrised: the power n and the
// initial angle, with frozen initial conditions.
AxionShape ReadAxionShape(const SpeciesBuildContext& ctx,
                          const ScalarFieldSpecies::InputKeys& keys) {
  const char* pot      = keys.potential.c_str();
  const auto theta_opt = ctx.pfc->get<double>(keys.Theta_initial);
  const double n       = ctx.pfc->get_or(keys.n_axion, 1.);
  class_test_severe(!theta_opt, "%s = axion requires '%s'", pot, keys.Theta_initial.c_str());
  class_test(*theta_opt <= 0. || *theta_opt >= _PI_,
             "%s = axion requires %s in (0, pi): phi_ini = Theta*f",
             pot,
             keys.Theta_initial.c_str());
  class_test(n < 1., "%s must be >= 1 (V = m^2 f^2 (1-cos(phi/f))^n)", keys.n_axion.c_str());

  // A (1-cos)^n potential has no exponential attractor: frozen ICs are forced.
  class_test_severe(ctx.pfc->get_yes(keys.attractor_ic),
                    "%s = yes is incompatible with %s = axion "
                    "(frozen ICs phi = %s * f, phi' = 0 are set automatically)",
                    keys.attractor_ic.c_str(),
                    pot,
                    keys.Theta_initial.c_str());
  class_test_severe(ctx.pfc->get<std::vector<double>>(keys.parameters).has_value(),
                    "%s is not used with %s = axion (explanatory.ini 8g lists its keys)",
                    keys.parameters.c_str(),
                    pot);
  ctx.pfc->get<int>(keys.tuning_index);  // consume; the axion branch forces 0
  return {n, *theta_opt};
}

// Seeds for the peak shoot, from the species built before the field (every one with a
// density of known form; the closure, Lambda, is not built yet and does not matter at
// the peak). The angle theta = phi/f obeys
//   theta'' + 2aH theta' + a^2 m^2 n (1 - cos theta)^(n-1) sin theta = 0,
// which f does not enter: m and Theta_i place the peak, and f sets its height through
// rho ~ m^2 f^2. The field starts to roll once H has fallen to a few times its
// effective mass at Theta_i, m_eff^2 = V'/phi = m^2 n (1 - cos)^(n-1) sin / Theta_i; at
// the H0 World Cup's best fit (Theta_i 2.68, n 3, log10 a_c -3.52) the peak sits where
// m_eff = 2.5 H. By the peak the field has rolled some way, and its density is taken as
// V(0.8 Theta_i)/3 (AxiCLASS's seed takes the same 0.8). After the peak it oscillates
// in a (1-cos)^n ~ phi^2n well and dilutes as a^(-6n/(n+1)).
struct AxionPeakSeed {
  double m           = 0.;  // 1/Mpc
  double f           = 0.;  // reduced Planck masses
  double Omega_today = 0.;
  double q           = 2.;  // -dln H/dln a at the peak: ln a_peak ~ -ln m / q
};

AxionPeakSeed SeedAxionPeak(
    const SpeciesBuildContext& ctx, double f_peak, double ln_a_peak, double n, double theta) {
  if (ctx.all_species == nullptr) {
    throw std::logic_error("the axion peak shoot needs the species collection");
  }
  const double H0 = ctx.pba->H0;
  auto H2_others  = [&](double ln_a) {  // in units of H0^2
    const double a = std::exp(ln_a);
    double sum     = ctx.pba->Omega0_k / (a * a);
    for (const auto& sp : *ctx.all_species) {
      if (sp->energy_type() != BaseSpecies::EnergyType::Other) {
        sum += sp->BackgroundDensityOverH0Sq(a, H0);
      }
    }
    return sum;
  };
  constexpr double kMeffOverH = 2.5;
  constexpr double kRolled    = 0.8;
  const double H2_c           = H2_others(ln_a_peak);
  const double ratio          = f_peak / (1. - f_peak);  // rho_scf / rho_others at the peak
  const double m_eff_over_m   = std::sqrt(n * std::pow(1. - std::cos(theta), n - 1.) *
                                          std::sin(theta) / theta);
  AxionPeakSeed seed;
  seed.m                 = kMeffOverH * H0 * std::sqrt(H2_c) / m_eff_over_m;
  seed.f                 = std::sqrt(3. * ratio * H2_c) * H0 /
                           (seed.m * std::pow(1. - std::cos(kRolled * theta), 0.5 * n));
  seed.Omega_today       = ratio * H2_c * std::exp(6. * n / (n + 1.) * ln_a_peak);
  constexpr double kDlnA = 1e-3;
  seed.q = -0.25 * std::log(H2_others(ln_a_peak + kDlnA) / H2_others(ln_a_peak - kDlnA)) / kDlnA;
  return seed;
}

/** Omega today of a field given by Omega_scf: the closure value where the field closes the budget
 *  (Omega_scf < 0 asks for it; it comes in Pass 2 of ConstructSpecies), else a positive Omega_scf,
 *  which the field then has to shoot for, else 0, no field. */
double ReadOmegaScf(const SpeciesBuildContext& ctx) {
  const double omega_scf = ctx.pfc->get_or("Omega_scf", 0.);
  return ctx.omega0_closure_override.value_or(std::max(omega_scf, 0.));
}

}  // namespace

std::vector<Named> ScalarFieldSpecies::CreateAll(const SpeciesBuildContext& ctx) {
  std::vector<Named> result;

  // ── Dot-syntax instances (#346): "<N>.type = scalar_field", one independent field
  // per instance, registered under N. They never close the budget, so they are built
  // in Pass 1 only (ConstructSpecies runs this factory in Pass 1 even when the legacy
  // field is the closure species); Pass 2, which carries the closure override, builds
  // the legacy field alone.
  if (!ctx.omega0_closure_override.has_value()) {
    for (const auto& name : ctx.pfc->instances_with("type", std::string(kTypeName))) {
      SpeciesInput input(ctx.pfc, name);
      (void) input.get<std::string>("type");  // consume "<N>.type"
      // "ScalarField" is the legacy field's key, "scf" its column tag.
      class_test_severe(name == "ScalarField" || name == "scf",
                        "'%s' is reserved for the scalar field configured by the legacy *_scf "
                        "keys; give the dot-syntax instance another name",
                        name.c_str());
      const InputKeys keys = InputKeys::Instance(name);
      if (ctx.pfc->get<double>(keys.f_peak).has_value()) {
        for (auto& e : CreateAxionFromPeak(ctx, keys)) {
          result.push_back(std::move(e));
        }
        continue;
      }
      const double omega0_scf = input.require<double>("Omega");
      class_test(omega0_scf < 0.,
                 "%s = %g: a dot-syntax scalar field cannot close the budget; give it "
                 "Omega > 0, or close with the legacy Omega_scf < 0",
                 keys.Omega.c_str(),
                 omega0_scf);
      if (omega0_scf == 0.) {
        continue;  // as for the legacy field, Omega = 0 builds no field
      }
      for (auto& e : CreateConfigured(ctx, keys, omega0_scf)) {
        result.push_back(std::move(e));
      }
    }
  }

  // ── The legacy field (*_scf keys) ─────────────────────────────────────────
  // When the Type-3 (scf_veta) coupling is active, the Type3 composite owns the
  // legacy scalar field; the standalone factory must not also build one.
  if (auto veta = ctx.pfc->get<double>("scf_veta"); veta.has_value() && *veta != 0.) {
    return result;  // the Type3 composite owns the legacy scalar field
  }

  // The axion field by its peak refuses Omega_scf, so it never closes the budget: it is
  // built in Pass 1 like any other species.
  const InputKeys legacy = InputKeys::Legacy();
  if (ctx.pfc->get<double>(legacy.f_peak).has_value()) {
    for (auto& e : CreateAxionFromPeak(ctx, legacy)) {
      result.push_back(std::move(e));
    }
    return result;
  }

  const double omega0_scf = ReadOmegaScf(ctx);
  if (omega0_scf == 0.) {
    return result;
  }

  for (auto& e : CreateConfigured(ctx, legacy, omega0_scf)) {
    result.push_back(std::move(e));
  }
  return result;
}

std::vector<Named> ScalarFieldSpecies::CreateConfigured(const SpeciesBuildContext& ctx,
                                                        const InputKeys& keys,
                                                        double omega0_scf) {
  std::vector<Named> result;

  // ── potential dispatch ────────────────────────────────────────────────────
  if (auto pot_opt = ctx.pfc->get<std::string>(keys.potential)) {
    if (*pot_opt == "axion") {
      return CreateAxion(ctx, keys, omega0_scf);
    }
    class_stop_severe("unknown %s '%s': supported values are 'axion' (absent = historical default)",
                      keys.potential.c_str(),
                      pot_opt->c_str());
  }

  // ── parameters (variable-length list) ────────────────────────────────────
  std::vector<double> scf_parameters;
  try {
    if (auto scf_params_opt = ctx.pfc->get<std::vector<double>>(keys.parameters)) {
      scf_parameters = *scf_params_opt;
    }
  }
  catch (const std::exception& e) {
    class_stop_severe("%s parse error: %s", keys.parameters.c_str(), e.what());
  }

  // ── tuning_index + bounds check ──────────────────────────────────────────
  int scf_tuning_index = 0;
  scf_tuning_index     = ctx.pfc->get_or(keys.tuning_index, scf_tuning_index);
  class_test_severe(scf_tuning_index < 0 ||
                        scf_tuning_index >= static_cast<int>(scf_parameters.size()),
                    "Tuning index %s = %d is not an index of the %zu entries in %s, which start at "
                    "0. Check your .ini file.",
                    keys.tuning_index.c_str(),
                    scf_tuning_index,
                    scf_parameters.size(),
                    keys.parameters.c_str());

  // shooting_parameter (when present) OVERWRITES the slot at tuning_index.
  // This is the resolved value DoShooting writes back into the fc for the final build.
  if (auto scf_shooting_opt = ctx.pfc->get<double>(keys.shooting_parameter)) {
    scf_parameters[scf_tuning_index] = *scf_shooting_opt;
  }

  // Preserve the legacy SCF parser warning: lambda<3 in the exponential-quintessence
  // potential won't track unless overwritten by the shooter / tuning function.
  if (!scf_parameters.empty()) {
    const double scf_lambda = scf_parameters[0];
    if (std::fabs(scf_lambda) < 3. && ctx.pba->background_verbose > 1) {
      printf(
          "lambda = %e <3 won't be tracking (for exp quint) unless overwritten "
          "by tuning function\n",
          scf_lambda);
    }
  }

  // ── attractor_ic (y/n string) ────────────────────────────────────────────
  const bool attractor_ic_scf = ctx.pfc->get_yes(keys.attractor_ic, true);
  double phi_ini_scf          = 1.;
  double phi_prime_ini_scf    = 1.;
  if (!attractor_ic_scf) {
    class_test_severe(scf_parameters.size() < 2,
                      "Since you are not using attractor initial conditions, you must specify "
                      "phi and its derivative phi' as the last two entries in %s. "
                      "See explanatory.ini for more details.",
                      keys.parameters.c_str());
    phi_ini_scf       = scf_parameters[scf_parameters.size() - 2];
    phi_prime_ini_scf = scf_parameters[scf_parameters.size() - 1];
  }

  auto species = std::make_unique<ScalarFieldSpecies>(*ctx.pba,
                                                      omega0_scf,
                                                      std::move(scf_parameters),
                                                      scf_tuning_index,
                                                      attractor_ic_scf,
                                                      phi_ini_scf,
                                                      phi_prime_ini_scf,
                                                      DefaultScalarFieldPotential(),
                                                      /*beta=*/0.,
                                                      keys.instance_name);

  // Without a shooting_parameter the entry at tuning_index is shot for the density, whether Omega
  // is given or closes the budget.
  if (!ctx.pfc->get<double>(keys.shooting_parameter).has_value()) {
    species->shooting_targets_ = {{keys.Omega, keys.shooting_parameter, omega0_scf}};
    species->needs_shooting_   = true;

    std::vector<double> g;
    std::vector<double> d;
    species->ComputeShootingGuess(ctx, g, d);

    // Seed the guess into this discovery-build species' scf_parameters_[tuning_index]
    // so its ComputeBackground / shooter residual see a valid potential. Do NOT write it
    // into the file content: the fc is user-facing state checked for unread parameters,
    // and DoShooting writes the *resolved* shooting_parameter back into the fc (which
    // the final build then reads). A guess here would never be read.
    species->scf_parameters_[species->scf_tuning_index_] = g[0];
  }

  std::string key = species->name();
  result.push_back({std::move(key), std::move(species)});
  return result;
}

std::vector<Named> ScalarFieldSpecies::CreateAxion(const SpeciesBuildContext& ctx,
                                                   const InputKeys& keys,
                                                   double omega0_scf) {
  std::vector<Named> result;

  const auto f_opt = ctx.pfc->get<double>(keys.f_axion);
  class_test_severe(!f_opt,
                    "%s = axion requires '%s' (decay constant, reduced-Planck units), or the "
                    "field's peak '%s'",
                    keys.potential.c_str(),
                    keys.f_axion.c_str(),
                    keys.f_peak.c_str());
  class_test(*f_opt <= 0.,
             "%s = axion requires %s > 0 (decay constant, reduced-Planck units)",
             keys.potential.c_str(),
             keys.f_axion.c_str());
  const double f             = *f_opt;
  const auto [n, theta]      = ReadAxionShape(ctx, keys);
  std::vector<double> params = {ctx.pfc->get_or(keys.m_axion, 0.), f, n, theta};

  // Resolved shooting value (written back by DoShooting) wins over any seed.
  bool shooting_param_present = false;
  if (auto sp = ctx.pfc->get<double>(keys.shooting_parameter)) {
    params[0]              = *sp;
    shooting_param_present = true;
  }

  auto species = std::make_unique<ScalarFieldSpecies>(*ctx.pba,
                                                      omega0_scf,
                                                      std::move(params),
                                                      /*scf_tuning_index=*/0,
                                                      /*attractor_ic_scf=*/false,
                                                      /*phi_ini_scf=*/theta * f,
                                                      /*phi_prime_ini_scf=*/0.,
                                                      AxionScalarFieldPotential(),
                                                      /*beta=*/0.,
                                                      keys.instance_name);
  if (!shooting_param_present) {
    species->shooting_targets_ = {{keys.Omega, keys.shooting_parameter, omega0_scf}};
    species->needs_shooting_   = true;
    if (species->scf_parameters_[0] <= 0.) {
      std::vector<double> g;
      std::vector<double> d;
      species->ComputeShootingGuess(ctx, g, d);
      species->scf_parameters_[0] = g[0];
    }
  }
  std::string key = species->name();
  result.push_back({std::move(key), std::move(species)});
  return result;
}

std::vector<Named> ScalarFieldSpecies::CreateAxionFromPeak(const SpeciesBuildContext& ctx,
                                                           const InputKeys& keys) {
  const auto pot_opt = ctx.pfc->get<std::string>(keys.potential);
  class_test_severe(!pot_opt || *pot_opt != "axion",
                    "'%s' is the peak of the axion field: it needs %s = axion",
                    keys.f_peak.c_str(),
                    keys.potential.c_str());
  for (const std::string* unknown :
       {&keys.Omega, &keys.f_axion, &keys.m_axion, &keys.shooting_parameter}) {
    class_test_severe(ctx.pfc->get<double>(*unknown).has_value(),
                      "'%s' cannot be given with '%s': the field shoots it so that its peak "
                      "sits where asked",
                      unknown->c_str(),
                      keys.f_peak.c_str());
  }
  const auto z_opt       = ctx.pfc->get<double>(keys.z_peak);
  const auto log10_z_opt = ctx.pfc->get<double>(keys.log10_z_peak);
  class_test_severe(z_opt.has_value() == log10_z_opt.has_value(),
                    "'%s' needs exactly one of '%s' and '%s': where the peak sits",
                    keys.f_peak.c_str(),
                    keys.z_peak.c_str(),
                    keys.log10_z_peak.c_str());
  const double f_peak = *ctx.pfc->get<double>(keys.f_peak);
  class_test(!(f_peak > 0. && f_peak < 1.),
             "%s = %g must lie in (0, 1)",
             keys.f_peak.c_str(),
             f_peak);
  const std::string& place_key = z_opt ? keys.z_peak : keys.log10_z_peak;
  const double place           = z_opt ? *z_opt : *log10_z_opt;
  const double ln_a_peak       = -std::log1p(z_opt ? *z_opt : std::pow(10., *log10_z_opt));
  const double a_ini           = ctx.ppr->a_ini_over_a_today_default;
  class_test(!(ln_a_peak < 0. && ln_a_peak > std::log(a_ini)),
             "%s = %g puts the peak outside the background table, which runs from a = %g to "
             "today",
             place_key.c_str(),
             place,
             a_ini);
  const auto [n, theta] = ReadAxionShape(ctx, keys);

  // The unknowns: the solved ones in a shooting build and the final one, else seeds. Only
  // DoShooting may give them. From the input (a <root>parameters.ini of a shooting run
  // carries them) they would fix m, f and the density today, and an edited peak would go
  // unseen, as 100*theta_s refuses h outside a shooting build.
  const auto ln_m  = ctx.pfc->get<double>(keys.shooting_ln_m);
  const auto ln_f  = ctx.pfc->get<double>(keys.shooting_ln_f);
  const auto Omega = ctx.pfc->get<double>(keys.shooting_Omega);
  class_test_severe((ln_m || ln_f || Omega) && !ctx.pfc->is_shooting,
                    "'%s', '%s' and '%s' are written by the shoot of '%s': remove them from "
                    "the input",
                    keys.shooting_ln_m.c_str(),
                    keys.shooting_ln_f.c_str(),
                    keys.shooting_Omega.c_str(),
                    keys.f_peak.c_str());
  const bool solved = ln_m.has_value() && ln_f.has_value() && Omega.has_value();
  AxionPeakSeed seed;
  if (!solved) {
    seed = SeedAxionPeak(ctx, f_peak, ln_a_peak, n, theta);
  }
  const double m           = ln_m ? std::exp(*ln_m) : seed.m;
  const double f           = ln_f ? std::exp(*ln_f) : seed.f;
  const double Omega_today = Omega ? *Omega : seed.Omega_today;

  auto species = std::make_unique<ScalarFieldSpecies>(*ctx.pba,
                                                      Omega_today,
                                                      std::vector<double>{m, f, n, theta},
                                                      /*scf_tuning_index=*/0,
                                                      /*attractor_ic_scf=*/false,
                                                      /*phi_ini_scf=*/theta * f,
                                                      /*phi_prime_ini_scf=*/0.,
                                                      AxionScalarFieldPotential(),
                                                      /*beta=*/0.,
                                                      keys.instance_name);
  species->peak_ln_m_key_  = keys.shooting_ln_m;
  species->peak_ln_f_key_  = keys.shooting_ln_f;
  species->peak_Omega_key_ = keys.shooting_Omega;
  if (!solved) {
    // The peak's place is set by m, its height by f, the closure by the density today
    // (Lambda does not reach back to the peak, so the system is block triangular).
    // Inverse slopes: ln a_peak ~ -ln m / q; f_peak/(1 - f_peak) ~ f^2.
    species->needs_shooting_   = true;
    species->shooting_targets_ = {{place_key, keys.shooting_ln_m, ln_a_peak},
                                  {keys.f_peak, keys.shooting_ln_f, f_peak},
                                  {keys.Omega, keys.shooting_Omega, 0.}};
    species->peak_guess_       = {std::log(m), std::log(f), Omega_today};
    species->peak_dxdF_        = {-seed.q, 0.5 / (f_peak * (1. - f_peak)), -1.};
  }
  std::vector<Named> result;
  std::string key = species->name();
  result.push_back({std::move(key), std::move(species)});
  return result;
}

std::vector<Named> ScalarFieldSpecies::CreateAllForComposite(const SpeciesBuildContext& ctx,
                                                             double beta) {
  // Builds the scalar-field child the Type3 composite owns: an injectable pure-1EXP
  // potential V = V0 * exp(-lambda*phi) with non-attractor FROZEN initial conditions
  // (phi_ini = 1e-4, phi'_ini = 0), shooting V0 to hit Omega_scf. Frozen ICs keep the
  // field negligible during radiation domination (so the Omega_r radiation-start check
  // is not tripped), and the (1-2beta) kinetic term in the background then has no early
  // effect. Distinct from the standalone CreateAll, which uses the exponential-
  // quintessence default potential + attractor ICs and must stay byte-identical.
  std::vector<Named> result;

  const double omega0_scf = ReadOmegaScf(ctx);
  if (omega0_scf == 0.) {
    return result;
  }

  // scf_parameters for a Type-3 run = [V0, lambda]: tuning index 0 shoots V0, entry 1
  // is the 1EXP slope lambda. The V0 entry is a placeholder; the shooting guess
  // (3 H0^2 Omega) provides the real starting value, and DoShooting writes the resolved
  // V0 back into scf_shooting_parameter for the final build.
  std::vector<double> scf_parameters;
  try {
    if (auto scf_params_opt = ctx.pfc->get<std::vector<double>>("scf_parameters")) {
      scf_parameters = *scf_params_opt;
    }
  }
  catch (const std::exception& e) {
    class_stop_severe("scf_parameters parse error: %s", e.what());
  }
  class_test_severe(scf_parameters.size() < 2,
                    "Type-3 (scf_veta) coupling requires scf_parameters = 'V0, lambda' (two "
                    "entries): tuning index 0 shoots V0, entry 1 is the 1EXP slope lambda.");
  const int scf_tuning_index = 0;                         // shoot V0
  ctx.pfc->get_or("scf_tuning_index", scf_tuning_index);  // consume (composite forces 0)

  // The composite controls the scalar-field ICs (always non-attractor frozen), so it
  // ignores attractor_ic_scf's value, but must still consume it to satisfy the
  // unread-parameter check (the standalone CreateAll, which would read it, is skipped
  // when scf_veta is active).
  ctx.pfc->get<std::string>("attractor_ic_scf");

  if (auto scf_shooting_opt = ctx.pfc->get<double>("scf_shooting_parameter")) {
    scf_parameters[scf_tuning_index] = *scf_shooting_opt;  // resolved V0
  }

  // Injectable pure-1EXP potential, params = [V0, lambda].
  ScalarFieldPotential exp1exp;
  exp1exp.V = [](double phi, const std::vector<double>& p) { return p[0] * std::exp(-p[1] * phi); };
  exp1exp.dV = [](double phi, const std::vector<double>& p) {
    return -p[1] * p[0] * std::exp(-p[1] * phi);
  };
  exp1exp.ddV = [](double phi, const std::vector<double>& p) {
    return p[1] * p[1] * p[0] * std::exp(-p[1] * phi);
  };
  exp1exp.shooting_guess =
      [](double omega, double H0, const std::vector<double>&, int) -> std::pair<double, double> {
    // Frozen field: rho_phi,today ~ V0 and rho/H0^2 = Omega, so V0 ~ 3 H0^2 Omega.
    const double v0 = 3.0 * H0 * H0 * omega;
    return {v0, 3.0 * H0 * H0};
  };

  auto field = std::make_unique<ScalarFieldSpecies>(*ctx.pba,
                                                    omega0_scf,
                                                    std::move(scf_parameters),
                                                    scf_tuning_index,
                                                    /*attractor_ic_scf=*/false,
                                                    /*phi_ini_scf=*/1e-4,
                                                    /*phi_prime_ini_scf=*/0.,
                                                    std::move(exp1exp),
                                                    beta);

  if (!ctx.pfc->get<double>("scf_shooting_parameter").has_value()) {
    field->shooting_targets_ = {{"Omega_scf", "scf_shooting_parameter", omega0_scf}};
    field->needs_shooting_   = true;

    std::vector<double> g;
    std::vector<double> d;
    field->ComputeShootingGuess(ctx, g, d);                   // 1EXP guess: V0 ~ 3 H0^2 Omega
    field->scf_parameters_[field->scf_tuning_index_] = g[0];  // seed V0 guess
  }

  result.push_back({"ScalarField", std::move(field)});
  return result;
}
