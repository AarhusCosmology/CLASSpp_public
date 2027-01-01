#include "sign_switching_lambda.h"

#include <algorithm>
#include <cmath>

#include "background.h"
#include "background_module.h"
#include "output_table.h"
#include "perturbations_module.h"

SignSwitchingLambdaSpecies::SignSwitchingLambdaSpecies(
    const background& pba, double omega0_lambda, double z_switch, double eta, double c_gamma_over_c)
    : LambdaSpecies(pba, omega0_lambda), z_switch_(z_switch), eta_(eta),
      c_gamma_over_c_(c_gamma_over_c), ln_a_switch_(-std::log1p(z_switch)),
      S_today_(std::tanh(eta * std::log1p(z_switch))) {}

void SignSwitchingLambdaSpecies::RegisterBackgroundIndices(int& index_bg) {
  LambdaSpecies::RegisterBackgroundIndices(index_bg);
  class_define_index(index_bg_p_lambda_, true, index_bg, 1);
}

double SignSwitchingLambdaSpecies::BackgroundDensityOverH0Sq(double a, double /*H0*/) const {
  return Omega0_lambda_ * std::tanh(eta_ * (std::log(a) - ln_a_switch_)) / S_today_;
}

void SignSwitchingLambdaSpecies::ComputeBackground(double a,
                                                   const double* /*pvecback_B*/,
                                                   double* pvecback) {
  const double t          = std::tanh(eta_ * (std::log(a) - ln_a_switch_));
  const double rho0       = Omega0_lambda_ * H0_ * H0_;
  pvecback[index_bg_rho_] = rho0 * t / S_today_;
  /* continuity: p = -rho - (1/3) d rho / d ln a */
  pvecback[index_bg_p_lambda_] = -pvecback[index_bg_rho_] -
                                 rho0 * eta_ * (1. - t * t) / (3. * S_today_);
}

double SignSwitchingLambdaSpecies::P(const double* pvecback) const {
  return pvecback[index_bg_p_lambda_];
}

double SignSwitchingLambdaSpecies::PPrime(double a,
                                          double H,
                                          const double* /*pvecback_B*/,
                                          const double* /*pvecback*/) const {
  /* p = -rho - rho_x/3 with rho_x = d rho/d ln a. d/d ln a of t = tanh(...) is eta (1 - t^2), and
     of (1 - t^2) it is -2 eta t (1 - t^2). */
  const double t         = std::tanh(eta_ * (std::log(a) - ln_a_switch_));
  const double rho0      = Omega0_lambda_ * H0_ * H0_ / S_today_;
  const double drho_dlna = rho0 * eta_ * (1. - t * t);
  const double d2rho     = -2. * rho0 * eta_ * eta_ * t * (1. - t * t);
  return a * H * (-drho_dlna - d2rho / 3.);
}

void SignSwitchingLambdaSpecies::AddBackgroundOutput(OutputTable& row,
                                                     const double* pvecback) const {
  LambdaSpecies::AddBackgroundOutput(row, pvecback);
  row.Set("(.)p_lambda", pvecback[index_bg_p_lambda_]);
}

double SignSwitchingLambdaSpecies::SourceSamplingRate(const double* pvecback) const {
  const double a = pvecback[bgm_->index_bg_a_];
  return a * pvecback[bgm_->index_bg_H_] /
         std::max(std::fabs(std::log(a) - ln_a_switch_), 1. / eta_);
}

std::vector<double> SignSwitchingLambdaSpecies::PerturbationBreaks() const {
  std::vector<double> ln_a;
  for (int widths = -6; widths <= 6; ++widths) {
    ln_a.push_back(ln_a_switch_ + widths / eta_);
  }
  return ln_a;
}

void SignSwitchingLambdaSpecies::RegisterPerturbationIndices(BaseSpecies::PerturbLayout& base,
                                                             perturb_vector* /*pv*/,
                                                             const precision* /*ppr*/,
                                                             int& index_pt,
                                                             const perturb_workspace* /*ppw*/,
                                                             possible_gauges /*gauge*/) {
  auto& layout = static_cast<PerturbLayout&>(base);
  class_define_index(layout.idx_Gamma, true, index_pt, 1);
}

void SignSwitchingLambdaSpecies::PerturbDerivs(const BaseSpecies::PerturbLayout& base,
                                               double /*tau*/,
                                               const double* /*y*/,
                                               double* dy,
                                               const perturb_parameters_and_workspace& ppaw) const {
  const auto& layout   = static_cast<const PerturbLayout&>(base);
  dy[layout.idx_Gamma] = ppaw.ppw->Gamma_prime_ppf;
}

void SignSwitchingLambdaSpecies::CopyPerturbationsAcrossSwitch(
    const BaseSpecies::PerturbLayout& old_base,
    const BaseSpecies::PerturbLayout& new_base,
    const double* old_y,
    double* new_y,
    const PerturbSwitchContext& /*ctx*/) const {
  const auto& old_l = static_cast<const PerturbLayout&>(old_base);
  const auto& new_l = static_cast<const PerturbLayout&>(new_base);
  if (old_l.idx_Gamma >= 0 && new_l.idx_Gamma >= 0) {
    new_y[new_l.idx_Gamma] = old_y[old_l.idx_Gamma];
  }
}

void SignSwitchingLambdaSpecies::AddPerturbationOutput(OutputTable& row,
                                                       const BaseSpecies::PerturbLayout& /*base*/,
                                                       double /*tau*/,
                                                       const double* /*y*/,
                                                       const PerturbationsModule& /*mod*/,
                                                       const perturb_workspace* ppw) const {
  row.Set("delta_rho_lambda", ppw->delta_rho_ppf);
  row.Set("rho_plus_p_theta_lambda", ppw->rho_plus_p_theta_ppf);
  row.Set("delta_p_lambda", ppw->delta_p_ppf);
}

void SignSwitchingLambdaSpecies::ComputePpf(double k,
                                            double a,
                                            double a_prime_over_a,
                                            const precision* ppr,
                                            const double* y,
                                            perturb_workspace* ppw) const {
  const double* pvecback = ppw->pvecback.data();
  const auto& layout     = static_cast<const PerturbLayout&>(
      *ppw->pv->species_layouts[collection_index_]);
  /* cs2 = 1: the transition scale of a quintessence-like component, as for the PPF fluid's
     default */
  Close({Rho(pvecback), P(pvecback), PPrime(a, pvecback[bgm_->index_bg_H_], nullptr, pvecback)},
        y[layout.idx_Gamma],
        1.,
        c_gamma_over_c_,
        k,
        a,
        a_prime_over_a,
        ppr,
        y,
        *bgm_,
        ppw);
}

std::optional<double> SignSwitchingLambdaSpecies::GetParam(const std::string& name) const {
  if (name == "z_switch") {
    return z_switch_;
  }
  if (name == "eta_switch") {
    return eta_;
  }
  return LambdaSpecies::GetParam(name);
}
