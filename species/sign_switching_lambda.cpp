#include "sign_switching_lambda.h"

#include <algorithm>
#include <cmath>

#include "background.h"
#include "background_module.h"
#include "output_table.h"

SignSwitchingLambdaSpecies::SignSwitchingLambdaSpecies(const background& pba,
                                                       double omega0_lambda,
                                                       double z_switch,
                                                       double eta)
    : LambdaSpecies(pba, omega0_lambda), z_switch_(z_switch), eta_(eta),
      ln_a_switch_(-std::log1p(z_switch)), S_today_(std::tanh(eta * std::log1p(z_switch))) {}

void SignSwitchingLambdaSpecies::RegisterBackgroundIndices(int& index_bg) {
  LambdaSpecies::RegisterBackgroundIndices(index_bg);
  class_define_index(index_bg_p_lambda_, true, index_bg, 1);
}

void SignSwitchingLambdaSpecies::ComputeBackground(double a,
                                                   const double* /*pvecback_B*/,
                                                   double* pvecback) {
  const double t                 = std::tanh(eta_ * (std::log(a) - ln_a_switch_));
  const double rho0              = Omega0_lambda_ * H0_ * H0_;
  pvecback[index_bg_rho_lambda_] = rho0 * t / S_today_;
  /* continuity: p = -rho - (1/3) d rho / d ln a */
  pvecback[index_bg_p_lambda_] = -pvecback[index_bg_rho_lambda_] -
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

std::optional<double> SignSwitchingLambdaSpecies::GetParam(const std::string& name) const {
  if (name == "z_switch") {
    return z_switch_;
  }
  if (name == "eta_switch") {
    return eta_;
  }
  return LambdaSpecies::GetParam(name);
}
