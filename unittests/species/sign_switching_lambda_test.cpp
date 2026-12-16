// A sign-switching Lambda (z_switch_lambda) is rho_Lambda,0 S(a)/S(1), with
// S(a) = tanh[eta (ln a - ln a_t)]: negative before z_t, positive after, and today's Omega_Lambda
// at a = 1, so that the budget closes (H(z = 0) = H0). Its pressure is the one of the continuity
// equation, p = -rho - (1/3) d rho/d ln a, and p_tot_prime carries its p' (the base class's PPrime
// is 0).
//
// Its perturbations are those of the PPF closure, so that they conserve stress-energy too: TT and
// EE of the Newtonian gauge must then equal the synchronous ones, to LambdaCDM's own floor.
// (Unperturbed in the synchronous gauge, as before, it broke the perturbed continuity equation and
// the Newtonian gauge had to be refused.) PPF is defined relative to the rest of the universe, so
// a PPF fluid next to it is refused.
//
// A sharp switch (eta = 200, width 0.005 in ln a), run with the settings explanatory.ini gives for
// it (background step 5e-4, tol_perturb_integration 1e-5), must not make TT and EE depend on the
// source sampling step more than LambdaCDM's do: the species reports a sampling rate that rises
// toward the switch. Without it the step before the switch is the late-ISW one, 0.1 in ln a, and
// steps over the pressure spike: halving perturb_sampling_stepsize then moved TT by 88%, against
// LambdaCDM's own 9.5e-4.
//
// See docs/superpowers/specs/2026-11-28-sign-switching-lambda-design.md and
// docs/superpowers/specs/2026-12-16-sign-switching-lambda-ppf-design.md.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <exception>
#include <map>
#include <string>
#include <vector>

#include "background.h"
#include "background_module.h"
#include "constants.h"
#include "cosmology.h"
#include "parser.h"
#include "spectra_module.h"

namespace {

struct Table {
  OutputTable table;
  int Col(const std::string& name) const {
    const std::vector<std::string>& cols = table.names();
    for (size_t i = 0; i < cols.size(); ++i) {
      if (cols[i] == name) {
        return static_cast<int>(i);
      }
    }
    std::printf("column '%s' not found\n", name.c_str());
    assert(false);
    return -1;
  }
  double At(int r, int c) const {
    return table.column(c)[r];
  }
  int Rows() const {
    return static_cast<int>(table.rows());
  }
};

const double kH = 0.6766;

Table Run(const std::string& z_switch, const std::string& eta, const std::string& stepsize) {
  FileContent fc;
  fc.set("h", std::to_string(kH));
  fc.set("omega_b", "0.02242");
  fc.set("omega_cdm", "0.11933");
  fc.set("z_switch_lambda", z_switch);
  if (!eta.empty()) {
    fc.set("eta_switch_lambda", eta);
  }
  if (!stepsize.empty()) {
    fc.set("back_integration_stepsize", stepsize);
  }
  fc.set("output", "");  // background only
  Cosmology cosmo(fc);
  return Table{cosmo.GetBackgroundModule()->GetOutputTable()};
}

struct Spectra {
  std::vector<double> tt;
  std::vector<double> ee;
};

constexpr int kLmax = 2000;

Spectra RunSpectra(bool switched,
                   const std::string& sampling_step,
                   const std::string& gauge = "synchronous") {
  FileContent fc;
  fc.set("gauge", gauge);
  fc.set("h", std::to_string(kH));
  fc.set("omega_b", "0.02242");
  fc.set("omega_cdm", "0.11933");
  fc.set("N_ur", "2.0328");
  fc.set("N_ncdm", "1");
  fc.set("m_ncdm", "0.06");
  if (switched) {
    fc.set("z_switch_lambda", "1.5");
    fc.set("eta_switch_lambda", "200");
  }
  fc.set("back_integration_stepsize", "5e-4");  // resolves eta = 200: ten table steps per width
  fc.set("tol_perturb_integration", "1e-5");
  fc.set("perturb_sampling_stepsize", sampling_step);
  fc.set("output", "tCl,pCl");
  fc.set("l_max_scalars", std::to_string(kLmax));
  fc.set("input_verbose", "0");
  fc.set("write warnings", "no");
  fc.set("write parameters", "no");
  Cosmology cosmo(fc);
  const auto cl = cosmo.GetSpectraModule()->cl_output(kLmax);
  return Spectra{cl.at("tt"), cl.at("ee")};
}

/* how much halving the source sampling step moves each spectrum: max over l (k) of |X(0.1)/X(0.05)
   - 1| */
double MaxChange(const std::vector<double>& x1, const std::vector<double>& x2, size_t first) {
  double d = 0.;
  for (size_t i = first; i < x1.size(); ++i) {
    d = std::max(d, std::fabs(x1[i] / x2[i] - 1.));
  }
  return d;
}

void CheckSourceSamplingConverged() {
  const Spectra s1  = RunSpectra(true, "0.1");
  const Spectra s2  = RunSpectra(true, "0.05");
  const Spectra l1  = RunSpectra(false, "0.1");
  const Spectra l2  = RunSpectra(false, "0.05");
  const double tt_s = MaxChange(s1.tt, s2.tt, 2);
  const double tt_l = MaxChange(l1.tt, l2.tt, 2);
  const double ee_s = MaxChange(s1.ee, s2.ee, 2);
  const double ee_l = MaxChange(l1.ee, l2.ee, 2);
  std::printf(
      "eta = 200: halving the source step moves TT by %.1e (LambdaCDM %.1e), EE by %.1e (LambdaCDM "
      "%.1e)\n",
      tt_s,
      tt_l,
      ee_s,
      ee_l);
  assert(tt_s < tt_l + 3e-4);
  assert(ee_s < ee_l + 3e-4);
}

/* The PPF perturbations conserve stress-energy, so the C_l do not depend on the gauge: TT and EE of
   the Newtonian gauge against the synchronous one, max over l of |X_N/X_S - 1|, for the switch and for
   LambdaCDM. Measured 7.2e-5 in TT and 1.0e-4 in EE for both: LambdaCDM's own floor. */
void CheckGaugeIndependence() {
  const Spectra s_sync = RunSpectra(true, "0.1");
  const Spectra s_newt = RunSpectra(true, "0.1", "newtonian");
  const Spectra l_sync = RunSpectra(false, "0.1");
  const Spectra l_newt = RunSpectra(false, "0.1", "newtonian");
  const double tt_s    = MaxChange(s_newt.tt, s_sync.tt, 2);
  const double tt_l    = MaxChange(l_newt.tt, l_sync.tt, 2);
  const double ee_s    = MaxChange(s_newt.ee, s_sync.ee, 2);
  const double ee_l    = MaxChange(l_newt.ee, l_sync.ee, 2);
  std::printf(
      "eta = 200: Newtonian/synchronous - 1 in TT %.1e (LambdaCDM %.1e), in EE %.1e (LambdaCDM "
      "%.1e)\n",
      tt_s,
      tt_l,
      ee_s,
      ee_l);
  assert(tt_s < tt_l + 1e-4);
  assert(ee_s < ee_l + 1e-4);
}

}  // namespace

int main() {
  const double z_t = 2.;
  const double eta = 10.;
  const Table t    = Run("2", "10", "1e-3");
  const int ic_z   = t.Col("z");
  const int ic_H   = t.Col("H [1/Mpc]");
  const int ic_rho = t.Col("(.)rho_lambda");
  const int ic_tau = t.Col("conf. time [Mpc]");
  const int ic_p   = t.Col("(.)p_tot");
  const int ic_pp  = t.Col("(.)p_tot_prime");
  const int n      = t.Rows();

  /* closure: the last row is today */
  assert(std::fabs(t.At(n - 1, ic_z)) < 1e-12);
  const double H0          = kH * 1.e5 / _c_;
  const double h_ratio_err = t.At(n - 1, ic_H) / H0 - 1.;
  const double rho0        = t.At(n - 1, ic_rho);
  const double ln_a_t      = -std::log(1. + z_t);
  const double S1          = std::tanh(eta * (0. - ln_a_t));
  double rho_err_max       = 0.;
  bool negative_before     = false;
  bool positive_after      = false;
  for (int r = 0; r < n; ++r) {
    const double z      = t.At(r, ic_z);
    const double ln_a   = -std::log(1. + z);
    const double closed = rho0 * std::tanh(eta * (ln_a - ln_a_t)) / S1;
    /* relative to rho0, since rho crosses zero at z_t */
    rho_err_max = std::fmax(rho_err_max, std::fabs(t.At(r, ic_rho) - closed) / rho0);
    if (std::fabs(z - 5.) < 0.01) {
      negative_before = t.At(r, ic_rho) < -0.99 * rho0;
    }
    if (std::fabs(z - 0.5) < 0.01) {
      positive_after = t.At(r, ic_rho) > 0.99 * rho0;
    }
  }
  std::printf("H(0)/H0 - 1 = %+.2e  max |rho - closed form|/rho0 = %.2e\n",
              h_ratio_err,
              rho_err_max);
  assert(std::fabs(h_ratio_err) < 1e-10);
  assert(rho_err_max < 1e-12);
  assert(negative_before);
  assert(positive_after);

  /* p_tot_prime against a centred difference of p_tot in conformal time, around the switch, where
     -rho_Lambda' dominates it */
  double pp_err_max = 0.;
  double pp_max     = 0.;
  for (int r = 1; r + 1 < n; ++r) {
    const double z = t.At(r, ic_z);
    if (z < 1. || z > 3.5) {
      continue;
    }
    const double fd = (t.At(r + 1, ic_p) - t.At(r - 1, ic_p)) /
                      (t.At(r + 1, ic_tau) - t.At(r - 1, ic_tau));
    pp_err_max      = std::fmax(pp_err_max, std::fabs(t.At(r, ic_pp) - fd));
    pp_max          = std::fmax(pp_max, std::fabs(fd));
  }
  std::printf("max |p_tot_prime - finite difference| / max |p_tot_prime| = %.2e\n",
              pp_err_max / pp_max);
  assert(pp_err_max / pp_max < 1e-3);

  /* continuity, rho' = -3 a H (rho + p), which the Bianchi identity demands of a varying Lambda: p
     is not -rho but -rho - (1/3) d rho/d ln a. With p = -rho the background's H' (from rho + p) was
     not dH/dtau, and HMcode 2020's growth was 4% off the background's D at z < z_t. */
  const int ic_p_lambda = t.Col("(.)p_lambda");
  double cont_err_max   = 0.;
  double drho_max       = 0.;
  for (int r = 1; r + 1 < n; ++r) {
    const double z = t.At(r, ic_z);
    if (z < 1. || z > 3.5) {
      continue;
    }
    const double drho = (t.At(r + 1, ic_rho) - t.At(r - 1, ic_rho)) /
                        (t.At(r + 1, ic_tau) - t.At(r - 1, ic_tau));
    const double aH   = t.At(r, ic_H) / (1. + z);
    cont_err_max = std::fmax(cont_err_max,
                             std::fabs(drho + 3. * aH * (t.At(r, ic_rho) + t.At(r, ic_p_lambda))));
    drho_max     = std::fmax(drho_max, std::fabs(drho));
  }
  std::printf("max |rho_Lambda' + 3 aH (rho + p)| / max |rho_Lambda'| = %.2e\n",
              cont_err_max / drho_max);
  assert(cont_err_max / drho_max < 1e-3);

  /* PPF is defined relative to the rest of the universe: one PPF component at most */
  bool refused = false;
  try {
    FileContent fc;
    fc.set("z_switch_lambda", "2");
    fc.set("Omega_fld", "0.1");
    fc.set("use_ppf", "yes");
    fc.set("output", "mPk");
    Cosmology cosmo(fc);
    cosmo.GetPerturbationsModule();  // the modules are built on demand
  }
  catch (const std::exception& e) {
    refused = std::string(e.what()).find("both use the PPF closure, but at most one") !=
              std::string::npos;
  }
  assert(refused);

  /* the default eta and the default background step run, and still switch sign */
  const Table d = Run("2", "", "");
  bool switched = false;
  for (int r = 0; r < d.Rows(); ++r) {
    if (std::fabs(d.At(r, d.Col("z")) - 5.) < 0.05) {
      switched = d.At(r, d.Col("(.)rho_lambda")) < 0.;
    }
  }
  assert(switched);

  CheckSourceSamplingConverged();
  CheckGaugeIndependence();

  std::printf("sign-switching Lambda: OK\n");
  return 0;
}
