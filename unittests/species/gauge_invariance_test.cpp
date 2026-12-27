// The synchronous and the Newtonian gauge must give the same perturbations, for the species whose
// couplings, decays or switches enter the two gauges differently (#136). phi at three wavenumbers,
// and the comoving P(k), whose Newtonian form cancels delta against rho' theta/k^2 to (k/aH)^2 on
// super-horizon scales: errors of 1e-3 in rho' or in an initial condition show there.
//
// Design and the errors each of these caught:
// docs/superpowers/specs/2026-12-26-newtonian-gauge-remaining-species-design.md, and
// 2026-12-26-scalar-tensor-newtonian-gauge-design.md for the species that modify gravity (#564).
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <map>
#include <string>
#include <vector>

#include "background_module.h"
#include "nonlinear_module.h"
#include "perturbations_module.h"
#include "test_util.h"

namespace {

using Keys = std::map<std::string, std::string>;

struct Case {
  std::string name;
  Keys keys;
  double tol_phi;  ///< of the maximum of phi, at a > 0.02 (radiation streaming on in every mode)
  double tol_pk;   ///< of P(k), k >= 1e-4/Mpc
  /** Further columns of the perturbation output, to 1% of their maximum. */
  std::vector<const char*> columns;
  /** p_tot' can be compared with a difference of p_tot. Not with a field: it oscillates or switches,
   *  or its integration noise dominates the difference where p_tot is nearly constant. */
  bool smooth_pressure = true;
  /** The N-body gauge is refused with modified gravity. */
  bool nbody = true;
};

struct Result {
  std::vector<OutputTable> modes;
  std::vector<OutputTable> transfers;  ///< in the N-body gauge, at z = 3
  std::vector<double> pk;
};

constexpr double kPk[] = {1e-4, 3e-4, 1e-3, 1e-2, 0.05};

Result Run(const Case& c, const char* gauge) {
  FileContent fc = Quiet();
  fc.set("output", "mPk,mTk");
  fc.set("z_pk", "0, 3");
  fc.set("Nbody gauge transfer functions", c.nbody ? "yes" : "no");
  fc.set("P_k_max_1/Mpc", "0.1");
  fc.set("YHe", "0.25");
  fc.set("k_per_decade_for_pk", "4");
  fc.set("k_per_decade_for_bao", "4");
  fc.set("k_output_values", "0.001, 0.01, 0.05");
  fc.set("tol_perturb_integration", "1e-6");
  fc.set("gauge", gauge);
  for (const auto& [key, value] : c.keys) {
    fc.set(key, value);
  }
  Cosmology cosmo(fc);
  const auto& pt = cosmo.GetPerturbationsModule();
  const auto& nl = cosmo.GetNonlinearModule();
  // Two runs in one gauge agree perfectly.
  const bool newtonian = pt->GetPerturbs()->gauge == possible_gauges::newtonian;
  expect(newtonian == (std::string(gauge) != "synchronous"), "the gauge of the run");
  Result r;
  r.modes = pt->GetPerturbationTables(pt->index_md_scalars_);
  if (c.nbody) {
    r.transfers = pt->GetTransferTables(file_format::class_format, 3.);
  }
  for (const double k : kPk) {
    double pk = 0.;
    nl->nonlinear_pk_at_k_and_z(pk_linear, k, 0., nl->index_pk_m_, &pk, nullptr);
    r.pk.push_back(pk);
  }
  return r;
}

/** Largest difference of a density contrast in the N-body gauge, over the larger of itself and that
 *  of all matter, for k > 5e-4/Mpc. */
double NbodyDifference(const Result& s, const Result& n, std::string* worst) {
  const OutputTable& ts = s.transfers.at(0);
  const OutputTable& tn = n.transfers.at(0);
  const OutputColumn k  = ts.column("k (h/Mpc)");
  const OutputColumn m  = ts.column("d_m");
  double d              = 0.;
  for (const std::string& name : ts.names()) {
    if (name.rfind("d_", 0) != 0) {
      continue;
    }
    const OutputColumn xs = ts.column(name);
    const OutputColumn xn = tn.column(name);
    for (size_t i = 0; i < k.size(); ++i) {
      const double diff = std::fabs(xn[i] - xs[i]) / std::max(std::fabs(xs[i]), std::fabs(m[i]));
      if (k[i] > 7.5e-4 && diff > d) {
        d      = diff;
        *worst = name;
      }
    }
  }
  return d;
}

/** p_tot' against the difference of p_tot over two background steps, at z < 1e4. */
double PressureDerivativeError(const Case& c) {
  FileContent fc = Quiet();
  fc.set("output", "mPk");
  fc.set("YHe", "0.25");
  for (const auto& [key, value] : c.keys) {
    fc.set(key, value);
  }
  fc.set("gauge", "newtonian");
  Cosmology cosmo(fc);
  const auto& bg        = *cosmo.GetBackgroundModule();
  const OutputTable t   = bg.GetOutputTable();
  const OutputColumn z  = t.column("z");
  const OutputColumn x  = t.column("conf. time [Mpc]");
  const OutputColumn p  = t.column("(.)p_tot");
  const OutputColumn dp = t.column("(.)p_tot_prime");
  double d              = 0.;
  for (size_t i = 1; i + 1 < z.size(); ++i) {
    if (z[i] > 1. && z[i] < 1e4) {
      const double hm = x[i] - x[i - 1];
      const double hp = x[i + 1] - x[i];
      const double fd = (hm * hm * p[i + 1] - hp * hp * p[i - 1] + (hp * hp - hm * hm) * p[i]) /
                        (hm * hp * (hm + hp));
      d               = std::max(d, std::fabs(dp[i] / fd - 1.));
    }
  }
  return d;
}

}  // namespace

int main() {
  /* Tolerances: 2 to 5 times what was measured. That of phi includes the interpolation between the
     evolver's steps, up to 3e-4. The axion's are those of its switch, which matches
     to a power of H/m; the massive daughters' shrink with momenta_bins. */
  const std::vector<Case> cases = {
      // no exchange: the floor of the comparison
      {"LambdaCDM", {}, 3e-4, 2e-4},
      // psi drops out of the field's stress-energy; the coupling reads its proper-time derivative
      {"scalar field",
       {{"Omega_fld", "0"},
        {"Omega_scf", "0.1"},
        {"attractor_ic_scf", "yes"},
        {"scf_parameters", "10, 0, 0, 0"},
        {"N_ur", "2.0328"},
        {"N_ncdm", "1"},
        {"m_ncdm", "0.06"}},
       3e-4,
       2e-4,
       {},
       false},
      {"Type 3, beta = -0.5",
       {{"Omega_fld", "0"},
        {"Omega_scf", "0.7"},
        {"attractor_ic_scf", "no"},
        {"scf_parameters", "1, 1.22"},
        {"scf_veta", "-0.5"}},
       3e-4,
       2e-4,
       {"delta_scf", "theta_scf"},
       false},
      {"Type 3, beta = -100",
       {{"Omega_fld", "0"},
        {"Omega_scf", "0.7"},
        {"attractor_ic_scf", "no"},
        {"scf_parameters", "1, 1.22"},
        {"scf_veta", "-100"}},
       3e-4,
       2e-4,
       {},
       false},
      {"DRMD, tightly coupled",
       {{"f_idm_drmd", "0.1"},
        {"delta_Neff_drmd", "0.5"},
        {"z_stop", "1e4"},
        {"G_over_aH_drmd_ini", "1e5"}},
       1e-3,
       2e-4},
      {"NEDE", {{"f_NEDE", "0.1"}, {"m_NEDE", "316.2278"}}, 3e-4, 2e-3, {}, false},
      {"NEDE, trigger dark matter",
       {{"f_NEDE", "0.1"}, {"m_NEDE", "316.2278"}, {"Omega_trigger_NEDE", "0.004"}},
       5e-4,
       1e-3,
       {},
       false},
      {"axion, 1e-27 eV", {{"m_ula", "1e-27"}, {"Omega_ula", "0.02"}}, 1e-3, 3e-3, {}, false},
      // rho' = -3aH(rho+p) + exchange in the comoving density
      {"decaying dark matter", {{"Omega_dcdmdr", "0.12"}, {"Gamma_dcdm", "100"}}, 1e-4, 3e-4},
      {"interacting dark energy", {{"omega_idm_eff", "0.12"}, {"xi_ide", "-0.1"}}, 1e-4, 2e-4},
      {"dcdm_wdm, cold",
       {{"omega_cdm", "0.06"},
        {"w.type", "dcdm_wdm"},
        {"w.Omega_ini", "0.12"},
        {"w.vkick", "0.01"},
        {"w.Gamma", "20"},
        {"w.momenta_bins", "24"}},
       3e-4,
       5e-4},
      {"dcdm_wdm_dr, warm",
       {{"omega_cdm", "0.06"},
        {"w.type", "dcdm_wdm_dr"},
        {"w.Omega_ini", "0.12"},
        {"w.epsilon", "0.1"},
        {"w.Gamma", "20"},
        {"w.momenta_bins", "24"}},
       3e-4,
       8e-3},
      // The daughters start empty and the decays run out of equilibrium.
      {"decaying neutrinos",
       {{"N_ur", "2.0328"},
        {"d.type", "ncdm_decay_dr"},
        {"d.m", "0.3"},
        {"d.T", "0.71611"},
        {"d.deg", "1"},
        {"d.Gamma", "1e3"},
        {"d.quadrature_strategy", "3"},
        {"d.momenta_bins", "16"}},
       5e-4,
       2e-3},
      {"inverse decays",
       {{"N_ur", "2.0328"},
        {"d.type", "ncdm_decay_dr"},
        {"d.m", "0.3"},
        {"d.T", "0.71611"},
        {"d.deg", "1"},
        {"d.Gamma", "1e3"},
        {"d.inverse_decays", "yes"},
        {"d.quantum_statistics", "yes"},
        {"d.quadrature_strategy", "3"},
        {"d.momenta_bins", "16"},
        {"d.dr_N_q", "60"},
        {"d.dr_q_min", "1e-2"},
        {"d.dr_q_max", "1000"},
        {"d.dr_f_ini_l", "0"},
        {"d.dr_f_ini_phi", "0"},
        {"d.dr_reduced_moments", "6"},
        {"d.dr_table_max_dlna", "7e-3"},
        {"d.l_max", "9"},
        {"d.l_max_dr", "9"},
        {"P_k_max_1/Mpc", "0.05"},
        {"k_per_decade_for_pk", "2"},
        {"k_per_decade_for_bao", "2"},
        {"evolver_background", "3"},
        {"evolver_perturbations", "3"}},
       2e-4,
       3e-3,
       {"delta_d", "delta_d_l", "delta_d_phi"}},
      // On its own, without the collisions of the decays, whose rate the change of gauge reads. The
      // shift of its density is the integral of df/dln q: 20 bins leave 1e-2 in P(k), 40 bins 2e-3.
      {"dark radiation with its own distribution function",
       {{"x.type", "dr_psd"},
        {"x.statistics", "fermion"},
        {"x.dr_f_ini_l", "0.5"},
        {"x.dr_q_sampling", "linear"},
        {"x.dr_N_q", "40"},
        {"x.dr_q_max", "22"},
        {"x.l_max", "8"}},
       1e-3,
       4e-3},
      // The background leaves w = 1/3 while the majorons come and go (#569). A start after that would
      // go unseen here, since it is wrong equally in both gauges.
      {"majoron, 1 eV",
       {{"N_ur", "0"}, {"m_majoron", "1"}, {"Gamma_eff_majoron", "10"}},
       3e-4,
       3e-4,
       {"delta_nuphi"}},
      {"majoron, 10 eV",
       {{"N_ur", "0"}, {"m_majoron", "10"}, {"Gamma_eff_majoron", "10"}},
       3e-4,
       3e-4,
       {"delta_nuphi"}},
      // Modified gravity: its own Einstein equations in each gauge, and alpha at the start
      {"early modified gravity",
       {{"xi_st", "0.3"},
        {"phi_ini_st", "0.49"},
        {"lambda_st", "5e-109"},
        // at 20 rows per period delta phi, mostly phi' alpha on large scales, is 2% off
        {"back_integration_stepsize", "1e-3"}},
       3e-4,
       2e-4,
       {"delta_phi_st", "delta_phi_prime_st"},
       false,
       false},
      {"Brans-Dicke, omega = 10",
       {{"N_st", "0"}, {"xi_st", "0.025"}, {"phi_ini_st", "6.3"}},
       3e-4,
       2e-4,
       {"delta_phi_st"},
       false,
       false},
      {"thawing gravity",
       {{"lambda_tg", "1.4"}, {"xi_phi_ini2_tg", "-0.1"}, {"phi_ini_tg", "-0.1"}},
       3e-4,
       2e-4,
       {"delta_phi_tg", "delta_phi_prime_tg"},
       false,
       false},
  };

  for (const Case& c : cases) {
    run(c.name.c_str(), [&]() {
      const Result s = Run(c, "synchronous");
      const Result n = Run(c, "conformal newtonian");  // any name the parser takes
      double phi     = 0.;
      for (size_t ik = 0; ik < s.modes.size(); ++ik) {
        phi = std::max(phi, MaxGaugeDifference(s.modes[ik], n.modes[ik], "phi", 0.02));
      }
      double pk = 0.;
      for (size_t i = 0; i < s.pk.size(); ++i) {
        pk = std::max(pk, std::fabs(n.pk[i] / s.pk[i] - 1.));
      }
      std::string worst;
      const double nbody = c.nbody ? NbodyDifference(s, n, &worst) : 0.;
      const double dp    = c.smooth_pressure ? PressureDerivativeError(c) : 0.;
      std::printf("  phi %.1e  P(k) %.1e  N-body gauge %.1e (%s)  p_tot' %.1e\n",
                  phi,
                  pk,
                  nbody,
                  worst.c_str(),
                  dp);
      for (const char* column : c.columns) {
        double d = 0.;
        for (size_t ik = 0; ik < s.modes.size(); ++ik) {
          d = std::max(d, MaxGaugeDifference(s.modes[ik], n.modes[ik], column, 0.02));
        }
        std::printf("  %s %.1e\n", column, d);
        expect(d < 1e-2, column);
      }
      expect(nbody < 5e-3, "N-body gauge");
      expect(dp < 2e-3, "p_tot'");
      expect(phi < c.tol_phi, "phi");
      expect(pk < c.tol_pk, "P(k)");
    });
  }
  run("the quartic field's resonance", [&]() {
    // Refused at the same amplitude in both gauges: EMG passes above, 200 times its lambda does not.
    for (const char* gauge : {"synchronous", "newtonian"}) {
      FileContent fc = Quiet();
      fc.set("xi_st", "0.3");
      fc.set("phi_ini_st", "0.49");
      fc.set("lambda_st", "1e-106");
      fc.set("P_k_max_1/Mpc", "0.15");
      fc.set("gauge", gauge);
      ExpectThrow<std::exception>(fc, "parametric resonance", true);
    }
    // A share above a tenth at k = 2e-4/Mpc is no resonance: the first of these was refused in
    // Newtonian gauge only, the second (Brans-Dicke) in synchronous gauge only.
    const std::vector<Keys> harmless =
        {{{"xi_st", "0.3"}, {"phi_ini_st", "0.7"}, {"lambda_st", "1e-113"}},
         {{"N_st", "0"}, {"xi_st", "0.005"}, {"phi_ini_st", "14.1"}, {"lambda_st", "1e-140"}}};
    for (const Keys& keys : harmless) {
      for (const char* gauge : {"synchronous", "newtonian"}) {
        FileContent fc = Quiet();
        fc.set("output", "mPk");
        fc.set("P_k_max_1/Mpc", "0.01");
        fc.set("gauge", gauge);
        for (const auto& [key, value] : keys) {
          fc.set(key, value);
        }
        Cosmology(fc).GetPerturbationsModule();
      }
    }
  });
  run("combinations", [&]() {
    // Isocurvature modes of NEDE in the Newtonian gauge are off by tens of percent.
    FileContent fc = Quiet();
    fc.set("output", "tCl");
    fc.set("ic", "ad,cdi");
    fc.set("f_NEDE", "0.1");
    fc.set("m_NEDE", "316.2278");
    fc.set("gauge", "newtonian");
    ExpectThrow<std::exception>(fc, "isocurvature", true);
    // The axion and NEDE solve their background before the interacting sector is built.
    FileContent axion = Quiet();
    axion.set("m_ula", "1e-27");
    axion.set("Omega_ula", "0.02");
    axion.set("omega_idm_eff", "0.12");
    ExpectThrow<std::exception>(axion, "interacting dark energy");
    FileContent nede = Quiet();
    nede.set("f_NEDE", "0.1");
    nede.set("m_NEDE", "316.2278");
    nede.set("omega_idm_eff", "0.12");
    ExpectThrow<std::exception>(nede, "interacting dark energy");
    // NEDE's transition in tensor modes, which have no species approximations.
    FileContent tensors = Quiet();
    tensors.set("output", "tCl");
    tensors.set("modes", "s,t");
    tensors.set("l_max_tensors", "50");
    tensors.set("l_max_scalars", "50");
    tensors.set("f_NEDE", "0.1");
    tensors.set("m_NEDE", "316.2278");
    Cosmology(tensors).GetPerturbationsModule();
  });
  return failures == 0 ? 0 : 1;
}
