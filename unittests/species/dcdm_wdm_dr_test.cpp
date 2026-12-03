// Unit test for DCDM_WDM_DR_Species (dcdm_wdm_dr): input guards, and the energy the
// decays put into the warm daughter and the dark radiation, against the injection
// integrals of the model (docs/superpowers/specs/2026-12-03-dcdm-wdm-dr-design.md).
#include <cassert>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <vector>

#include "background.h"
#include "background_module.h"
#include "cosmology.h"
#include "parser.h"
#include "species/dcdm_wdm_dr_species.h"

static FileContent BaseFc(const char* epsilon) {
  FileContent fc;
  fc.set("ddm.type", "dcdm_wdm_dr");
  fc.set("ddm.Gamma", "100");
  fc.set("ddm.epsilon", epsilon);
  fc.set("ddm.Omega_ini", "0.05");
  return fc;
}

// Which exception the factory raises (the guards run before the daughter is built,
// so a context holding only the input suffices): 's' severe (invalid_argument),
// 'c' computation (runtime_error, a sampler rejects the point), '-' none reached.
static char FactoryThrows(FileContent& fc) {
  SpeciesBuildContext sctx{};
  sctx.pfc = &fc;
  try {
    DCDM_WDM_DR_Species::CreateAll(sctx);
  }
  catch (const std::invalid_argument&) {
    return 's';
  }
  catch (const std::runtime_error&) {
    return 'c';
  }
  catch (...) {
    return '?';
  }
  return '-';
}

// Background-only run; returns the table and checks the injection integrals.
static void CheckEnergy(const char* epsilon_str, double eps) {
  FileContent fc = BaseFc(epsilon_str);
  fc.set("h", "0.67");
  fc.set("Omega_cdm", "0.20");
  fc.set("output", "");
  Cosmology cosmo(fc);
  auto& bgm = cosmo.GetBackgroundModule();

  const OutputTable table              = bgm->GetOutputTable();
  const std::vector<std::string>& cols = table.names();
  auto col                             = [&](const std::string& nm) {
    for (size_t i = 0; i < cols.size(); ++i) {
      if (cols[i] == nm) {
        return static_cast<int>(i);
      }
    }
    std::printf("column '%s' not found\n", nm.c_str());
    assert(false);
    return -1;
  };
  const int ic_z    = col("z");
  const int ic_tau  = col("conf. time [Mpc]");
  const int ic_dcdm = col("(.)rho_dcdm_ddm");
  const int ic_wdm  = col("(.)rho_wdm_ddm");
  const int ic_dr   = col("(.)rho_dr_ddm");
  const int n_rows  = bgm->bt_size_;
  auto row          = [&](int r, int c) { return table.column(c)[r]; };

  // The sector's reserve (Omega_dcdmwdm, shot) is DCDM + WDM + DR today.
  {
    const int r          = n_rows - 1;
    const double crit    = row(r, col("(.)rho_crit"));  // = H0^2 today
    const double sector  = (row(r, ic_dcdm) + row(r, ic_wdm) + row(r, ic_dr)) / crit;
    const double reserve = bgm->GetOmega0Species("ddm");
    std::printf("eps=%s: reserve %.8f, DCDM+WDM+DR today %.8f\n", epsilon_str, reserve, sector);
    assert(std::fabs(reserve - sector) < 1e-6);  // the shooter's tol_shooting_deltaF
  }

  // Per unit parent energy a decay at a' leaves, at a (x = a'/a), the daughter
  // energy sqrt((1 - 2 eps) + eps^2 x^2) per particle and the DR energy eps x.
  const double Gamma = 100. * 1.e3 / _c_;  // the species' conversion
  auto row_at_z      = [&](double z_target) {
    int best = n_rows - 1;
    for (int r = 0; r < n_rows; ++r) {
      if (std::fabs(row(r, ic_z) - z_target) < std::fabs(row(best, ic_z) - z_target)) {
        best = r;
      }
    }
    return best;
  };
  // The daughter's own momentum discretisation (dcdm_wdm's, unchanged here) leaves it
  // 1.2e-2 below its integral at z = 9 for v = 0.25 and 1e-3 today, the same for
  // dcdm_wdm at that velocity, and halves at 300 bins: so z <= 3 at dcdm_wdm's 5e-3.
  // The DR is this composite's own and follows its integral to ~1e-5.
  for (int target_row : {row_at_z(3.), row_at_z(1.), n_rows - 1}) {
    const double a_t = 1. / (1. + row(target_row, ic_z));
    double wdm       = 0.;
    double dr        = 0.;
    for (int r = 1; r <= target_row; ++r) {
      const double dtau = row(r, ic_tau) - row(r - 1, ic_tau);
      auto rate         = [&](int rr) {
        const double ap = 1. / (1. + row(rr, ic_z));
        return ap * Gamma * row(rr, ic_dcdm) * std::pow(ap / a_t, 3);
      };
      auto x  = [&](int rr) { return (1. / (1. + row(rr, ic_z))) / a_t; };
      auto e  = [&](int rr) { return std::sqrt((1. - 2. * eps) + eps * eps * x(rr) * x(rr)); };
      wdm    += 0.5 * (rate(r - 1) * e(r - 1) + rate(r) * e(r)) * dtau;
      dr     += 0.5 * (rate(r - 1) * eps * x(r - 1) + rate(r) * eps * x(r)) * dtau;
    }
    const double rel_wdm = std::fabs(wdm - row(target_row, ic_wdm)) / row(target_row, ic_wdm);
    const double rel_dr  = std::fabs(dr - row(target_row, ic_dr)) / row(target_row, ic_dr);
    std::printf("eps=%s z=%.3g: daughter %.2e, DR %.2e off the injection integrals\n",
                epsilon_str,
                row(target_row, ic_z),
                rel_wdm,
                rel_dr);
    assert(rel_wdm < 5e-3);
    assert(rel_dr < 1e-4);
  }

  // eps = 1/2: a massless daughter and the DR share the decay equally.
  if (eps == 0.5) {
    const int r      = n_rows - 1;
    const double rel = std::fabs(row(r, ic_wdm) / row(r, ic_dr) - 1.);
    std::printf("eps=1/2: rho_wdm/rho_dr - 1 = %.2e today\n", rel);
    assert(rel < 5e-3);
  }
}

int main() {
  // ── Input guards ────────────────────────────────────────────────────────────
  {
    FileContent fc = BaseFc("0.1");
    fc.set("gauge", "newtonian");
    SpeciesBuildContext sctx{};
    sctx.pfc   = &fc;
    bool threw = false;
    try {
      DCDM_WDM_DR_Species::CreateAll(sctx);
    }
    catch (const std::exception& e) {
      threw = std::string(e.what()).find("synchronous gauge only") != std::string::npos;
    }
    assert(threw);
  }
  {
    FileContent fc;  // no epsilon
    fc.set("ddm.type", "dcdm_wdm_dr");
    fc.set("ddm.Gamma", "100");
    fc.set("ddm.Omega_ini", "0.05");
    assert(FactoryThrows(fc) == 's');
  }
  {
    FileContent fc = BaseFc("0.1");  // vkick is not free in this model
    fc.set("ddm.vkick", "0.1");
    assert(FactoryThrows(fc) == 's');
  }
  for (const char* bad : {"0.6", "0", "-0.1"}) {
    FileContent fc = BaseFc(bad);
    assert(FactoryThrows(fc) == 'c');
  }

  // ── Energy the decays put into the daughter and the DR ──────────────────────
  CheckEnergy("0.2", 0.2);
  CheckEnergy("0.01", 0.01);
  CheckEnergy("0.5", 0.5);

  // ── Perturbed run smoke test (16 bins, as the calendar runs it) ─────────────
  {
    FileContent fc = BaseFc("0.01");
    fc.set("h", "0.67");
    fc.set("Omega_cdm", "0.20");
    fc.set("output", "tCl,pCl,lCl,mPk");
    fc.set("lensing", "yes");
    fc.set("l_max_scalars", "600");
    fc.set("P_k_max_h/Mpc", "1.");
    fc.set("ddm.momenta_bins", "16");
    Cosmology cosmo(fc);
    auto& spm = cosmo.GetSpectraModule();
    (void) spm;
    std::printf("full perturbed dcdm_wdm_dr pipeline ran\n");
  }

  std::printf("dcdm_wdm_dr test passed\n");
  return 0;
}
