// DRMD: dark matter tightly coupled to a dark-radiation fluid until the rate Gamma dies away as
// exp(-(1 + z_stop)/(1 + z)) (arXiv:2508.03795).
//
// 1. A point the H0 advent calendar's run refused (door 19: Delta N_eff 0.249, f_idm 0.0065,
//    z_stop 1630, G/aH 1.6e11) at default precision against tol_perturb_integration = 1e-7.
//    Tight coupling ends at Gamma = 1e5 aH, and the exact equations then inherit a stiffness that
//    dies as Gamma does. ndf15 recomputes its Jacobian only when Newton converges too slowly; one
//    that overstates the damping of the slip theta_idr - theta_idm makes the corrections along it
//    small enough to pass, so the slip followed the predictor and grew until today: TT x1196 at
//    l = 2 and x7771 at l = 5 (class_public's tol 1e-5 passed this point). The exact equations now
//    restart the evolver at every decade of Gamma/(aH).
// 2. Two modes, k = 0.001 and 0.05/Mpc, leaving tight coupling, against the exact equations
//    (tight coupling never on): the slip on the first rows after the switch. There theta_idm is
//    matched to the slip at first order in 1/Gamma, (k^2 delta_idr/4 + aH theta)/((1 + R) Gamma);
//    without the 1/Gamma, a rate, the term had the wrong dimension and the slip was 140 times too
//    large at k = 0.001/Mpc (and phiphi at L > 500 4% off where tight coupling ends early).
// 3. The fluid alone (f_idm_drmd = 0) has no coupling: the column of Gamma/(aH) is 0, not 0/0.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <map>
#include <string>
#include <vector>

#include "background_module.h"
#include "cosmology.h"
#include "nonfinite.h"
#include "output_table.h"
#include "parser.h"
#include "perturbations_module.h"
#include "spectra_module.h"

namespace {

/* The refused point, with the calendar's base model (three degenerate neutrinos). */
FileContent RefusedPoint() {
  FileContent fc;
  fc.set("omega_b", "0.023150434717535973");
  fc.set("omega_cdm", "0.11851842701435089");
  fc.set("H0", "70.52574157714844");
  fc.set("A_s", "2.1667341803414635e-09");
  fc.set("n_s", "0.983513355255127");
  fc.set("tau_reio", "0.07304632663726807");
  fc.set("N_ur", "0.00441");
  fc.set("nu1.type", "ncdm_standard");
  fc.set("nu1.deg", "3");
  fc.set("nu1.T", "0.71611");
  fc.set("nu1.m", "0.058692981799443565");
  fc.set("delta_Neff_drmd", "0.24857492744922638");
  fc.set("f_idm_drmd", "0.006506612058728933");
  fc.set("z_stop", "1629.8162845289526");
  fc.set("G_over_aH_drmd_ini", "159839755596.7616");
  fc.set("input_verbose", "0");
  fc.set("write warnings", "no");
  fc.set("write parameters", "no");
  return fc;
}

std::map<std::string, std::vector<double>> Cls(FileContent fc, int lmax) {
  fc.set("output", "tCl,pCl,lCl");
  fc.set("l_max_scalars", std::to_string(lmax));
  Cosmology cosmo(fc);
  return cosmo.GetSpectraModule()->cl_output(lmax);
}

/* 1. */
void CheckRefusedPointConverges() {
  FileContent tight = RefusedPoint();
  tight.set("tol_perturb_integration", "1e-7");
  const int lmax = 500;
  auto a         = Cls(RefusedPoint(), lmax);
  auto b         = Cls(tight, lmax);
  for (const char* which : {"tt", "ee", "pp"}) {
    double d = 0.;
    int at   = 2;
    for (int l = 2; l <= lmax; ++l) {
      const double r = std::fabs(a.at(which)[l] / b.at(which)[l] - 1.);
      assert(!IsNonFinite(r));  // a NaN would compare false below and pass unseen
      if (r > d) {
        d  = r;
        at = l;
      }
    }
    std::printf(
        "DRMD point of the calendar, default precision against tol 1e-7: %s to %.1e (l = %d)\n",
        which,
        d,
        at);
    assert(d < 1e-3);  // 1.5e-4 measured (TT, l = 2); x1196 at l = 2 without the restarts
  }
}

/* 2. */
OutputTable Mode(double k, bool tight_coupling) {
  FileContent fc = RefusedPoint();
  fc.set("output", "mPk");
  fc.set("P_k_max_1/Mpc", "0.1");
  fc.set("k_output_values", std::to_string(k));
  fc.set("tol_perturb_integration", "1e-7");
  if (!tight_coupling) {
    fc.set("idm_drmd_tight_coupling_trigger_G_over_aH", "1e30");
  }
  Cosmology cosmo(fc);
  const auto& pt = cosmo.GetPerturbationsModule();
  return pt->GetPerturbationTables(pt->index_md_scalars_).at(0);
}

/* The slip theta_idr - theta_idm (gauge invariant) on the first rows after the switch, against
   the exact equations interpolated linearly in ln a: the largest relative difference. */
double SlipAfterSwitch(double k) {
  const OutputTable tca   = Mode(k, true);
  const OutputTable exact = Mode(k, false);
  const OutputColumn aT   = tca.column("a");
  const OutputColumn aE   = exact.column("a");
  const OutputColumn mT   = tca.column("theta_idm_drmd");
  const OutputColumn rT   = tca.column("theta_idr_drmd");
  const OutputColumn mE   = exact.column("theta_idm_drmd");
  const OutputColumn rE   = exact.column("theta_idr_drmd");
  /* Exact slip at the approximation's rows; tight coupling holds the slip at zero (to rounding in
     the output's gauge transformation), so the switch is the first row that carries one. */
  std::vector<double> sE(aT.size(), 0.);
  size_t j = 1;
  for (size_t r = 0; r < aT.size(); ++r) {
    if (aT[r] < aE[0] || aT[r] > aE[aE.size() - 1]) {
      continue;
    }
    while (j + 1 < aE.size() && aE[j] < aT[r]) {
      ++j;
    }
    const double f = std::log(aT[r] / aE[j - 1]) / std::log(aE[j] / aE[j - 1]);
    sE[r]          = (rE[j - 1] - mE[j - 1]) + f * ((rE[j] - mE[j]) - (rE[j - 1] - mE[j - 1]));
  }
  /* A row on a zero crossing of the exact slip would take that rounding for a slip. */
  const auto no_slip = [&](size_t r) {
    const double slip = std::fabs(rT[r] - mT[r]);
    return slip <= 1e-2 * std::fabs(sE[r]) || slip <= 1e-14 * std::fabs(rT[r]);
  };
  size_t first = 0;
  while (first < aT.size() && no_slip(first)) {
    ++first;
  }
  assert(first < aT.size());
  double d = 0.;
  for (size_t r = first; r < std::min(first + 4, aT.size()); ++r) {
    const double e = std::fabs((rT[r] - mT[r]) / sE[r] - 1.);
    assert(!IsNonFinite(e));  // std::max would drop a NaN (and a NaN row also ends the search)
    d = std::max(d, e);
    std::printf("  k = %g/Mpc, a = %.4e: slip %.4e, exact %.4e\n", k, aT[r], rT[r] - mT[r], sE[r]);
  }
  return d;
}

void CheckSwitchSlip() {
  for (const double k : {0.001, 0.05}) {
    const double d = SlipAfterSwitch(k);
    std::printf("DRMD, k = %g/Mpc: slip after the switch against the exact equations, %.1e\n",
                k,
                d);
    assert(d < 1e-3);  // 5.5e-6 and 6.2e-5 measured; 1.4e2 at k = 0.001 without the 1/Gamma
  }
}

}  // namespace

int main() {
  {
    FileContent fc = RefusedPoint();
    fc.set("f_idm_drmd", "0");
    fc.set("output", "");
    Cosmology cosmo(fc);
    const auto G = cosmo.GetBackgroundModule()->GetOutputTable().column("G_over_aH_drmd");
    for (const double g : G) {
      assert(!IsNonFinite(g) && g == 0.);
    }
  }

  CheckRefusedPointConverges();
  CheckSwitchSlip();
  return 0;
}
