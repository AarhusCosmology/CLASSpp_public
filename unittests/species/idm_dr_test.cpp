// Dark matter coupled to dark radiation (IDM_DR_IDR: the ETHOS a_idm_dr and the NADM Gamma_0_nadm
// parametrisations).
//
// 1. The NADM limit of no dark radiation. At fixed Gamma_0_nadm, a_idm_dr = (3/4) Gamma_0_nadm /
//    omega_idr grows as N_idr -> 0, so the radiation's scattering rate dmu_idm_dr diverges while the
//    rate at which it drags the dark matter, (4/3) (rho_idr / rho_idm) dmu_idm_dr = Gamma_0_nadm
//    (1 + z), stays fixed. The radiation locks to the dark matter, and the momentum it takes from
//    it vanishes with rho_idr: the C_l are LambdaCDM's. The NADM radiation is a fluid; while the
//    fluid's equation lacked the drag dmu_idm_dr (theta_idm - theta_idr), the dark matter was
//    dragged towards radiation that never followed it, and the C_l differed from LambdaCDM's by
//    2% (TT, l = 3) and 4% (phiphi, L = 2000) at any N_idr below 0.03.
//    At finite N_idr the radiation's own pressure unlocks it from the dark matter late on, where
//    k^2 > 3 dmu_idm_dr a H, and the dark matter feels Gamma_0_nadm (1 + z) theta_idm: phiphi
//    at L = 2000 moves by 1.7e-2, 8.5e-4 and 1.1e-5 at N_idr = 1e-4, 1e-6 and 1e-8 (class_public
//    v3.4.3: 8.5e-4 at 1e-6). The test compares with the uncoupled sector (Gamma_0_nadm = 0) at
//    N_idr = 1e-8, which isolates the coupling: with f_idm_dr = 1 both codes move EE at l = 9 by
//    5e-4 to 1e-3 without any coupling.
// 2. The ETHOS tight-coupling approximation (n = 4, free-streaming radiation) against the exact
//    equations (the approximation never switched on), for one mode, k = 3/Mpc, while it leaves
//    tight coupling (a <= 1e-4). The slip theta_idm - theta_idr is first order in 1/dmu_idm_dr:
//    the time derivative of the forces, as for baryons and photons (class_public v3.4.3). With the
//    forces themselves in its place, a term of the wrong dimension, theta_idm_dr was off by 2.7e-4
//    of its amplitude instead of 1.2e-5 (delta_idm_dr today 8.6e-7 instead of 1e-8).
// 3. The shear of the radiation in tight coupling is gauge invariant. In synchronous gauge the output
//    had 0 for it, and the exact equations started from 0 when the approximation ended.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <map>
#include <string>
#include <vector>

#include "cosmology.h"
#include "nonfinite.h"
#include "output_table.h"
#include "parser.h"
#include "perturbations_module.h"
#include "spectra_module.h"

namespace {

FileContent Base() {
  FileContent fc;
  fc.set("h", "0.685");
  fc.set("omega_b", "0.0225");
  fc.set("omega_cdm", "0.119");
  fc.set("A_s", "2.1e-9");
  fc.set("n_s", "0.972");
  fc.set("tau_reio", "0.06");
  fc.set("N_ur", "3.044");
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
void CheckNadmWithoutRadiation() {
  FileContent coupled = Base();
  coupled.set("f_idm_dr", "1");
  coupled.set("N_idr", "1e-8");
  coupled.set("Gamma_0_nadm", "2e-8");
  coupled.set("tol_perturb_integration", "1e-8");
  FileContent uncoupled = coupled;
  uncoupled.set("Gamma_0_nadm", "0");
  const int lmax = 2000;
  auto a         = Cls(coupled, lmax);
  auto b         = Cls(uncoupled, lmax);
  for (const char* which : {"tt", "ee", "pp"}) {
    double d = 0.;
    int at   = 2;
    for (int l = 2; l <= lmax; ++l) {
      const double r = std::fabs(a.at(which)[l] / b.at(which)[l] - 1.);
      if (r > d) {
        d  = r;
        at = l;
      }
    }
    std::printf("NADM, N_idr = 1e-8, Gamma_0_nadm = 2e-8/Mpc against 0: %s to %.1e (l = %d)\n",
                which,
                d,
                at);
    assert(d < 1e-4);  // <= 1.1e-5 measured (pp, L = 2000); 2e-2 without the fluid's drag
  }
}

/* 2. */
OutputTable EthosMode(bool tight_coupling) {
  FileContent fc = Base();
  fc.set("f_idm_dr", "0.3");
  fc.set("xi_idr", "0.5");
  fc.set("a_idm_dr", "1e8");
  fc.set("nindex_idm_dr", "4");
  fc.set("output", "mPk");
  fc.set("P_k_max_1/Mpc", "0.01");
  fc.set("k_output_values", "3");
  fc.set("tol_perturb_integration", "1e-7");
  if (!tight_coupling) {
    fc.set("idm_dr_tight_coupling_trigger_tau_c_over_tau_h", "1e-12");
    fc.set("idm_dr_tight_coupling_trigger_tau_c_over_tau_k", "1e-12");
  }
  Cosmology cosmo(fc);
  const auto& pt = cosmo.GetPerturbationsModule();
  return pt->GetPerturbationTables(pt->index_md_scalars_).at(0);
}

void CheckEthosTightCoupling() {
  const OutputTable tca   = EthosMode(true);
  const OutputTable exact = EthosMode(false);
  const OutputColumn aT   = tca.column("a");
  const OutputColumn aE   = exact.column("a");
  const OutputColumn xT   = tca.column("theta_idm_dr");
  const OutputColumn xE   = exact.column("theta_idm_dr");
  /* the approximation's rows, interpolated linearly in ln a to the exact ones */
  double d   = 0.;
  double max = 0.;
  size_t j   = 1;
  for (size_t r = 0; r < aE.size(); ++r) {
    if (aE[r] > 1e-4 || aE[r] < aT[0] || aE[r] > aT[aT.size() - 1]) {
      continue;
    }
    while (j + 1 < aT.size() && aT[j] < aE[r]) {
      ++j;
    }
    const double f = std::log(aE[r] / aT[j - 1]) / std::log(aT[j] / aT[j - 1]);
    const double x = xT[j - 1] + f * (xT[j] - xT[j - 1]);
    d              = std::max(d, std::fabs(x - xE[r]));
    max            = std::max(max, std::fabs(xE[r]));
  }
  std::printf(
      "ETHOS n = 4, k = 3/Mpc, a <= 1e-4: theta_idm_dr with tight coupling against without, %.1e "
      "of its maximum\n",
      d / max);
  assert(d / max < 5e-5);  // 1.2e-5 measured; 2.7e-4 with the forces in place of their derivative
}

/* 3. */
OutputTable EthosGauge(const char* gauge) {
  FileContent fc = Base();
  fc.set("f_idm_dr", "0.3");
  fc.set("xi_idr", "0.5");
  fc.set("a_idm_dr", "1e8");
  fc.set("nindex_idm_dr", "4");
  fc.set("output", "mPk");
  fc.set("P_k_max_1/Mpc", "0.01");
  fc.set("k_output_values", "3");
  fc.set("tol_perturb_integration", "1e-7");
  fc.set("gauge", gauge);
  Cosmology cosmo(fc);
  const auto& pt = cosmo.GetPerturbationsModule();
  return pt->GetPerturbationTables(pt->index_md_scalars_).at(0);
}

void CheckShearAfterTightCoupling() {
  const OutputTable synchronous = EthosGauge("synchronous");
  const OutputTable newtonian   = EthosGauge("newtonian");
  /* point by point, through the end of the tight coupling at a = 1.04e-6 */
  const OutputColumn a  = newtonian.column("a");
  const OutputColumn aS = synchronous.column("a");
  const OutputColumn x  = newtonian.column("shear_idr");
  const OutputColumn xS = synchronous.column("shear_idr");
  double d              = 0.;
  for (size_t r = 0, j = 1; r < a.size() && a[r] < 1.1e-6; ++r) {
    if (a[r] < 5e-7) {
      continue;
    }
    while (j + 1 < aS.size() && aS[j] < a[r]) {
      ++j;
    }
    const double f     = std::log(a[r] / aS[j - 1]) / std::log(aS[j] / aS[j - 1]);
    const double error = std::fabs((xS[j - 1] + f * (xS[j] - xS[j - 1])) / x[r] - 1.);
    assert(!IsNonFinite(error));
    d = std::max(d, error);
  }
  std::printf(
      "ETHOS n = 4, k = 3/Mpc: shear_idr through the end of tight coupling in the two gauges, "
      "%.1e\n",
      d);
  assert(d < 1e-2);
}

}  // namespace

int main() {
  CheckNadmWithoutRadiation();
  CheckEthosTightCoupling();
  CheckShearAfterTightCoupling();
  return 0;
}
