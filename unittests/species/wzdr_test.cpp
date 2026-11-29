// Wess-Zumino dark radiation (N_wzdr; Aloni et al. 2111.00014 app. A, Schöneberg and Franco Abellán
// 2206.11276 sec. 2). The checks:
//
// 1. The momentum quadrature against the Maxwell-Boltzmann closed forms in K_0, K_1, K_2
//    (computed here independently, by the trapezoid rule on K_nu(x) = int e^{-x cosh t} cosh(nu t)).
// 2. For Bose-Einstein and Fermi-Dirac, the thermodynamic identities x rho_hat' = 4 rho_hat -
//    c_hat and x p_hat' = -3 (rho_hat - p_hat) between separately integrated quantities, and the
//    x -> 0 limits rho_hat = p_hat = 1, c_hat = 4.
// 3. The table's Hermite interpolation against the quadrature.
// 4. The species state: entropy conservation, continuity (p against -rho - (1/3) d rho/d ln a,
//    #517's lesson), c_s^2 against dp/drho, and N from N_IR (1 + r_g)^(-1/3) to N_IR.
// 5. Aloni et al.'s fig. 1 model (Maxwell-Boltzmann, z_t = 2e4, r_g = 8/7) through a whole
//    background run, against the closed forms.
// 6. Without NCDM in the run the perturbations start before the step (the start-time test used to
//    ask DeviationFromRadiation only when NCDM was present).
// 7. Synchronous against Newtonian gauge, with the radiation approximations off.
// 8. The refusals, and N_wzdr = 0.
//
// See docs/superpowers/specs/2026-11-29-wess-zumino-dark-radiation-design.md.
#include <algorithm>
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
#include "perturbations_module.h"
#include "wzdr_species.h"

namespace {

/* K_nu(x) = int_0^inf exp(-x cosh t) cosh(nu t) dt: the trapezoid rule converges geometrically
   for this analytic, doubly exponentially decaying integrand. */
double BesselK(int nu, double x) {
  const double h = 0.02;
  double sum     = 0.5 * std::exp(-x);
  for (int i = 1;; ++i) {
    const double t     = i * h;
    const double term  = std::exp(-x * std::cosh(t) + nu * t) * 0.5 * (1. + std::exp(-2. * nu * t));
    sum               += term;
    if (term < 1e-18 * sum) {
      break;
    }
  }
  return h * sum;
}

struct ClosedMB {
  double rho, p, c, drho, dp, dc;
};

/* Maxwell-Boltzmann (2111.00014 eq. A3): rho_hat = x^2 K_2/2 + x^3 K_1/6, p_hat = x^2 K_2/2, and
   with d(x^n K_n)/dx = -x^n K_(n-1): c_hat = 4 rho_hat - x rho_hat' and the derivatives. */
ClosedMB ClosedFormMB(double x) {
  const double K0 = BesselK(0, x);
  const double K1 = BesselK(1, x);
  const double K2 = BesselK(2, x);
  const double x2 = x * x;
  const double x3 = x2 * x;
  const double x4 = x3 * x;
  return ClosedMB{x2 * K2 / 2. + x3 * K1 / 6.,
                  x2 * K2 / 2.,
                  2. * x2 * K2 + 5. / 6. * x3 * K1 + x4 * K0 / 6.,
                  -(x2 * K1 + x3 * K0) / 6.,
                  -x2 * K1 / 2.,
                  -x2 * K1 / 3. - x3 * K0 / 6. - x4 * K1 / 6.};
}

/* 1. */
void CheckQuadratureAgainstMaxwellBoltzmann() {
  double d = 0.;
  for (double x : {1e-5, 1e-3, 0.01, 0.1, 0.3, 0.7, 1., 1.7, 3., 5., 10., 20., 40.}) {
    const auto q = WzdrThermoTable::Integrate(0, x);
    const auto c = ClosedFormMB(x);
    for (double e :
         {q.rho - c.rho, q.p - c.p, q.c - c.c, q.drho - c.drho, q.dp - c.dp, q.dc - c.dc}) {
      d = std::max(d, std::fabs(e));
    }
  }
  std::printf("1. quadrature - Maxwell-Boltzmann closed forms: max %.1e\n", d);
  assert(d < 1e-12);
}

/* 2. */
void CheckIdentitiesAndLimits() {
  double d   = 0.;
  double lim = 0.;
  for (int sigma : {-1, 0, 1}) {
    for (double x = 1e-5; x < 45.; x *= 1.37) {
      const auto v = WzdrThermoTable::Integrate(sigma, x);
      d            = std::max(d, std::fabs(x * v.drho - (4. * v.rho - v.c)));
      d            = std::max(d, std::fabs(x * v.dp + 3. * (v.rho - v.p)));
    }
    const auto z = WzdrThermoTable::Integrate(sigma, WzdrThermoTable::kXMin);
    lim          = std::max({lim, std::fabs(z.rho - 1.), std::fabs(z.p - 1.), std::fabs(z.c - 4.)});
  }
  std::printf("2. thermodynamic identities: max %.1e; x = 1e-6 limits: max %.1e\n", d, lim);
  assert(d < 1e-12);
  assert(lim < 1e-10);
}

/* 3. */
void CheckTable() {
  double d  = 0.;
  double dd = 0.;
  for (int sigma : {-1, 0, 1}) {
    const WzdrThermoTable& table = WzdrThermoTable::For(sigma);
    for (double lx = std::log(2e-6); lx < std::log(44.); lx += 0.0037) {
      const double x = std::exp(lx);
      const auto t   = table.At(x);
      const auto q   = WzdrThermoTable::Integrate(sigma, x);
      d  = std::max({d, std::fabs(t.rho - q.rho), std::fabs(t.p - q.p), std::fabs(t.c - q.c)});
      dd = std::max({dd, std::fabs(t.drho - q.drho), std::fabs(t.dp - q.dp)});
    }
  }
  std::printf("3. table - quadrature: values max %.1e, derivatives max %.1e\n", d, dd);
  /* 4.4e-9 and 2.8e-8 measured, near x = 5-10: an error of 5e-9 in N, w and c_s^2, four orders
     below the reference code's own drift, for a table of 630 nodes built in ~4 ms (2900 nodes and
     12 ms for 2e-10). The derivatives only steer the Newton steps. */
  assert(d < 1e-8);
  assert(dd < 1e-7);
}

background Background() {
  background pba{};
  pba.H0       = 0.6766 * 1e5 / _c_;
  pba.T_cmb    = 2.7255;
  pba.Omega0_g = 5.4e-5;
  return pba;
}

/* 4. */
void CheckState() {
  const background pba = Background();
  const double r_g     = WZDRSpecies::kDefaultRg;
  const double z_t     = 2e4;
  for (int sigma : {-1, 0, 1}) {
    const WZDRSpecies sp(pba, 0.5, z_t, r_g, sigma);
    const WzdrThermoTable& table = WzdrThermoTable::For(sigma);
    double entropy               = 0.;
    double continuity            = 0.;
    double sound                 = 0.;
    const double h               = 1e-4;
    for (double lna = std::log(1e-8); lna < 0.; lna += 0.013) {
      const auto s   = sp.StateAt(std::exp(lna));
      const auto v   = table.At(s.x);
      const double y = s.x / (std::exp(lna) * (1. + z_t));
      entropy = std::max(entropy,
                         std::fabs(y * y * y / (1. + r_g * (0.75 * v.rho + 0.25 * v.p)) - 1.));
      const auto up = sp.StateAt(std::exp(lna + h));
      const auto dn = sp.StateAt(std::exp(lna - h));
      /* rho = F_rho a^-4 (up to a constant): continuity is d ln F_rho/d ln a = 1 - 3 p/rho */
      const double dlnF = (std::log(up.F_rho) - std::log(dn.F_rho)) / (2. * h);
      continuity        = std::max(continuity, std::fabs(dlnF - (1. - 3. * s.F_p / s.F_rho)));
      /* c_s^2 = (d p/d ln a)/(d rho/d ln a), with p = F_p a^-4 */
      const double dp   = (up.F_p * std::exp(-4. * h) - dn.F_p * std::exp(4. * h)) / (2. * h);
      const double drho = (up.F_rho * std::exp(-4. * h) - dn.F_rho * std::exp(4. * h)) / (2. * h);
      sound             = std::max(sound, std::fabs(dp / drho - s.cs2));
    }
    const double uv = sp.StateAt(1e-12).F_rho / std::pow(1. + r_g, -1. / 3.) - 1.;
    const double ir = sp.StateAt(1.).F_rho - 1.;
    std::
        printf("4. spinstat %+d: entropy %.1e, continuity %.1e, c_s^2 %.1e, N_UV %.1e, N_IR %.1e\n",
               sigma,
               entropy,
               continuity,
               sound,
               uv,
               ir);
    assert(entropy < 1e-12);
    assert(continuity < 1e-7);
    assert(sound < 1e-7);
    assert(std::fabs(uv) < 1e-10);
    assert(std::fabs(ir) < 1e-12);
  }
}

FileContent Quiet() {
  FileContent fc;
  fc.set("input_verbose", "0");
  fc.set("background_verbose", "0");
  fc.set("write warnings", "no");
  fc.set("write parameters", "no");
  return fc;
}

/* 5. Aloni et al.'s fig. 1, through the background. */
void CheckFigureOne() {
  FileContent fc = Quiet();
  fc.set("N_wzdr", "0.5");
  fc.set("zt_wzdr", "2e4");
  fc.set("spinstat_wzdr", "0");
  fc.set("output", "");
  Cosmology cosmo(fc);
  const OutputTable& t  = cosmo.GetBackgroundModule()->GetOutputTable();
  const OutputColumn z  = t.column("z");
  const OutputColumn N  = t.column("(.)N_wzdr");
  const OutputColumn w  = t.column("(.)w_wzdr");
  const OutputColumn c2 = t.column("(.)cs2_wzdr");
  const double r_g      = 8. / 7.;
  const double a_t      = 1. / (1. + 2e4);
  double dN             = 0.;
  double dw             = 0.;
  double dc             = 0.;
  double w_min          = 1.;
  double z_w_min        = 0.;
  for (size_t r = 0; r < z.size(); r += 10) {
    if (z[r] < 1e2 || z[r] > 1e7) {
      continue;
    }
    /* x(a) by bisection on (x a_t/a)^3 = 1 + r_g s_hat(x), closed forms */
    const double a = 1. / (1. + z[r]);
    double lo      = a / a_t;
    double hi      = lo * std::cbrt(1. + r_g);
    for (int i = 0; i < 60; ++i) {
      const double x                                                    = 0.5 * (lo + hi);
      const auto c                                                      = ClosedFormMB(x);
      const double xr                                                   = x * a_t / a;
      (xr * xr * xr > 1. + r_g * (0.75 * c.rho + 0.25 * c.p) ? hi : lo) = x;
    }
    const auto c       = ClosedFormMB(0.5 * (lo + hi));
    const double s     = 0.75 * c.rho + 0.25 * c.p;
    const double N_ref = 0.5 * (1. + r_g * c.rho) / std::pow(1. + r_g * s, 4. / 3.);
    const double w_ref = (1. + r_g * c.p) / (1. + r_g * c.rho) / 3.;
    /* Aloni et al. eq. (A6), their own form */
    const double x2    = std::pow(0.5 * (lo + hi), 2);
    const double c_ref = 1. / 3. - r_g / 36. * x2 * c.p /
                                       (1. + r_g * (0.75 * c.rho + (0.25 + x2 / 12.) * c.p));
    dN                 = std::max(dN, std::fabs(N[r] / N_ref - 1.));
    dw                 = std::max(dw, std::fabs(w[r] - w_ref));
    dc                 = std::max(dc, std::fabs(c2[r] - c_ref));
    if (w[r] < w_min) {
      w_min   = w[r];
      z_w_min = z[r];
    }
  }
  std::printf(
      "5. fig. 1 (MB, z_t = 2e4): N %.1e, w %.1e, c_s^2 (eq. A6) %.1e; w_min %.4f at z = %.0f\n",
      dN,
      dw,
      dc,
      w_min,
      z_w_min);
  assert(dN < 1e-9 && dw < 1e-9 && dc < 1e-9);
  assert(std::fabs(w_min - 0.288) < 1e-3 && z_w_min > 6e3 && z_w_min < 1e4);
}

/* 6. */
void CheckStartBeforeStep() {
  FileContent fc = Quiet();
  fc.set("N_wzdr", "0.5");
  fc.set("log10_zt_wzdr", "4.6");
  fc.set("output", "mPk");
  fc.set("k_output_values", "1e-4");
  fc.set("P_k_max_1/Mpc", "1e-3");
  Cosmology cosmo(fc);
  const auto& pt                        = cosmo.GetPerturbationsModule();
  const std::vector<OutputTable> tables = pt->GetPerturbationTables(pt->index_md_scalars_);
  const double a_start                  = tables[0].column("a")[0];
  const background pba                  = Background();
  const WZDRSpecies sp(pba, 0.5, std::pow(10., 4.6), WZDRSpecies::kDefaultRg, -1);
  const auto s           = sp.StateAt(a_start);
  const double deviation = std::fabs(s.F_p / s.F_rho - 1. / 3.);
  std::printf("6. k = 1e-4/Mpc starts at z = %.3g (z_t = %.3g), |w - 1/3| = %.1e there\n",
              1. / a_start - 1.,
              std::pow(10., 4.6),
              deviation);
  /* The table's first row is the first stored step, a few percent in tau after the start
     (tau = 1.497 against the start's 1.408 Mpc here), and |w - 1/3| grows like a^2: 1.1e-3 at the
     row for 0.97e-3 at the start. Without the fix this mode started at z ~ 4e3, inside the step. */
  assert(deviation < 1.5e-3);
  assert(1. / a_start - 1. > 6. * std::pow(10., 4.6));
}

/* 7. */
void CheckGauge() {
  std::vector<std::vector<OutputTable>> runs;
  for (const char* gauge : {"synchronous", "newtonian"}) {
    FileContent fc = Quiet();
    fc.set("N_wzdr", "1");
    fc.set("log10_zt_wzdr", "4.3");
    fc.set("gauge", gauge);
    fc.set("output", "mTk");
    fc.set("P_k_max_1/Mpc", "0.1");
    fc.set("k_per_decade_for_pk", "2");
    fc.set("k_per_decade_for_bao", "2");
    fc.set("k_output_values", "0.01, 0.1");
    fc.set("radiation_streaming_approximation", "3");
    fc.set("ur_fluid_approximation", "3");
    fc.set("l_max_g", "50");
    fc.set("l_max_pol_g", "50");
    fc.set("l_max_ur", "50");
    /* At 1e-7 the comparison's floor is ~2e-4 for photons, ur and WZDR alike (late, oscillating
       rows interpolated linearly); at 1e-10 all three are below 7e-5. */
    fc.set("tol_perturb_integration", "1e-10");
    Cosmology cosmo(fc);
    const auto& pt = cosmo.GetPerturbationsModule();
    runs.push_back(pt->GetPerturbationTables(pt->index_md_scalars_));
  }
  for (size_t ik = 0; ik < 2; ++ik) {
    const OutputTable& S  = runs[0][ik];
    const OutputTable& N  = runs[1][ik];
    const OutputColumn aS = S.column("a");
    const OutputColumn aN = N.column("a");
    for (const char* name : {"phi", "delta_wzdr", "theta_wzdr"}) {
      const OutputColumn xs = S.column(name);
      const OutputColumn xn = N.column(name);
      /* the synchronous rows, converted to Newtonian gauge by AddPerturbationOutput, interpolated
         linearly in ln a to the Newtonian ones */
      double d   = 0.;
      double max = 0.;
      size_t j   = 1;
      for (size_t r = 0; r < aN.size(); ++r) {
        if (aN[r] < 1e-6 || aN[r] < aS[0] || aN[r] > aS[aS.size() - 1]) {
          continue;
        }
        while (j + 1 < aS.size() && aS[j] < aN[r]) {
          ++j;
        }
        const double f = std::log(aN[r] / aS[j - 1]) / std::log(aS[j] / aS[j - 1]);
        const double x = xs[j - 1] + f * (xs[j] - xs[j - 1]);
        d              = std::max(d, std::fabs(x - xn[r]));
        max            = std::max(max, std::fabs(xn[r]));
      }
      std::printf("7. k = %s: %-10s synchronous - Newtonian %.1e of its maximum\n",
                  ik == 0 ? "0.01" : "0.1 ",
                  name,
                  d / max);
      assert(d / max < 1e-4);  // <= 4.1e-5 measured
    }
  }
}

template <class E>
void ExpectThrow(FileContent fc, const char* fragment) {
  try {
    fc.set("output", "");
    Cosmology cosmo(fc);
  }
  catch (const E& e) {
    const std::string what = e.what();
    if (what.find(fragment) == std::string::npos) {
      std::printf("unexpected message: %s\n", what.c_str());
      assert(false);
    }
    return;
  }
  std::printf("no error for '%s'\n", fragment);
  assert(false);
}

FileContent Sector() {
  FileContent fc = Quiet();
  fc.set("N_wzdr", "0.5");
  fc.set("log10_zt_wzdr", "4.3");
  return fc;
}

/* 8. */
void CheckRefusals() {
  FileContent none = Quiet();
  none.set("N_wzdr", "0.5");
  ExpectThrow<std::invalid_argument>(none, "exactly one of 'zt_wzdr' and 'log10_zt_wzdr'");
  FileContent both = Sector();
  both.set("zt_wzdr", "2e4");
  ExpectThrow<std::invalid_argument>(both, "exactly one of 'zt_wzdr' and 'log10_zt_wzdr'");
  FileContent negative = Sector();
  negative.set("N_wzdr", "-0.1");
  ExpectThrow<std::runtime_error>(negative, "must not be negative");
  FileContent zt = Quiet();
  zt.set("N_wzdr", "0.5");
  zt.set("zt_wzdr", "0");
  ExpectThrow<std::runtime_error>(zt, "must be positive");
  FileContent rg = Sector();
  rg.set("rg_wzdr", "0");
  ExpectThrow<std::runtime_error>(rg, "rg_wzdr");
  FileContent stat = Sector();
  stat.set("spinstat_wzdr", "2");
  ExpectThrow<std::runtime_error>(stat, "spinstat_wzdr");
  FileContent alone = Quiet();
  alone.set("rg_wzdr", "1.75");
  ExpectThrow<std::invalid_argument>(alone, "did not read input parameter(s): rg_wzdr");
  FileContent g2 = Sector();
  g2.set("g2_wzdr", "2");
  ExpectThrow<std::invalid_argument>(g2, "did not read input parameter(s): g2_wzdr");
  try {
    FileContent iso = Sector();
    iso.set("ic", "ad,nid");
    iso.set("output", "mPk");
    Cosmology cosmo(iso);
    cosmo.GetPerturbationsModule();  // modules are built on demand
    assert(false);
  }
  catch (const std::invalid_argument& e) {
    assert(std::string(e.what()).find("only adiabatic initial conditions") != std::string::npos);
  }
  /* N_wzdr = 0 switches the sector off and still reads the other keys */
  FileContent off = Sector();
  off.set("N_wzdr", "0");
  off.set("rg_wzdr", "1.75");
  off.set("output", "");
  Cosmology cosmo(off);
  const auto& names = cosmo.GetBackgroundModule()->GetOutputTable().names();
  assert(std::find(names.begin(), names.end(), "(.)rho_wzdr") == names.end());
  std::printf("8. refusals: ok\n");
}

/* 9. Radiation today, not a field HMcode 2020 must refuse: N_wzdr = 10 is Omega_wzdr = 1.2e-4 at
   h = 0.6766, above HMcode's 1e-4 for "fields that do not cluster". And 100 theta_s shooting with
   NCDM beside WZDR. */
void CheckHMcodeAndShooting() {
  FileContent hm = Quiet();
  hm.set("N_wzdr", "10");
  hm.set("YHe", "0.25");  // BBN sees N_UV = 7.8, beyond its table
  hm.set("log10_zt_wzdr", "4.3");
  hm.set("output", "mPk");
  hm.set("non_linear", "hmcode");
  hm.set("P_k_max_1/Mpc", "1");
  Cosmology hmcode(hm);
  hmcode.GetNonlinearModule();
  FileContent sh = Quiet();
  sh.set("N_wzdr", "0.5");
  sh.set("log10_zt_wzdr", "4.3");
  sh.set("output", "");
  sh.set("100*theta_s", "1.0411");
  sh.set("N_ur", "2.0328");
  sh.set("N_ncdm", "1");
  sh.set("m_ncdm", "0.06");
  Cosmology shot(sh);
  const double h     = shot.GetDerivedParameter("h");
  const double theta = shot.GetDerivedParameter("100*theta_s");
  std::printf("9. HMcode 2020 with N_wzdr = 10: ok; 100 theta_s = %.6f shoots h = %.4f\n",
              theta,
              h);
  assert(std::fabs(theta / 1.0411 - 1.) < 1e-5);
  assert(h > 0.69 && h < 0.72);
}

}  // namespace

int main() {
  CheckQuadratureAgainstMaxwellBoltzmann();
  CheckIdentitiesAndLimits();
  CheckTable();
  CheckState();
  CheckFigureOne();
  CheckStartBeforeStep();
  CheckGauge();
  CheckRefusals();
  CheckHMcodeAndShooting();
  return 0;
}
