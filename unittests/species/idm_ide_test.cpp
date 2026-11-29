// Interacting dark matter and dark energy (IDM_IDE: omega_idm_eff, xi_ide, w_ide; the iDM-DE model
// of the H0 World Cup, arXiv:2607.13283, after sec. II of 1910.09853). Dark matter and a w = -0.999
// fluid exchange Q = xi H rho_ide along the dark-matter velocity.
//
// 1. The closed-form background obeys the coupled continuity equations, keeps Omega_idm,eff as its
//    early-time dark matter, and closes the budget (H(z = 0) = H0).
// 2. The dark-energy initial condition is the radiation-era attractor of the coupled equations and,
//    at xi = 0, CLASS's fluid initial condition.
// 3. The background counts the sector's dark matter as matter: Omega_m = Omega_b + Omega_idm.
//    Before the background split a composite by its children, a sector of type Other counted as
//    dark energy whenever its pressure was negative. Type3 (CDM + quintessence) had Omega_m(z = 0)
//    = 0.048, the baryons alone, instead of 0.312.
// 4. At xi = 0 the sector is CDM plus a w = -0.999, c_s^2 = 1 fluid without PPF.
// 5. Gauge invariance at xi = -0.3: with the radiation hierarchies in full (no streaming
//    approximations, whose closures differ between the gauges and enter theta_T), the synchronous
//    and Newtonian perturbations of both components agree to the integration tolerance. The
//    coupling coefficients are tied to the background (rho'/rho contains xi), so a wrong one breaks
//    this.
// 6. The refusals.
//
// See docs/superpowers/specs/2026-11-28-interacting-dark-matter-dark-energy-design.md.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <exception>
#include <stdexcept>
#include <string>
#include <vector>

#include "background_module.h"
#include "constants.h"
#include "cosmology.h"
#include "idm_ide_species.h"
#include "parser.h"
#include "perturbations_module.h"
#include "spectra_module.h"

namespace {

const double kH = 0.6766;

FileContent Base() {
  FileContent fc;
  fc.set("h", std::to_string(kH));
  fc.set("omega_b", "0.02242");
  fc.set("input_verbose", "0");
  fc.set("write warnings", "no");
  fc.set("write parameters", "no");
  return fc;
}

FileContent Sector(const std::string& xi) {
  FileContent fc = Base();
  fc.set("omega_cdm", "0");
  fc.set("omega_idm_eff", "0.11933");
  fc.set("xi_ide", xi);
  return fc;
}

int Col(const OutputTable& t, const std::string& name) {
  const std::vector<std::string>& cols = t.names();
  for (size_t i = 0; i < cols.size(); ++i) {
    if (cols[i] == name) {
      return static_cast<int>(i);
    }
  }
  std::printf("column '%s' not found\n", name.c_str());
  assert(false);
  return -1;
}

/* 1. The closed forms against the coupled continuity equations, by centred differences in ln a. */
void CheckClosedForms() {
  for (const double xi : {0., -0.1, -0.5, -1.5}) {
    const IdmIdeBackground bg = IdmIdeBackground::FromClosure(0.95, 0.26, xi, -0.999, 2.2e-4);
    assert(std::fabs(bg.OmegaIdmEff() / 0.26 - 1.) < 1e-14);
    assert(std::fabs(bg.Omega_idm + bg.Omega_ide - 0.95) < 1e-15);
    double err = 0.;
    for (const double a : {1e-6, 1e-3, 0.1, 0.5, 1.}) {
      const double e        = 1e-5;
      const double up       = a * std::exp(e);
      const double dn       = a * std::exp(-e);
      const double drho_idm = (bg.RhoIdm(up) - bg.RhoIdm(dn)) / (2. * e);
      const double drho_ide = (bg.RhoIde(up) - bg.RhoIde(dn)) / (2. * e);
      const double scale    = bg.RhoIdm(a) + bg.RhoIde(a);
      err = std::max(err, std::fabs(drho_idm - (-3. * bg.RhoIdm(a) + xi * bg.RhoIde(a))) / scale);
      err = std::max(err, std::fabs(drho_ide - (-3. * (1. + bg.w) - xi) * bg.RhoIde(a)) / scale);
    }
    /* the dark matter the early universe sees */
    const double early = bg.RhoIdm(1e-8) * 1e-24 / (bg.H0 * bg.H0);
    std::printf(
        "xi = %+.1f: continuity residual %.1e, rho_idm a^3 at a = 1e-8 / Omega_idm,eff - 1 = "
        "%+.1e\n",
        xi,
        err,
        early / 0.26 - 1.);
    assert(err < 1e-9);
    assert(std::fabs(early / 0.26 - 1.) < 1e-10);
  }
  /* n = -3w - xi = 0: rho_idm a^3 grows as ln a, the limit of (a^n - 1)/n */
  IdmIdeBackground flat{0.3, 0.7, 0., -0.999, 1.};
  flat.xi               = -3. * flat.w;
  IdmIdeBackground near = flat;
  near.xi               = flat.xi - 1e-9;
  /* N() is 0 up to the FMA contraction of -3w - xi, and both sides are smooth through n = 0 */
  assert(std::fabs(flat.N()) < 1e-15);
  assert(std::fabs(flat.RhoIdm(0.1) / near.RhoIdm(0.1) - 1.) < 1e-8);
}

/* 2. The attractor: B (1 + w - 2 xi) = A, and A [5 - 3w + 9 (1 - w)(1 + w + xi/3) / (1 + w - 2 xi)]
   = -(1 + w + xi/3), the k^2 tau and k^4 tau^2 orders of the dark-energy equations in the radiation
   era; and CLASS's fluid initial condition with c_s^2 = 1 at xi = 0. */
void CheckAttractor() {
  for (const double w : {-0.999, -0.9, -1.1}) {
    for (const double xi : {0., -0.5, -2., 0.5}) {
      if (xi * (1. + w) > 0.) {
        continue;
      }
      double A = 0.;
      double B = 0.;
      IdeAttractorCoefficients(w, xi, A, B);
      const double e  = 1. + w;
      const double r1 = B * (e - 2. * xi) - A;
      const double r2 = A * (5. - 3. * w + 9. * (1. - w) * (e + xi / 3.) / (e - 2. * xi)) +
                        (e + xi / 3.);
      assert(std::fabs(r1) < 1e-14 * std::fabs(A) + 1e-300);
      assert(std::fabs(r2) < 1e-12 * std::fabs(e + xi / 3.));
      if (xi == 0.) {
        /* FluidSpecies: delta = -(k tau)^2/4 (1+w)/(7-6w) curvature_ini, with C = curvature_ini/2 */
        assert(std::fabs(A * 0.5 / (-(1. + w) / (4. * (7. - 6. * w))) - 1.) < 1e-14);
        assert(std::fabs(B * 0.5 / (-1. / (4. * (7. - 6. * w))) - 1.) < 1e-14);
      }
    }
  }
}

/* The total's continuity, max over z < 10 of |rho' / (-3 aH (rho + p)) - 1|, and of |p_tot_prime -
   p'| / max |p'|, by centred differences in the background table: both are at the differences'
   floor, the same for an uncoupled run. */
struct Continuity {
  double rho = 0.;
  double p   = 0.;
};

Continuity TableContinuity(const OutputTable& t) {
  const int n    = static_cast<int>(t.rows());
  const int iz   = Col(t, "z");
  const int iH   = Col(t, "H [1/Mpc]");
  const int itau = Col(t, "conf. time [Mpc]");
  const int irho = Col(t, "(.)rho_tot");
  const int ip   = Col(t, "(.)p_tot");
  const int ipp  = Col(t, "(.)p_tot_prime");
  Continuity c;
  double ppm = 0.;
  for (int r = 1; r + 1 < n; ++r) {
    if (t.column(iz)[r] > 10.) {
      continue;
    }
    const double dtau = t.column(itau)[r + 1] - t.column(itau)[r - 1];
    const double drho = (t.column(irho)[r + 1] - t.column(irho)[r - 1]) / dtau;
    const double aH   = t.column(iH)[r] / (1. + t.column(iz)[r]);
    c.rho = std::max(c.rho,
                     std::fabs(drho / (-3. * aH * (t.column(irho)[r] + t.column(ip)[r])) - 1.));
    const double dp = (t.column(ip)[r + 1] - t.column(ip)[r - 1]) / dtau;
    c.p             = std::max(c.p, std::fabs(t.column(ipp)[r] - dp));
    ppm             = std::max(ppm, std::fabs(dp));
  }
  c.p /= ppm;
  return c;
}

/* 1 and 3 on a full background */
void CheckBackground() {
  FileContent fc = Sector("-0.5");
  fc.set("output", "");
  Cosmology cosmo(fc);
  const OutputTable t = cosmo.GetBackgroundModule()->GetOutputTable();
  const int n         = static_cast<int>(t.rows());
  assert(std::fabs(t.column(Col(t, "z"))[n - 1]) < 1e-12);
  const double H0 = kH * 1.e5 / _c_;
  const double dH = t.column(Col(t, "H [1/Mpc]"))[n - 1] / H0 - 1.;

  const double Omega_idm = cosmo.GetDerivedParameter("Omega0_idm");
  const double Omega_ide = cosmo.GetDerivedParameter("Omega0_ide");
  const double Omega_b   = 0.02242 / (kH * kH);
  const double Omega_m   = cosmo.GetDerivedParameter("Omega_m");
  const IdmIdeBackground bg{Omega_idm, Omega_ide, -0.5, -0.999, H0};
  const double eff_err = bg.OmegaIdmEff() * kH * kH / 0.11933 - 1.;

  FileContent ref = Base();
  ref.set("omega_cdm", "0.11933");
  ref.set("Omega_Lambda", "0");
  ref.set("w0_fld", "-0.999");
  ref.set("output", "");
  Cosmology ref_cosmo(ref);
  const Continuity c  = TableContinuity(t);
  const Continuity c0 = TableContinuity(ref_cosmo.GetBackgroundModule()->GetOutputTable());

  std::printf(
      "xi = -0.5: H(0)/H0 - 1 = %+.1e, Omega_idm,eff recovered to %+.1e, Omega_m - Omega_b - "
      "Omega_idm = %+.1e, continuity %.1e (uncoupled %.1e), p' %.1e (uncoupled %.1e)\n",
      dH,
      eff_err,
      Omega_m - Omega_b - Omega_idm,
      c.rho,
      c0.rho,
      c.p,
      c0.p);
  assert(std::fabs(dH) < 1e-10);
  assert(std::fabs(eff_err) < 1e-12);
  /* the synchronous gauge keeps Omega0_cdm_min_synchronous of CDM */
  assert(std::fabs(Omega_m - Omega_b - Omega_idm) < 2e-10);
  assert(c.rho < 2. * c0.rho);
  assert(c.p < 2. * c0.p);
}

/* 3: Type3's CDM is matter, though its scalar field has w = -1 */
void CheckType3OmegaM() {
  FileContent fc = Base();
  fc.set("Omega_fld", "0");
  fc.set("Omega_scf", "0.1");
  fc.set("attractor_ic_scf", "yes");
  fc.set("scf_parameters", "10.0, 0.0, 0.0, 0.0, 100.0, 0.0");
  fc.set("scf_veta", "0.2");
  fc.set("output", "");
  Cosmology cosmo(fc);
  const double Omega_m = cosmo.GetDerivedParameter("Omega_m");
  const double sum     = 0.02242 / (kH * kH) + cosmo.GetDerivedParameter("Omega0_cdm");
  std::printf("Type3: Omega_m = %.6f, Omega_b + Omega_cdm = %.6f\n", Omega_m, sum);
  assert(std::fabs(Omega_m / sum - 1.) < 1e-12);
}

std::vector<double> Cl(FileContent fc, const char* which, int lmax) {
  fc.set("output", "tCl,pCl");
  fc.set("l_max_scalars", std::to_string(lmax));
  Cosmology cosmo(fc);
  return cosmo.GetSpectraModule()->cl_output(lmax).at(which);
}

/* 4. xi = 0 against CDM + the fluid */
void CheckXiZero() {
  FileContent fluid = Base();
  fluid.set("omega_cdm", "0.11933");
  fluid.set("Omega_Lambda", "0");
  fluid.set("w0_fld", "-0.999");
  fluid.set("cs2_fld", "1");
  fluid.set("use_ppf", "no");
  const int lmax = 2000;
  for (const char* which : {"tt", "ee"}) {
    const std::vector<double> a = Cl(Sector("0"), which, lmax);
    const std::vector<double> b = Cl(fluid, which, lmax);
    double d                    = 0.;
    for (int l = 2; l <= lmax; ++l) {
      d = std::max(d, std::fabs(a[l] / b[l] - 1.));
    }
    std::printf("xi = 0 against CDM + fluid: %s to %.1e\n", which, d);
    assert(d < 2e-5);  // 2e-6 measured; the rkdp45 steps differ with the vector's layout
  }
}

/* 5. Gauge invariance per k, every hierarchy in full */
void CheckGauge() {
  std::vector<std::vector<OutputTable>> runs;
  for (const char* gauge : {"synchronous", "newtonian"}) {
    FileContent fc = Sector("-0.3");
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
    fc.set("tol_perturb_integration", "1e-7");
    Cosmology cosmo(fc);
    const auto& pt = cosmo.GetPerturbationsModule();
    runs.push_back(pt->GetPerturbationTables(pt->index_md_scalars_));
  }
  for (size_t ik = 0; ik < 2; ++ik) {
    const OutputTable& S  = runs[0][ik];
    const OutputTable& N  = runs[1][ik];
    const OutputColumn aS = S.column("a");
    const OutputColumn aN = N.column("a");
    for (const char* name : {"phi", "delta_idm", "theta_idm", "delta_ide", "theta_ide"}) {
      const OutputColumn xs = S.column(name);
      const OutputColumn xn = N.column(name);
      /* the synchronous rows, converted to Newtonian gauge by AddPerturbationOutput, interpolated
         linearly in ln a to the Newtonian ones */
      double d   = 0.;
      double max = 0.;
      size_t j   = 1;
      for (size_t r = 0; r < aN.size(); ++r) {
        if (aN[r] < 1e-4 || aN[r] < aS[0] || aN[r] > aS[aS.size() - 1]) {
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
      std::printf("xi = -0.3, k = %s: %-9s synchronous - Newtonian %.1e of its maximum\n",
                  ik == 0 ? "0.01" : "0.1 ",
                  name,
                  d / max);
      assert(d / max < 1e-4);  // <= 2.5e-5 measured
    }
  }
}

template <class E>
void ExpectThrow(const FileContent& fc, const char* fragment) {
  try {
    FileContent copy = fc;
    copy.set("output", "");
    Cosmology cosmo(copy);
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

/* 6. */
void CheckRefusals() {
  FileContent unstable = Sector("0.1");
  ExpectThrow<std::runtime_error>(unstable, "same sign");
  FileContent lambda = Sector("-0.5");
  lambda.set("w_ide", "-1");
  ExpectThrow<std::runtime_error>(lambda, "divide by 1 + w");
  ExpectThrow<std::runtime_error>(Sector("-1.5"), "decayed away");
  FileContent both = Sector("-0.5");
  both.set("Omega_idm_eff", "0.26");
  ExpectThrow<std::invalid_argument>(both, "only enter one of Omega_idm_eff or omega_idm_eff");
  FileContent scf = Sector("-0.5");
  scf.set("Omega_scf", "-1");
  scf.set("Omega_Lambda", "0");
  scf.set("Omega_fld", "0");
  ExpectThrow<std::invalid_argument>(scf, "closes the budget");
  FileContent orphan = Base();
  orphan.set("xi_ide", "-0.5");
  ExpectThrow<std::exception>(orphan, "xi_ide");
}

}  // namespace

int main() {
  CheckClosedForms();
  CheckAttractor();
  CheckBackground();
  CheckType3OmegaM();
  CheckRefusals();
  CheckXiZero();
  CheckGauge();
  return 0;
}
