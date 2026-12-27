#include "quadrature.h"

#include <array>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <exception>
#include <vector>

namespace {

constexpr std::array<double, 16> kFermiDiracPowerMoments = {
    6.931471805599453094172321e-1,
    8.224670334241132182362076e-1,
    1.803085354739391428099607,
    5.682196976983475505459019,
    2.333087449072582334245572e1,
    1.182661309556922124918127e2,
    7.146675503444378035227065e2,
    5.021014329337345412105538e3,
    4.024316207687752693655701e4,
    3.625314565172607857391608e5,
    3.627047810325762864638089e6,
    3.990712756635035863264820e7,
    4.789434217892724115449366e8,
    6.226642012479158901428670e9,
    8.717563672678887863206590e10,
    1.307654444554356358920468e12,
};

void fermi_dirac_distribution(double q, double* f0) {
  *f0 = 1. / (std::exp(q) + 1.);
}

void check_power_moments(const std::vector<double>& x, const std::vector<double>& w) {
  for (int power = 0; power < static_cast<int>(kFermiDiracPowerMoments.size()); ++power) {
    double integral = 0.;
    for (size_t i = 0; i < x.size(); ++i) {
      integral += w[i] * std::pow(x[i], power);
    }
    const double reference = kFermiDiracPowerMoments[power];
    assert(std::abs(integral - reference) / reference < 2.e-10);
  }
}

void test_fermi_dirac_rule() {
  for (const int N : {8, 17, 40}) {
    const auto [x, w] = GaussFermiDirac(N);
    for (int i = 0; i < N; ++i) {
      assert(x[i] > 0.);
      assert(w[i] > 0.);
      if (i > 0) {
        assert(x[i - 1] < x[i]);
      }
    }
    check_power_moments(x, w);
  }
}

/** Nodes 1, 10, 20, 30 and 40 of the 40-point rule and their weights, from the Chebyshev algorithm
 *  on the exact moments k! eta(k+1) in 400 digits. The weights span sixty decades. */
void test_fermi_dirac_reference() {
  struct Reference {
    int index;
    double x;
    double w;
  };
  constexpr std::array<Reference, 5> kReference = {{
      {0, 0.0376589835130351515, 0.047375765795052520942},
      {9, 5.902782957037931818, 0.0033129012893551086808},
      {19, 25.107388893901659019, 3.3534680349760046047e-11},
      {29, 62.134509869584933097, 5.1313355438366175781e-27},
      {39, 142.31419623048175787, 2.6096933508879710795e-61},
  }};
  const auto [x, w]                             = GaussFermiDirac(40);
  for (const Reference& reference : kReference) {
    assert(std::abs(x[reference.index] / reference.x - 1.) < 1.e-12);
    assert(std::abs(w[reference.index] / reference.w - 1.) < 2.e-11);
  }
}

double power_sum(const QuadratureRule& rule, int power) {
  double sum = 0.;
  for (size_t i = 0; i < rule.x.size(); ++i) {
    sum += rule.w[i] * std::pow(rule.x[i], power);
  }
  return sum;
}

/** n nodes integrate powers up to 2n - 1 exactly. */
void test_classical_rules() {
  for (const int n : {1, 4, 5}) {
    const QuadratureRule legendre = GaussLegendre(n, 1.e-15);
    const QuadratureRule laguerre = GaussLaguerre(n, 3., false);
    for (int power = 0; power < 2 * n; ++power) {
      const double exact = (power % 2 == 0) ? 2. / (power + 1.) : 0.;
      assert(std::abs(power_sum(legendre, power) - exact) < 1.e-14);
      assert(std::abs(power_sum(laguerre, power) / std::tgamma(power + 4.) - 1.) < 1.e-12);
    }
  }
}

/** Every quadrature_strategy with given nodes, on the number density of a distribution. */
void test_manual_rules() {
  const auto density = [](const QuadratureRule& rule, const auto& f0) {
    double sum = 0.;
    for (size_t i = 0; i < rule.x.size(); ++i) {
      sum += rule.w[i] * rule.x[i] * rule.x[i] * f0(rule.x[i]);
    }
    return sum;
  };
  const auto fermi_dirac = [](double q) { return 1. / (std::exp(q) + 1.); };
  const double exact     = kFermiDiracPowerMoments[2];
  const GBQuadParams none;
  const auto error = [&](quadrature_method method, int n) {
    return std::abs(density(ManualRule(method, n, 30., none), fermi_dirac) / exact - 1.);
  };
  assert(error(qm_Laguerre, 30) < 1.e-5);
  assert(error(qm_trapz_indefinite, 1000) < 1.e-5);
  assert(error(qm_trapz, 1000) < 1.e-5);
  assert(error(qm_FermiDirac, 8) < 1.e-12);

  /* q e^(-q/2), a grey body of alpha = 2 up to its factor 1 / (1 + e^(-q/2)). */
  const GBQuadParams grey_body{true, 2., 0.5};
  const double sum = density(ManualRule(qm_GB_Laguerre, 3, 0., grey_body),
                             [](double q) { return q * std::exp(-0.5 * q); });
  assert(std::abs(sum / 96. - 1.) < 1.e-12);

  /* The grid of the trapezoid stops at qmax, with half a step there. */
  const QuadratureRule trapezoid = ManualRule(qm_trapz, 4, 2., none);
  assert(trapezoid.x == (std::vector<double>{0.5, 1., 1.5, 2.}));
  assert(trapezoid.w == (std::vector<double>{0.5, 0.5, 0.5, 0.25}));

  for (const quadrature_method method : {qm_auto, qm_PSD, qm_GB_Laguerre}) {
    bool refused = false;
    try {
      ManualRule(method, 4, 2., none);
    }
    catch (const std::exception&) {
      refused = true;
    }
    assert(refused);
  }
}

constexpr double kZeta3 = 1.2020569031595942;
constexpr double kZeta5 = 1.0369277551433699;
constexpr double kPi    = 3.14159265358979323846;

double relative(double value, double reference) {
  return std::abs(value / reference - 1.);
}

/** sum w q^power over a rule. */
double moment(const PsdRule& rule, double power) {
  double sum = 0.;
  for (size_t i = 0; i < rule.q.size(); ++i) {
    sum += rule.w[i] * std::pow(rule.q[i], power);
  }
  return sum;
}

/** The sum of the metric drivers, sum w q^2 eps dlnf0/dlnq, over what conservation of energy and
 *  momentum makes it: - sum w q^2 (3 eps + q^2/eps), with the integrals from an accurate rule. */
double driver_error(const PsdRule& rule, const PsdRule& accurate, double M) {
  double sum       = 0.;
  double reference = 0.;
  for (size_t i = 0; i < rule.q.size(); ++i) {
    const double q  = rule.q[i];
    sum            += rule.w[i] * q * q * std::sqrt(q * q + M * M) * rule.dlnf0_dlnq[i];
  }
  for (size_t i = 0; i < accurate.q.size(); ++i) {
    const double q       = accurate.q[i];
    const double energy  = std::sqrt(q * q + M * M);
    reference           -= accurate.w[i] * q * q * (3. * energy + q * q / energy);
  }
  return relative(sum, reference);
}

/** The Bose-Einstein distribution smeared over a lognormal distribution of temperatures, eq. (27)
 *  of arXiv:2610.40275. The integral of q^(2+n) f0 is exp(n^2 sigma^2/2) times the thermal one. */
double smeared_bose_einstein(double q, double sigma) {
  constexpr int kSteps = 400;
  const double h       = 16. * sigma / kSteps;
  double sum           = 0.;
  for (int i = 0; i <= kSteps; ++i) {
    const double y = -8. * sigma + i * h;
    sum += std::exp(-0.5 * y * y / (sigma * sigma) - 3. * y) / std::expm1(q * std::exp(-y));
  }
  return sum * h / (std::sqrt(2. * kPi) * sigma);
}

/** f0 = q^(a-3) e^-q, whose integrals of q^2 f0 q^p are Gamma(a + p); a = 2 is the infrared limit of
 *  Bose-Einstein. */
void test_exactness() {
  for (const double a : {1.5, 2., 5.}) {
    const auto f0 = [a](double q, double* f) { *f = std::pow(q, a - 3.) * std::exp(-q); };
    PsdQuadrature quadrature(f0);
    const PsdRule accurate = quadrature.FixedRule(40);
    for (const double power : {0., 0.5, 1., 2., 3.}) {
      assert(relative(moment(accurate, 2. + power), std::tgamma(a + power)) < 1.e-10);
    }
    /* t = ln(1 + sqrt(q/<q>)) and <q> = a here. N nodes integrate t^k exactly up to k = 2N - 1,
       and against d ln f0/d ln q, by parts, up to k = N - 1. */
    constexpr int N    = 6;
    const PsdRule rule = quadrature.FixedRule(N);
    const auto sums = [a](const PsdRule& r, int k, double* plain, double* drivers, double* parts) {
      *plain = *drivers = *parts = 0.;
      for (size_t i = 0; i < r.q.size(); ++i) {
        const double root   = std::sqrt(r.q[i] / a);
        const double t      = std::log1p(root);
        const double slope  = 0.5 * root / (1. + root);
        const double share  = r.w[i] * r.q[i] * r.q[i];
        *plain             += share * std::pow(t, k);
        *drivers           += share * std::pow(t, k) * r.dlnf0_dlnq[i];
        *parts             -= share * (3. * std::pow(t, k) + k * std::pow(t, k - 1) * slope);
      }
    };
    for (int k = 0; k < 2 * N; ++k) {
      double plain[2];
      double drivers[2];
      double parts[2];
      sums(rule, k, &plain[0], &drivers[0], &parts[0]);
      sums(accurate, k, &plain[1], &drivers[1], &parts[1]);
      assert(relative(plain[0], plain[1]) < 1.e-10);
      if (k < N) {
        assert(relative(drivers[0], parts[1]) < 1.e-10);
      }
    }
  }
}

/** For a smooth distribution the projected derivative is the derivative, where the particles are. */
void test_smooth_derivative() {
  PsdQuadrature quadrature(fermi_dirac_distribution);
  const PsdRule rule = quadrature.FixedRule(20);
  for (size_t i = 0; i < rule.q.size(); ++i) {
    if (rule.q[i] > 0.5 && rule.q[i] < 20.) {
      assert(relative(rule.dlnf0_dlnq[i], -rule.q[i] / (1. + std::exp(-rule.q[i]))) < 1.e-4);
    }
  }
}

void test_adaptive_thermal() {
  PsdQuadrature quadrature(fermi_dirac_distribution);
  const PsdRule loose = quadrature.AdaptiveRule(3.4e-3, PsdQuadrature::Use::Perturbations);
  const PsdRule fine  = quadrature.AdaptiveRule(1.e-8, PsdQuadrature::Use::Background);
  assert(loose.q.size() <= 4);
  assert(fine.q.size() <= 20);
  assert(relative(moment(loose, 3.), 7. * std::pow(kPi, 4) / 120.) < 3.4e-3);
  assert(relative(moment(fine, 2.), 1.5 * kZeta3) < 1.e-8);
  assert(relative(moment(fine, 3.), 7. * std::pow(kPi, 4) / 120.) < 1.e-8);

  /* The grid does not depend on the normalisation of f0. */
  const auto scaled = [](double q, double* f) { *f = 1.e12 / (std::exp(q) + 1.); };
  PsdQuadrature scaled_quadrature(scaled);
  const PsdRule same = scaled_quadrature.AdaptiveRule(3.4e-3, PsdQuadrature::Use::Perturbations);
  assert(same.q.size() == loose.q.size());
  for (size_t i = 0; i < same.q.size(); ++i) {
    assert(relative(same.q[i], loose.q[i]) < 1.e-10);
  }
}

/** What the perturbations need beyond the density: the response of particles that cluster below a
 *  momentum scale, and free streaming. Three nodes for Fermi-Dirac pass every other test, and P(k) of
 *  warm dark matter is then 3e-2 off; without the clustering sum, seven do for the wide one. */
void test_response() {
  const auto wide = [](double q, double* f) { *f = smeared_bose_einstein(q, 1.5); };
  for (const QuadratureFunction f0 :
       {QuadratureFunction(fermi_dirac_distribution), QuadratureFunction(wide)}) {
    PsdQuadrature quadrature(f0);
    const PsdRule accurate = quadrature.FixedRule(60);
    const double number    = moment(accurate, 2.);
    const double mean      = moment(accurate, 3.) / number;
    const auto drivers     = [](const PsdRule& rule, const auto& g) {
      double sum = 0.;
      for (size_t i = 0; i < rule.q.size(); ++i) {
        sum += rule.w[i] * rule.q[i] * rule.q[i] * rule.dlnf0_dlnq[i] * g(rule.q[i]);
      }
      return sum;
    };
    for (const double rtol : {3.4e-3, 1.e-4, 1.e-6}) {
      const PsdRule rule = quadrature.AdaptiveRule(rtol, PsdQuadrature::Use::Perturbations);
      for (const double scale : {0.03, 0.1, 0.3, 1., 3.}) {
        const auto g = [=](double q) { return 1. / (1. + std::pow(q / (scale * mean), 2)); };
        assert(std::abs(drivers(rule, g) - drivers(accurate, g)) < 1.1 * rtol * 3. * number);
      }
      const auto g = [=](double q) { return std::exp(-std::pow(q / mean, 2) / 6.); };
      assert(std::abs(drivers(rule, g) - drivers(accurate, g)) < 1.1 * rtol * 3. * number);
    }
  }
}

/** One grid for both uses is at least as fine as either. */
void test_both_uses() {
  PsdQuadrature quadrature(fermi_dirac_distribution);
  for (const double rtol : {1.e-3, 7.5e-4, 5.e-5, 1.e-7}) {
    const size_t both = quadrature.AdaptiveRule(rtol, PsdQuadrature::Use::Both).q.size();
    assert(both >= quadrature.AdaptiveRule(rtol, PsdQuadrature::Use::Background).q.size());
    assert(both >= quadrature.AdaptiveRule(rtol, PsdQuadrature::Use::Perturbations).q.size());
  }
}

/** The adaptive grid took 260 nodes for the background and 155 for the perturbations here. */
void test_smeared_bose_einstein() {
  constexpr double kSigma = 1.5;
  const auto f0           = [](double q, double* f) { *f = smeared_bose_einstein(q, kSigma); };
  PsdQuadrature quadrature(f0);
  const PsdRule background  = quadrature.AdaptiveRule(1.e-5, PsdQuadrature::Use::Background);
  const PsdRule synchronous = quadrature.AdaptiveRule(3.4e-3, PsdQuadrature::Use::Perturbations);
  assert(background.q.size() <= 24);
  assert(synchronous.q.size() <= 14);
  /* The tolerance of a reference run is within reach too. */
  assert(quadrature.AdaptiveRule(1.e-8, PsdQuadrature::Use::Perturbations).q.size() <= 80);
  const double s2 = kSigma * kSigma;
  assert(relative(moment(background, 2.), 2. * kZeta3) < 1.e-9);
  assert(relative(moment(background, 3.), std::exp(0.5 * s2) * std::pow(kPi, 4) / 15.) < 1.e-5);
  assert(relative(moment(background, 4.), std::exp(2. * s2) * 24. * kZeta5) < 1.e-4);
}

/** A narrow decay peak on a thermal distribution, and a distribution with a sharp edge: the
 *  driver sum with d ln f0/d ln q taken at the nodes is wrong by a factor of ten and by half. */
void test_structure() {
  const auto peak = [](double q, double* f) {
    *f = 1. / (std::exp(q) + 1.) + 0.5 * std::exp(-0.5 * std::pow((q - 8.) / 0.05, 2));
  };
  const auto edge = [](double q, double* f) { *f = q < 10. ? std::pow(q, -1.5) : 0.; };
  for (const QuadratureFunction f0 : {QuadratureFunction(peak), QuadratureFunction(edge)}) {
    PsdQuadrature quadrature(f0);
    const PsdRule accurate = quadrature.FixedRule(40);
    const PsdRule rule     = quadrature.AdaptiveRule(3.4e-3, PsdQuadrature::Use::Perturbations);
    assert(rule.q.size() <= 14);
    for (const double M : {0., 1., 10., 1000.}) {
      assert(driver_error(rule, accurate, M) < 3.4e-3);
    }
  }
  PsdQuadrature quadrature(edge);
  assert(relative(moment(quadrature.FixedRule(8), 2.), std::pow(10., 1.5) / 1.5) < 1.e-9);
}

/** A line a thousandth of its momentum wide, which the first panels may catch only by its wing: found,
 *  or refused as zero, in bounded work. It took over 2e7 evaluations to nowhere at q0 = 3.1. */
void test_narrow_line() {
  for (const double q0 : {3., 3.05, 3.1, 3.15, 3.2, 3.25}) {
    long evaluations = 0;
    const auto line  = [&](double q, double* f) {
      ++evaluations;
      *f = std::exp(-0.5 * std::pow((q / q0 - 1.) / 1.e-3, 2));
    };
    PsdQuadrature quadrature(line);
    const PsdRule rule = quadrature.AdaptiveRule(1.e-5, PsdQuadrature::Use::Background);
    assert(evaluations < 100000);
    assert(relative(moment(rule, 2.),
                    std::sqrt(2. * kPi) * 1.e-3 * std::pow(q0, 3) * (1. + 1.e-6)) < 1.e-8);
  }
}

/** The points are refined for the polynomials of a rule with many nodes. On those of a rule with few,
 *  the driver sum was off by 1e13 at 250 nodes, and an edge needs the finest. */
void test_many_nodes() {
  const auto edge = [](double q, double* f) { *f = q < 10. ? std::pow(q, -1.5) : 0.; };
  PsdQuadrature thermal(fermi_dirac_distribution);
  PsdQuadrature sharp(edge);
  const PsdRule accurate = thermal.FixedRule(40);
  assert(driver_error(thermal.FixedRule(250), accurate, 1.) < 1.e-12);
  assert(driver_error(sharp.FixedRule(150), sharp.FixedRule(60), 1.) < 1.e-10);
}

/** Two lines: two nodes are the distribution, and a rule of more does not exist. */
void test_fewer_points_than_nodes() {
  OrthogonalPolynomials polynomials({1., 3.}, {2., 1.});
  assert(polynomials.Extend(5) == 2);
  std::vector<double> t;
  std::vector<double> mu;
  polynomials.GaussRule(2, t, mu);
  assert(relative(t[0], 1.) < 1.e-13 && relative(t[1], 3.) < 1.e-13);
  assert(relative(mu[0], 2.) < 1.e-13 && relative(mu[1], 1.) < 1.e-13);
}

template <typename F>
void check_refused(const F& f0) {
  bool refused = false;
  try {
    const PsdQuadrature quadrature(f0);
  }
  catch (const std::exception&) {
    refused = true;
  }
  assert(refused);
}

/** Zero, without a finite pressure, and negative. */
void test_refusals() {
  check_refused([](double /*q*/, double* f) { *f = 0.; });
  check_refused([](double q, double* f) { *f = 1. / (1. + q * q * q * q); });
  check_refused([](double q, double* f) { *f = (1. - 0.5 * q) * std::exp(-q); });
}

}  // namespace

int main() {
  test_fermi_dirac_rule();
  test_fermi_dirac_reference();
  test_classical_rules();
  test_manual_rules();
  test_exactness();
  test_smooth_derivative();
  test_adaptive_thermal();
  test_smeared_bose_einstein();
  test_response();
  test_both_uses();
  test_structure();
  test_narrow_line();
  test_many_nodes();
  test_fewer_points_than_nodes();
  test_refusals();
  std::printf("Quadrature tests passed\n");
  return 0;
}
