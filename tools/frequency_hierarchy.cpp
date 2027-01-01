/** @file frequency_hierarchy.cpp The distortion of the photon spectrum as a vector of amplitudes. */

#include "frequency_hierarchy.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <numeric>
#include <sstream>

#include "constants.h"
#include "dense_lu.h"
#include "errors.h"

FrequencyHierarchy::FrequencyHierarchy(const std::string& file_name) {
  std::ifstream file(file_name);
  class_test_severe(!file.good(), "could not open the frequency hierarchy '%s'", file_name.c_str());
  std::string line;
  while (std::getline(file, line) && line.starts_with('#')) {
  }
  std::istringstream(line) >> size_;
  class_test_severe(size_ < 4, "'%s' does not start with the size of the basis", file_name.c_str());

  file >> beta_;
  energy_.resize(size_);
  compton_.resize(size_ * size_);
  boost_.resize(size_ * size_);
  for (std::vector<double>* numbers : {&energy_, &compton_, &boost_}) {
    for (double& number : *numbers) {
      file >> number;
    }
  }
  class_test_severe(file.fail(), "'%s' ends before its last matrix", file_name.c_str());
  double left_over;
  class_test_severe(static_cast<bool>(file >> left_over),
                    "'%s' has more numbers than a basis of size %d needs",
                    file_name.c_str(),
                    size_);
}

double FrequencyHierarchy::Energy(const std::vector<double>& amplitudes) const {
  return std::inner_product(energy_.begin(), energy_.end(), amplitudes.begin(), 0.);
}

double FrequencyHierarchy::Spectrum(const std::vector<double>& amplitudes, double x) const {
  /* f = x^3 F(x) for each basis function F. With n = 1/(e^x - 1), F is a polynomial in x and n.
     The boosts need derivatives of high order, so take them from the series in e^-x:
     n = sum_m e^{-m x}, and -x d/dx acts on (m x)^j e^{-m x}, where it gives
     -j (m x)^j + (m x)^(j+1). The 4000 terms reach m x = 120 for x >= 0.03. */
  class_test_severe(x < 0.03, "the spectrum is computed for x = h nu/kT >= 0.03, not %g", x);
  const int boosts = size_ + 1; /* n boosted up to N + 3 times */
  std::vector<double> boosted(boosts + 1, 0.);
  std::vector<double> coefficients(boosts + 2);
  for (int m = 1; m <= 4000; m++) {
    const double u    = m * x;
    const double tail = exp(-u);
    std::ranges::fill(coefficients, 0.);
    coefficients[0] = 1.;
    for (int k = 0; k <= boosts; k++) {
      double polynomial = 0.;
      for (int j = k; j >= 0; j--) {
        polynomial = polynomial * u + coefficients[j];
      }
      boosted[k] += polynomial * tail;
      for (int j = k + 1; j >= 1; j--) {
        coefficients[j] = coefficients[j - 1] - j * coefficients[j];
      }
      coefficients[0] = 0.;
    }
    if (u > 120.) {
      break;
    }
  }
  /* G = O n, Y = O (O - 3) n, and Y_k = (O/4)^k Y */
  const double G   = boosted[1];
  double spectrum  = amplitudes[index_G] * G + amplitudes[index_M()] * G * (1. / beta_ - 1. / x);
  double quarter_k = 1.;
  for (int k = 0; k < size_ - 2; k++) {
    spectrum  += amplitudes[index_Y + k] * quarter_k * (boosted[k + 2] - 3. * boosted[k + 1]);
    quarter_k *= 0.25;
  }
  return x * x * x * spectrum;
}

std::vector<double> FrequencyHierarchy::Thermalisation(double theta_z) const {
  /* x_c: below it double Compton scattering replaces photons faster than Compton scattering moves
     them away (arXiv:2602.14963, section 4), with I_4 = 4 pi^4/15. gamma_N is that of
     arXiv:1312.6030; what M loses goes to G. */
  const double fine_structure = 7.2973525643e-3;
  const double x_c = sqrt(4. * fine_structure / (3. * _PI_) * 4. * pow(_PI_, 4) / 15. * theta_z);
  const double gamma_N = 0.7769;

  std::vector<double> matrix                  = compton_;
  const int M                                 = index_M();
  matrix[index_G * size_ + M]                += gamma_N * x_c * energy_[M] / energy_[index_G];
  matrix[static_cast<size_t>(M) * size_ + M] -= gamma_N * x_c;
  return matrix;
}

std::vector<std::vector<double>> FrequencyHierarchy::Evolve(
    double t_0, double dt, int steps, const std::function<Rates(double)>& rates) const {
  /* A linear system with eigenvalues down to (-240 +- 260 i) per unit of dy_sc: the
     two-stage diagonally implicit Runge-Kutta method of order 2, which is L-stable. */
  const double gamma = 1. - 1. / _SQRT2_;
  std::vector<std::vector<double>> history(steps + 1, std::vector<double>(size_, 0.));
  DenseLu<double> lu(size_);
  std::vector<double> slopes[2];

  for (int step = 0; step < steps; step++) {
    const std::vector<double>& now = history[step];
    std::vector<double>& next      = history[step + 1];
    next                           = now;
    for (int stage = 0; stage < 2; stage++) {
      const double c    = (stage == 0) ? gamma : 1.;
      const Rates at    = rates(t_0 + (step + c) * dt);
      const auto matrix = Thermalisation(at.theta_z);
      std::vector<double> start(now);
      if (stage == 1) {
        for (int i = 0; i < size_; i++) {
          start[i] += dt * (1. - gamma) * slopes[0][i];
        }
      }
      /* (1 - gamma dt A) slope = A start + heat: the heat goes into Y, which carries 4 y */
      std::vector<double>& slope = slopes[stage];
      slope.assign(size_, 0.);
      for (int i = 0; i < size_; i++) {
        for (int j = 0; j < size_; j++) {
          const double a  = at.scattering * matrix[i * size_ + j];
          slope[i]       += a * start[j];
          lu(i, j)        = ((i == j) ? 1. : 0.) - gamma * dt * a;
        }
      }
      slope[index_Y] += at.heat / energy_[index_Y];
      class_test(!lu.Factorise(), "the thermalisation matrix is singular");
      lu.Solve(slope.data());
      const double weight = (stage == 0) ? 1. - gamma : gamma;
      for (int i = 0; i < size_; i++) {
        next[i] += dt * weight * slope[i];
      }
    }
  }
  return history;
}
