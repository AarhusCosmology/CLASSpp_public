#ifndef CLASS_FREQUENCY_HIERARCHY_H
#define CLASS_FREQUENCY_HIERARCHY_H

#include <functional>
#include <string>
#include <vector>

/** The frequency hierarchy of Chluba, Kite & Ravenni (arXiv:2210.09327), in the form of
 *  arXiv:2602.14963: the distortion of the photon spectrum as a vector of amplitudes in the basis
 *
 *    G (a temperature shift), Y_0 = Y (Compton y), Y_k = (-x d/dx / 4)^k Y for k = 1 .. N, and M
 *    (a chemical potential),
 *
 *  so that repeated Compton scattering, which moves photons in frequency, is a matrix. Time is the
 *  scattering y: dy_sc = kappa' theta_z dtau, with theta_z = k T_z/(m_e c^2).
 *
 *  The matrices are numbers, read from distortions/frequency_hierarchy.dat
 *  (scripts/make_frequency_hierarchy.py).
 *
 *  Design: docs/superpowers/specs/2027-01-01-distortion-anisotropies-design.md */
class FrequencyHierarchy {
 public:
  explicit FrequencyHierarchy(const std::string& file_name);

  /** Number of amplitudes. G is the first, Y the second and M the last. */
  int size() const {
    return size_;
  }
  static constexpr int index_G = 0;
  static constexpr int index_Y = 1;
  int index_M() const {
    return size_ - 1;
  }

  /** The energy of a distortion, relative to that of the blackbody. */
  double Energy(const std::vector<double>& amplitudes) const;

  /** The amplitudes as a spectrum, in units of 2 (k T)^3/(h c)^2, at x = h nu/(k T) >= 0.03. */
  double Spectrum(const std::vector<double>& amplitudes, double x) const;

  /** The thermalisation matrix M_T, row-major: Compton scattering, and the photons that double
   *  Compton scattering makes, which turn M into G. */
  std::vector<double> Thermalisation(double theta_z) const;
  /** The matrix M_B of the boost -x d/dx, row-major. */
  const std::vector<double>& Boost() const {
    return boost_;
  }

  /** What drives the average distortion at one time, per unit of the integration variable. */
  struct Rates {
    double scattering; /**< dy_sc: how much Compton scattering */
    double heat;       /**< dQ/rho_g: how much energy */
    double theta_z;
  };
  /** The amplitudes at t_0, t_0 + dt, ..., t_0 + steps dt, one row per time, from no distortion
   *  at t_0. `rates` is asked for at any time in between. */
  std::vector<std::vector<double>> Evolve(double t_0,
                                          double dt,
                                          int steps,
                                          const std::function<Rates(double)>& rates) const;

 private:
  int size_    = 0;
  double beta_ = 0.; /**< of M = G (1/beta - 1/x) */
  std::vector<double> energy_;
  std::vector<double> compton_;
  std::vector<double> boost_;
};

#endif
