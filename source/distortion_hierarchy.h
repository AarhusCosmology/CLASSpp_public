#ifndef CLASS_DISTORTION_HIERARCHY_H
#define CLASS_DISTORTION_HIERARCHY_H

#include <array>
#include <vector>

#include "frequency_hierarchy.h"

/** The anisotropies of the spectral distortion for one wavenumber: a Boltzmann hierarchy for each
 *  amplitude of the frequency hierarchy (arXiv:2210.15308, 2602.14963).
 *
 *  The distortions are too small to act on anything, so they follow from what the photons, the
 *  baryons and the metric do (Driver). Thomson scattering and streaming treat all amplitudes
 *  alike, and only the monopole mixes them. An implicit step therefore costs the solution of two
 *  tridiagonal systems and of one of the size of the frequency hierarchy. The method is L-stable,
 *  so tight coupling needs no approximation.
 *
 *  Design: docs/superpowers/specs/2027-01-01-distortion-anisotropies-design.md */
class DistortionHierarchy {
 public:
  /** The largest k dtau of a step, and so the largest useful one between two drivers. Theta_0,
   *  evolved with the distortions, then follows the photons' to 1e-4 through recombination. */
  static constexpr double kMaxPhase = 0.3;
  /** The largest step relative to the conformal time. */
  static constexpr double kMaxGrowth = 0.05;

  /** The average distortion at times uniform in ln(1+z), from early to late. */
  struct Average {
    double lnz_start = 0.; /**< ln(1+z) of the first row */
    double dlnz      = 0.; /**< step down in ln(1+z) */
    double theta_0   = 0.; /**< k T_cmb/(m_e c^2) today */
    std::vector<std::vector<double>> amplitudes;
    /** dQ/rho_g per ln(1+z). Locally the heat is taken to be a function of the temperature and of
     *  the density of the dark matter that decays or annihilates, and the time on its clock, which the
     *  gauges agree on. */
    std::vector<double> heat;
    std::vector<double> heat_dark; /**< d(heat)/d(ln rho_dark) at fixed temperature and time */
    std::vector<double> heat_time; /**< -1/H d(heat)/dt at fixed temperature and density */
    /** @name - primordial non-Gaussianity, where small waves are stronger in some places; or empty */
    //@{
    /** d(heat) outside the sound horizon, for the initial curvature of the perturbations */
    std::vector<double> heat_curvature;
    std::vector<double> sound_horizon; /**< comoving, in Mpc */
    /** the distortion that heat_curvature makes by itself: that of a patch outside the horizon */
    std::vector<std::vector<double>> amplitudes_curvature;
    //@}
  };

  /** All that the distortions respond to, at one time and for one wavenumber. */
  struct Driver {
    double tau;               /**< conformal time */
    double lnz;               /**< ln(1+z) */
    double aH;                /**< a'/a */
    double dkappa;            /**< Thomson scattering rate kappa' */
    double ionisation;        /**< dln x_e/dln(1+z) */
    double theta_0;           /**< delta_g/4 */
    double delta_b;           /**< baryon density */
    double theta_b;           /**< baryon velocity divergence */
    double metric_continuity; /**< h'/2, or -3 phi' */
    double metric_euler;      /**< 0, or k^2 psi */
    double metric_shear;      /**< k^2 alpha, or 0 */
    double expansion;         /**< dln H/dln(1+z) */
    double delta_dark;        /**< density of the dark matter that decays or annihilates */
    double time_dark;         /**< how far its clock is ahead, in conformal time: theta_cdm/k^2 */
  };

  /** The multipoles the line of sight needs, a vector of amplitudes each. */
  struct Multipoles {
    std::vector<double> monopole;
    std::vector<double> dipole;
    std::vector<double>
        polarisation; /**< the source of polarisation, P = (Theta_2 + E_0 + E_2)/2 */
    /** The sources of j_l, of its first derivative, and of the combination for l = 2, as those
     *  of CLASS's temperature (T0, T1, T2), without their factor e^-kappa and less FinalResponse()
     *  times the sources of the temperature. What is left vanishes long after the heat. */
    std::array<std::vector<double>, 3> remainder;
  };

  /** How the average spectrum responds to a shift in temperature once the heat is over: b0. */
  std::vector<double> FinalResponse() const;

  /** l_max for the intensity and the polarisation, and the curvature K. */
  DistortionHierarchy(FrequencyHierarchy basis, Average average, int l_max, double K = 0.);

  const FrequencyHierarchy& basis() const {
    return basis_;
  }

  /** The distortions at the time of each driver. A step spans up to drivers_per_step of them, as far
   *  as k and the expansion allow, or several steps lead from one to the next. Starts on the
   *  solution outside the horizon; theta_1 = theta_g/(3k) is the photons' dipole then. */
  std::vector<Multipoles> Evolve(double k,
                                 double theta_1,
                                 const std::vector<Driver>& drivers,
                                 int drivers_per_step = 1) const;

 private:
  /** What the average does to one amplitude, at one time. */
  struct Response {
    double boosted;       /**< b0 = e_G + M_B y0 */
    double thermal;       /**< M_T y0: to more scattering, per unit of the scattering y */
    double thermal_shift; /**< to a higher temperature, per unit of the scattering y */
    double dipole;        /**< (1 - M_B) M_T y0: to the velocity */
  };
  /** Heat over rho_g per ln(1+z). */
  struct Heat {
    double average       = 0.;
    double slope         = 0.; /**< d(average)/dln(1+z) */
    double dark          = 0.; /**< Average::heat_dark */
    double time          = 0.; /**< Average::heat_time */
    double curvature     = 0.; /**< Average::heat_curvature */
    double sound_horizon = 0.; /**< Average::sound_horizon */
  };
  /** What the average, the metric, the heat and the velocity of the baryons add to l = 0, 1 and 2 of
   *  each amplitude per conformal time, apart from Thomson scattering. */
  std::array<std::vector<double>, 3> Gains(double k,
                                           double s_2,
                                           const Driver& at,
                                           const std::vector<Response>& response,
                                           const Heat& average_heat) const;
  /** The responses of all amplitudes at ln(1+z), and the average heat. */
  Heat Interpolate(double lnz, std::vector<Response>& response) const;

  FrequencyHierarchy basis_;
  Average average_;
  int size_;
  int l_max_;
  double K_;
  double per_heat_ = 0.;            /**< amplitude of Y per dQ/rho_g */
  std::vector<double> heat_dipole_; /**< (1 - M_B) e_Y */
  std::vector<Response> table_;     /**< [row][amplitude] */
};

#endif
