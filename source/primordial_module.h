#ifndef PRIMORDIAL_MODULE_H
#define PRIMORDIAL_MODULE_H

#include <array>
#include <cmath>

#include "base_module.h"
#include "input_module.h"
#include "perturbations_module.h"

class PrimordialModule : public BaseModule {
 public:
  PrimordialModule(InputModulePtr input_module, PerturbationsModulePtr perturbation_module);
  ~PrimordialModule();

  void primordial_spectrum_at_k(int index_md,
                                enum linear_or_logarithmic mode,
                                double input,
                                double* output) const;
  /** The primordial spectra (primordial_Pk.dat). */
  OutputTable GetOutputTable() const;
  /** The named derived parameters this module answers (see DerivedParameterTable). */
  static const DerivedParameterTable<PrimordialModule>& DerivedParameters();

  std::vector<int>
      ic_size_; /**< for a given mode, ic_size[index_md] = number of initial conditions included in computation */
  std::vector<int>
      ic_ic_size_; /**< number of ordered pairs of (index_ic1, index_ic2); this number is just N(N+1)/2  where N = ic_size[index_md] */
  std::vector<std::vector<bool>>
      is_non_zero_;  /**< is_non_zero[index_md][index_ic1_ic2] set to false if pair
                          (index_ic1, index_ic2) is uncorrelated
                          (ensures more precision and saves time with respect to the option
                          of simply setting P(k)_(index_ic1, index_ic2) to zero) */
  int lnk_size_ = 0; /**< number of ln(k) values */

  /** @name - derived parameters */
  //@{
  double phi_pivot_ = 0.0; /**< in inflationary module, value of
                            phi_pivot (set to 0 for inflation_V,
                            inflation_H; found by code for
                            inflation_V_end) */
  double phi_min_   = 0.0; /**< in inflationary module, value of phi when \f$ k_{min}=aH \f$*/
  double phi_max_   = 0.0; /**< in inflationary module, value of phi when \f$ k_{max}=aH \f$*/
  //@}
  double A_s_     = 0.0;
  double n_s_     = 0.0;
  double alpha_s_ = 0.0;
  double beta_s_  = 0.0;
  double r_       = 0.0;
  double n_t_     = 0.0;
  double alpha_t_ = 0.0;

 private:
  /** Whether inflation is given by its potential V(phi), rather than by H(phi). */
  bool has_potential() const {
    return (ppm->primordial_spec_type == inflation_V) ||
           (ppm->primordial_spec_type == inflation_V_end);
  }
  void primordial_init();
  void primordial_indices();
  void primordial_get_lnk_list(double kmin, double kmax, double k_per_decade);
  void primordial_analytic_spectrum_init();
  void primordial_analytic_spectrum(int index_md, int index_ic1_ic2, double k, double* pk) const;

  /** The inflaton potential and its derivatives with respect to the field. */
  struct InflatonPotential {
    double V;
    double dV;
    double ddV;
  };
  /** H(phi) and its derivatives with respect to the field. */
  struct InflationHubble {
    double H;
    double dH;
    double ddH;
    double dddH;
  };
  /** The background of inflation at one time. */
  struct InflatonState {
    double lna  = 0.; /**< ln a */
    double phi  = 0.; /**< the field, in units of the Planck mass */
    double dphi = 0.; /**< dphi/dlna. Follows from phi with an H(phi), or in slow roll */
  };
  /** What drives the background and the modes there, with ln a as the time. */
  struct InflatonRates {
    double H;
    double dphi;       /**< dphi/dlna */
    double dlndphi;    /**< d ln(dphi/dlna)/dlna */
    double zpp_over_z; /**< z''/z over (aH)^2, for the scalars; z = a dphi/dlna */
    double app_over_a; /**< a''/a over (aH)^2, for the tensors */
  };
  /** The spectra of one wavenumber. */
  struct InflationSpectra {
    double curvature;
    double tensors;
  };
  InflatonPotential primordial_inflation_potential(double phi) const;
  InflationHubble primordial_inflation_hubble(double phi) const;
  InflatonRates primordial_inflation_rates(const InflatonState& state,
                                           bool slow_roll = false) const;
  double aH(const InflatonState& state) const {
    return exp(state.lna) * primordial_inflation_rates(state).H;
  }
  void primordial_inflation_solve_inflation();
  void primordial_inflation_analytic_spectra(InflatonState state);
  void primordial_inflation_spectra(const InflatonState& ini);
  template <std::size_t size, class Derivs, class StopAt, class EachStep>
  double primordial_inflation_integrate(double lna,
                                        integration_direction direction,
                                        const Derivs& derivs,
                                        const StopAt& stop_at,
                                        const EachStep& each_step,
                                        std::array<double, size>& y) const;
  InflationSpectra primordial_inflation_one_k(double k, const InflatonState& ini) const;
  double primordial_inflation_find_attractor(double phi_0, double precision) const;
  InflatonState primordial_inflation_evolve_background(const InflatonState& state,
                                                       target_quantity target,
                                                       double stop,
                                                       bool check_epsilon,
                                                       integration_direction direction) const;
  InflatonPotential primordial_inflation_check_potential(double phi) const;
  InflationHubble primordial_inflation_check_hubble(double phi) const;
  double primordial_inflation_get_epsilon(double phi) const;
  double primordial_inflation_find_phi_pivot() const;
  void primordial_external_spectrum_init();

  PerturbationsModulePtr perturbations_module_;

  /** @name - pre-computed table of primordial spectra, and related quantities */

  //@{
  int md_size_ = 0;         /**< number of modes included in computation */
  std::vector<double> lnk_; /**< list of ln(k) values lnk[index_k] */
  std::vector<std::vector<double>>
      lnpk_; /**< depends on indices index_md, index_ic1, index_ic2, index_k as:
                      lnpk[index_md][index_k*ic_ic_size_[index_md]+index_ic1_ic2]
                      where index_ic1_ic2 labels ordered pairs (index_ic1, index_ic2) (since
                      the primordial spectrum is symmetric in (index_ic1, index_ic2)).
                      - for diagonal elements (index_ic1 = index_ic2) this arrays contains
                      ln[P(k)] where P(k) is positive by construction.
                      - for non-diagonal elements this arrays contains the k-dependent
                      cosine of the correlation angle, namely
                      P(k )_(index_ic1, index_ic2)/sqrt[P(k)_index_ic1 P(k)_index_ic2]
                      This choice is convenient since the sign of the non-diagonal cross-correlation
                      is arbitrary. For fully correlated or anti-correlated initial conditions,
                      this non -diagonal element is independent on k, and equal to +1 or -1.
                   */
  std::vector<std::vector<double>>
      ddlnpk_; /**< second derivative of above array, for spline interpolation. So:
                       - for index_ic1 = index_ic, we spline ln[P(k)] vs. ln(k), which is
                       good since this function is usually smooth.
                       - for non-diagonal coefficients, we spline
                       P(k)_(index_ic1, index_ic2)/sqrt[P(k)_index_ic1 P(k)_index_ic2]
                       vs. ln(k), which is fine since this quantity is often assumed to be
                       constant (e.g for fully correlated/anticorrelated initial conditions)
                       or nearly constant, and with arbitrary sign.
                    */

  //@}

  //@{
  /** @name - parameters describing the case primordial_spec_type = analytic_Pk : amplitudes, tilts, runnings, cross-correlations, ... */
  std::vector<std::vector<double>>
      amplitude_; /**< all amplitudes in matrix form: amplitude[index_md][index_ic1_ic2] */
  std::vector<std::vector<double>>
      tilt_; /**< all tilts in matrix form: tilt[index_md][index_ic1_ic2] */
  std::vector<std::vector<double>>
      running_; /**< all runnings in matrix form: running[index_md][index_ic1_ic2] */
  //@}
};

#endif  //PRIMORDIAL_MODULE_H
