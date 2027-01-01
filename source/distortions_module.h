#ifndef DISTORTIONS_MODULE_H
#define DISTORTIONS_MODULE_H

#include <vector>

#include "base_module.h"
#include "distortion_hierarchy.h"
#include "input_module.h"

/** The sky-averaged spectral distortion of the CMB: how much heat the photons got at each redshift,
 *  and what is left of it in their spectrum today.
 *
 *  The heat is that of class_public v3's distortions module (Nils Schoeneberg and Matteo Lucca,
 *  arXiv:1910.04619): acoustic waves that dissipate, baryons that cool the photons, and dark matter
 *  that decays or annihilates. The spectrum is the integral of the heat against the Green's function
 *  of the thermalisation, tabulated by Jens Chluba with CosmoTherm (arXiv:1304.6120). mu, y and
 *  the temperature shift g are the least-squares fit of their three shapes to this spectrum over
 *  the channels of the spectrometer, as in Chluba & Jeong (arXiv:1306.5751); the residual is what
 *  the fit leaves.
 *
 *  Design: docs/superpowers/specs/2027-01-01-spectral-distortions-design.md */
class DistortionsModule : public BaseModule {
 public:
  DistortionsModule(InputModulePtr input_module,
                    BackgroundModulePtr background_module,
                    ThermodynamicsModulePtr thermodynamics_module,
                    ModesModulePtr modes_module,
                    PrimordialModulePtr primordial_module);

  /** The spectrum (sd.dat): one row per channel, intensities in Jy/sr. */
  OutputTable GetOutputTable() const;
  /** The heating history (sd_heating.dat): d(Q/rho_g)/dln(1+z) of each source. */
  OutputTable GetHeatingOutputTable() const;
  /** The named derived parameters this module answers (see DerivedParameterTable). */
  static const DerivedParameterTable<DistortionsModule>& DerivedParameters();

  /** The average distortion as it evolves, in the basis of the frequency hierarchy: one row of
   *  amplitudes per row of the heating history. An independent calculation of the same
   *  spectrum, and the source of its anisotropies. */
  std::vector<std::vector<double>> AverageAmplitudes(const FrequencyHierarchy& hierarchy) const;

  /** The same as the source of the anisotropies. T_cmb is the temperature today, so the
   *  temperature shift is made to vanish then. */
  DistortionHierarchy::Average AverageForAnisotropies(const FrequencyHierarchy& hierarchy) const;

  /** mu and y, as the fit over the channels finds them, of each amplitude of the hierarchy. */
  struct Projection {
    std::vector<double> mu;
    std::vector<double> y;
  };
  Projection ProjectOnChannels(const FrequencyHierarchy& hierarchy) const;

  double mu_ = 0.; /**< chemical potential */
  double y_  = 0.; /**< Compton y, from before z = sd_z_min only: no reionization, no clusters */
  double g_  = 0.; /**< relative temperature shift Delta T/T since z = sd_z_max; unobservable */

 private:
  /** The heat one redshift gives to the photons, as d(Q/rho_g)/dln(1+z). */
  struct Heating {
    double z;
    double acoustic; /**< dissipation of the acoustic waves */
    double cooling;  /**< adiabatic cooling of the baryons (negative) */
    double exotic;   /**< decaying or annihilating dark matter */
    /** the scattering y per ln(1+z), kappa' theta_z/(a H): how fast photons change frequency */
    double scattering;
    double Total() const {
      return acoustic + cooling + exotic;
    }
  };

  /** The distortion in one channel, in Jy/sr. */
  struct Channel {
    double nu; /**< GHz */
    double mu;
    double y;
    double g;
    double residual;
    /** The distortion, without the temperature shift: T_cmb is measured from the same sky. */
    double Total() const {
      return mu + y + residual;
    }
  };

  void CheckComputed() const;
  /** k T/(m_e c^2) of the photons */
  double ThetaZ(double z) const;
  /** The heat given to the photons from sd_z_max down to z_min. `through_recombination` describes the
   *  time when they no longer scatter all the time, and ends the heat smoothly. */
  std::vector<Heating> HeatingHistory(double z_min, bool through_recombination) const;
  std::vector<std::vector<double>> Amplitudes(const FrequencyHierarchy& hierarchy,
                                              const std::vector<Heating>& history) const;
  /** The integral of k P_R(k) exp(-2 k^2/k_D^2) over k. */
  std::vector<double> AcousticPower(const std::vector<double>& inverse_kD2) const;
  void ComputeSpectrum();

  BackgroundModulePtr background_module_;
  ThermodynamicsModulePtr thermodynamics_module_;
  ModesModulePtr modes_module_;
  PrimordialModulePtr primordial_module_;

  std::vector<Heating> heating_; /**< uniform in ln(1+z), from sd_z_max down to sd_z_min */
  double dlnz_ = 0.;             /**< its step */
  std::vector<Channel> channels_;
};

#endif  //DISTORTIONS_MODULE_H
