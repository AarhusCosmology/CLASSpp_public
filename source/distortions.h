/** @file distortions.h Input parameters of the spectral distortions, read by InputModule. */

#ifndef __DISTORTIONS__
#define __DISTORTIONS__

/** Which distortions to compute, and in which channels. */
struct distortions {
  bool has_distortions = false; /**< 'Sd' in the field 'output' */

  /** Leave out the heating of LambdaCDM (acoustic dissipation and the adiabatic cooling of the
   *  baryons), and keep that of decaying and annihilating dark matter. No primordial spectrum is
   *  needed then. */
  bool only_exotic = false;

  /** @name - the channels of the spectrometer: nu_min, nu_min + nu_delta, ..., up to nu_max
   *  (GHz). mu and y are fits over these channels. The default is PIXIE. */
  //@{
  double nu_min   = 30.;
  double nu_max   = 1005.;
  double nu_delta = 15.;
  //@}

  /** Also compute the anisotropies of the distortion, in the perturbations module. */
  bool anisotropies = false;

  short distortions_verbose = 0;
};

#endif
