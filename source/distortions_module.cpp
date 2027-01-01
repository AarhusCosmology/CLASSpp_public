/** @file distortions_module.cpp
 * The sky-averaged spectral distortion of the CMB: the heating history, and the spectrum it
 * leaves today.
 */

#include "distortions_module.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <limits>
#include <numeric>
#include <sstream>

#include "arrays.h"
#include "background_module.h"
#include "energy_deposition.h"
#include "modes_module.h"
#include "primordial_module.h"
#include "thermodynamics_module.h"

namespace {

/** The three shapes, in units of 2 (k T)^3/(h c)^2, at x = h nu/(k T). */
struct Shapes {
  double y;  /**< Compton y distortion */
  double mu; /**< chemical potential, without a change in the number of photons */
  double g;  /**< temperature shift */
};

Shapes ShapesAt(double x) {
  const double g = pow(x, 4) * exp(-x) / pow(-expm1(-x), 2);
  return {g * (x / tanh(x / 2.) - 4.), g * (1. / 2.19229 - 1. / x), g};
}

double Dot(const std::vector<double>& a, const std::vector<double>& b) {
  return std::inner_product(a.begin(), a.end(), b.begin(), 0.);
}

/** The least-squares fit of mu, y and a temperature shift to a spectrum in the channels: mu is made
 *  orthogonal to y, and g to both, and the fit solved backwards. */
class ChannelFit {
 public:
  struct Result {
    double mu;
    double y;
    double g;
  };
  ChannelFit(std::vector<double> y_shape, std::vector<double> mu_shape, std::vector<double> g_shape)
      : y_(std::move(y_shape)), mu_rest_(std::move(mu_shape)), g_rest_(std::move(g_shape)) {
    yy_   = Dot(y_, y_);
    mu_y_ = Dot(mu_rest_, y_) / yy_;
    g_y_  = Dot(g_rest_, y_) / yy_;
    for (size_t i = 0; i < y_.size(); i++) {
      mu_rest_[i] -= mu_y_ * y_[i];
      g_rest_[i]  -= g_y_ * y_[i];
    }
    mumu_ = Dot(mu_rest_, mu_rest_);
    g_mu_ = Dot(g_rest_, mu_rest_) / mumu_;
    for (size_t i = 0; i < y_.size(); i++) {
      g_rest_[i] -= g_mu_ * mu_rest_[i];
    }
    gg_ = Dot(g_rest_, g_rest_);
  }
  Result operator()(const std::vector<double>& spectrum) const {
    const double g  = Dot(spectrum, g_rest_) / gg_;
    const double mu = Dot(spectrum, mu_rest_) / mumu_ - g_mu_ * g;
    return {.mu = mu, .y = Dot(spectrum, y_) / yy_ - mu_y_ * mu - g_y_ * g, .g = g};
  }

 private:
  std::vector<double> y_;
  std::vector<double> mu_rest_;
  std::vector<double> g_rest_;
  double yy_   = 0.;
  double mumu_ = 0.;
  double gg_   = 0.;
  double mu_y_ = 0.;
  double g_y_  = 0.;
  double g_mu_ = 0.;
};

/** The Green's function of the thermalisation (distortions/greens_function.dat). */
struct GreensFunction {
  std::vector<double> lnz; /**< ln(1+z) of the tabulated injections */
  std::vector<double>
      energy; /**< energy in the distortion, of an injection of 1, before the visibility */
  std::vector<double> lnx;
  std::vector<double> table; /**< table[index_x * z_size + index_z] */

  explicit GreensFunction(const std::string& name) {
    std::ifstream file(name);
    class_test_severe(!file.good(), "could not open the Green's function '%s'", name.c_str());

    std::string line;
    while (std::getline(file, line) && line.starts_with('#')) {
    }
    size_t z_size = 0;
    size_t x_size = 0;
    std::istringstream(line) >> z_size >> x_size;
    class_test_severe((z_size < 3) || (x_size < 3),
                      "'%s' does not start with its numbers of redshifts and frequencies",
                      name.c_str());

    lnz.resize(z_size);
    energy.resize(z_size);
    lnx.resize(x_size);
    table.resize(x_size * z_size);
    for (double& value : lnz) {
      file >> value;
      value = log1p(value);
    }
    for (double& value : energy) {
      file >> value;
    }
    for (size_t index_x = 0; index_x < x_size; index_x++) {
      file >> lnx[index_x];
      lnx[index_x] = log(lnx[index_x]);
      for (size_t index_z = 0; index_z < z_size; index_z++) {
        file >> table[index_x * z_size + index_z];
      }
    }
    class_test_severe(file.fail(), "'%s' ends before its last frequency", name.c_str());
  }
};

/** A table of several columns, splined over its lines. */
class SplinedTable {
 public:
  SplinedTable(const std::vector<double>& x, const std::vector<double>& y)
      : x_(x), y_(y), ddy_(y.size()), columns_(y.size() / x.size()), result_(columns_) {
    array_spline_table_lines(x_.data(),
                             static_cast<int>(x_.size()),
                             y_.data(),
                             static_cast<int>(columns_),
                             ddy_.data(),
                             _SPLINE_EST_DERIV_);
  }

  /** All columns at x, valid until the next call. */
  const std::vector<double>& At(double x) {
    /* the ends of the table, where the logarithms of the same number may differ by a rounding */
    x = std::clamp(x, x_.front(), x_.back());
    array_interpolate_spline(x_.data(),
                             static_cast<int>(x_.size()),
                             y_.data(),
                             ddy_.data(),
                             static_cast<int>(columns_),
                             x,
                             &last_index_,
                             result_.data(),
                             static_cast<int>(columns_));
    return result_;
  }

 private:
  const std::vector<double>& x_;
  const std::vector<double>& y_;
  std::vector<double> ddy_;
  size_t columns_;
  std::vector<double> result_;
  int last_index_ = 0;
};

}  // namespace

DistortionsModule::DistortionsModule(InputModulePtr input_module,
                                     BackgroundModulePtr background_module,
                                     ThermodynamicsModulePtr thermodynamics_module,
                                     ModesModulePtr modes_module,
                                     PrimordialModulePtr primordial_module)
    : BaseModule(std::move(input_module)), background_module_(std::move(background_module)),
      thermodynamics_module_(std::move(thermodynamics_module)),
      modes_module_(std::move(modes_module)), primordial_module_(std::move(primordial_module)) {
  if (!psd->has_distortions) {
    if (psd->distortions_verbose > 0) {
      printf("No distortions requested. Distortions module skipped.\n");
    }
    return;
  }
  if (psd->distortions_verbose > 0) {
    printf("Computing spectral distortions\n");
  }

  dlnz_    = (log1p(ppr->sd_z_max) - log1p(ppr->sd_z_min)) / (ppr->sd_z_size - 1);
  heating_ = HeatingHistory(ppr->sd_z_min, false);
  ComputeSpectrum();

  if (psd->distortions_verbose > 0) {
    printf(" -> mu = %.4e, y = %.4e (before recombination)\n", mu_, y_);
  }
}

/**
 * The heat given to the photons at each redshift.
 */
std::vector<DistortionsModule::Heating> DistortionsModule::HeatingHistory(
    double z_min, bool through_recombination) const {
  class_test((z_min <= 0.) || (ppr->sd_z_max <= z_min) || (ppr->sd_z_min >= ppr->sd_z_max),
             "the heat is integrated from sd_z_max = %g down to z = %g",
             ppr->sd_z_max,
             z_min);
  class_test((ppr->sd_z_size < 100) || (ppr->sd_z_size > 1000000),
             "sd_z_size = %d: the heating history needs between 100 and 1e6 redshifts",
             ppr->sd_z_size);

  /* the same steps whatever z_min is */
  const double lnz_max = log1p(ppr->sd_z_max);
  const double dlnz    = dlnz_;
  const int z_size     = 1 + static_cast<int>(lround((lnz_max - log1p(z_min)) / dlnz));

  std::vector<Heating> history(z_size);
  std::vector<double> dissipation(z_size); /* d(1/k_D^2)/dln(1+z), without its sign */
  std::vector<double> loading(z_size, 1.); /* (1+R)^(-1/2), see below */
  std::vector<double> inverse_kD2(z_size);
  std::vector<double> to_photons(z_size); /* share of the baryons' heat that the photons get */
  std::vector<double> scatters(z_size);   /* chance of a photon to scatter within a Hubble time */

  /* in J/m^3, from CLASS's 8 pi G/3 rho in 1/Mpc^2 */
  const double energy_density_unit = 3. * pow(_c_, 4) / (8. * _PI_ * _G_) / pow(_Mpc_over_m_, 2);
  const double fHe = thermodynamics_module_->YHe_ / (_not4_ * (1. - thermodynamics_module_->YHe_));
  std::vector<double> pvecthermo(thermodynamics_module_->th_size_);

  for (int index_z = 0; index_z < z_size; index_z++) {
    Heating& heating = history[index_z];
    const double z   = expm1(lnz_max - index_z * dlnz);
    heating          = {.z = z, .acoustic = 0., .cooling = 0., .exotic = 0., .scattering = 0.};

    const std::vector<double> pvecback = background_module_->GetBackgroundAtZ(z);
    int last_index;
    thermodynamics_module_->thermodynamics_at_z(z,
                                                thermodynamics_module_->inter_normal_,
                                                &last_index,
                                                pvecback.data(),
                                                pvecthermo.data());
    const double H      = pvecback[background_module_->index_bg_H_];
    const double x_e    = pvecthermo[thermodynamics_module_->index_th_xe_];
    const double rho_g  = all_species_.photons().Rho(pvecback.data());
    const double H_SI   = H * _c_ / _Mpc_over_m_;      /* 1/s */
    const double rho_SI = rho_g * energy_density_unit; /* J/m^3 */

    const double dkappa       = pvecthermo[thermodynamics_module_->index_th_dkappa_];
    heating.scattering        = (1. + z) * dkappa / H * ThetaZ(z);
    scatters[index_z]         = -expm1(-(1. + z) * dkappa / H);
    const double compton_rate = 8. / 3. * _sigma_ * rho_SI / (_m_e_ * _c_) * x_e / (1. + fHe + x_e);
    to_photons[index_z]       = compton_rate / (compton_rate + H_SI);

    /* Exotic heat. On the spot: before recombination the photons of a cascade are absorbed in much
       less than a Hubble time, and the integral over earlier injections that thermodynamics
       offers steps by 1 in z, too much here. */
    const double deposited = thermodynamics_module_->thermodynamics_onthespot_energy_injection(z);
    if (deposited > 0.) {
      heating.exotic = deposited * energy_deposition_fractions(pth->chi_type, x_e).heat /
                       (H_SI * rho_SI);
    }

    if (psd->only_exotic) {
      continue;
    }

    /* The baryons cool as (1+z)^2 by themselves, and the photons keep them at 1+z. */
    const double n_H = thermodynamics_module_->n_e_ * pow(1. + z, 3);
    heating.cooling  = -1.5 * _k_B_ * n_H * (1. + fHe + x_e) * pba->T_cmb * (1. + z) / rho_SI;

    /* k_D of the tight-coupling expansion, with shear viscosity, polarisation and heat
       conduction. At z > sd_z_max all is radiation, and 1/k_D^2 goes as (1+z)^-3. */
    const double R       = 0.75 * all_species_.baryons().Rho(pvecback.data()) / rho_g;
    dissipation[index_z] = (1. + z) / (H * dkappa) * (16. / 15. + R * R / (1. + R)) /
                           (6. * (1. + R));
    loading[index_z]     = 1. / sqrt(1. + R);
    inverse_kD2[index_z] = (index_z == 0)
                               ? dissipation[0] / 3.
                               : inverse_kD2[index_z - 1] +
                                     0.5 * dlnz * (dissipation[index_z - 1] + dissipation[index_z]);
  }

  if (through_recombination) {
    /* The baryons get the heat, and give it to the photons as fast as Compton scattering lets them;
       the acoustic waves dissipate while the photons scatter. The end is made smooth, over the
       last e-fold in 1+z, as a function of the temperature like the rest: a step would be at
       different moments in the two gauges. */
    for (int index_z = 0; index_z < z_size; index_z++) {
      const double left         = std::min((z_size - 1 - index_z) * dlnz, 1.);
      const double end          = left * left * (3. - 2. * left);
      history[index_z].exotic  *= end * to_photons[index_z];
      history[index_z].cooling *= end * to_photons[index_z];
      dissipation[index_z]     *= end * scatters[index_z];
    }
  }

  if (psd->only_exotic) {
    return history;
  }

  /* A mode that enters the horizon in radiation domination oscillates with the amplitude
     A = 1/(1 + 4/15 f_nu) of the curvature perturbation, where f_nu is the share of the
     free-streaming radiation then (Chluba, Khatri & Sunyaev, arXiv:1202.0057). The amplitude falls
     as (1+R)^(-1/4) while the baryons get heavier, R = 3 rho_b/(4 rho_g) (Hu & Sugiyama,
     astro-ph/9407093), which class_public leaves out: its y is 8% higher, and its mu 0.4%. */
  const std::vector<double> early = background_module_->GetBackgroundAtZ(ppr->sd_z_max);
  double rho_nu                   = 0.;
  for (const auto& sp : all_species_) {
    rho_nu += sp->FreestreamingRho(early.data());
  }
  const double f_nu      = rho_nu / (early[background_module_->index_bg_Omega_r_] *
                                     early[background_module_->index_bg_rho_crit_]);
  const double amplitude = 1. / (1. + 4. / 15. * f_nu);

  const std::vector<double> power = AcousticPower(inverse_kD2);
  for (int index_z = 0; index_z < z_size; index_z++) {
    history[index_z].acoustic = 4. * amplitude * amplitude * loading[index_z] *
                                dissipation[index_z] * power[index_z];
  }
  return history;
}

std::vector<double> DistortionsModule::AcousticPower(const std::vector<double>& inverse_kD2) const {
  class_test((ppr->k_min_acc_diss <= 0.) || (ppr->k_max_acc_diss <= ppr->k_min_acc_diss),
             "the acoustic waves that dissipate go from k_min_acc_diss = %g to k_max_acc_diss = %g",
             ppr->k_min_acc_diss,
             ppr->k_max_acc_diss);
  class_test((ppr->sd_k_per_decade < 5.) || (ppr->sd_k_per_decade > 1.e5),
             "sd_k_per_decade = %g: the integral over k needs between 5 and 1e5 steps per decade",
             ppr->sd_k_per_decade);

  const double lnk_min = log(ppr->k_min_acc_diss);
  const double lnk_max = log(ppr->k_max_acc_diss);
  const int k_size = static_cast<int>(ceil((lnk_max - lnk_min) / log(10.) * ppr->sd_k_per_decade)) +
                     1;
  const double dlnk = (lnk_max - lnk_min) / (k_size - 1);

  std::vector<double> power(inverse_kD2.size(), 0.);
  for (int index_k = 0; index_k < k_size; index_k++) {
    /* the last point is k_max_acc_diss itself: a table of P(k) ends there */
    const double k = std::min(exp(lnk_min + index_k * dlnk), ppr->k_max_acc_diss);
    double pk;
    primordial_module_->primordial_spectrum_at_k(modes_module_->index_md_scalars_, linear, k, &pk);
    const bool at_end   = (index_k == 0) || (index_k == k_size - 1);
    const double weight = (at_end ? 0.5 : 1.) * dlnk * k * k * pk;
    for (size_t index_z = 0; index_z < power.size(); index_z++) {
      power[index_z] += weight * exp(-2. * k * k * inverse_kD2[index_z]);
    }
  }
  return power;
}

/**
 * The spectrum today: the heat integrated against the Green's function, and the fit of mu, y
 * and g to it.
 */
void DistortionsModule::ComputeSpectrum() {
  const GreensFunction greens(ppr->sd_greens_file);
  const size_t z_size = greens.lnz.size();

  class_test((log1p(ppr->sd_z_min) < greens.lnz.front() - ppr->smallest_allowed_variation) ||
                 (log1p(ppr->sd_z_max) > greens.lnz.back() * (1. + 1.e-6)),
             "the Green's function is tabulated from z = %g to %g, which does not cover "
             "sd_z_min = %g to sd_z_max = %g",
             expm1(greens.lnz.front()),
             expm1(greens.lnz.back()),
             ppr->sd_z_min,
             ppr->sd_z_max);

  /** - the channels, and the Green's function in them */

  const double GHz_per_x = _k_B_ * pba->T_cmb / _h_P_ * 1.e-9;
  const double Jy_per_sr = 2. * pow(_k_B_ * pba->T_cmb, 3) / pow(_h_P_ * _c_, 2) * 1.e26;
  /* 1e-6 of a step keeps nu_max itself whatever the rounding */
  const int nu_size = static_cast<int>(floor((psd->nu_max - psd->nu_min) / psd->nu_delta + 1.e-6)) +
                      1;
  class_test((log(psd->nu_min / GHz_per_x) < greens.lnx.front()) ||
                 (log(psd->nu_max / GHz_per_x) > greens.lnx.back()),
             "the Green's function is tabulated from %g to %g GHz, which does not cover the "
             "channels from %g to %g GHz",
             exp(greens.lnx.front()) * GHz_per_x,
             exp(greens.lnx.back()) * GHz_per_x,
             psd->nu_min,
             psd->nu_max);

  std::vector<double> y_shape(nu_size);
  std::vector<double> mu_shape(nu_size);
  std::vector<double> g_shape(nu_size);
  /* one line per tabulated redshift: the channels, and the energy as the last column */
  const size_t columns = nu_size + 1;
  std::vector<double> in_channels(z_size * columns);
  SplinedTable over_x(greens.lnx, greens.table);
  for (int index_nu = 0; index_nu < nu_size; index_nu++) {
    const double x      = (psd->nu_min + index_nu * psd->nu_delta) / GHz_per_x;
    const Shapes shapes = ShapesAt(x);
    y_shape[index_nu]   = shapes.y;
    mu_shape[index_nu]  = shapes.mu;
    g_shape[index_nu]   = shapes.g;

    const std::vector<double>& at_x = over_x.At(log(x));
    for (size_t index_z = 0; index_z < z_size; index_z++) {
      in_channels[index_z * columns + index_nu] = at_x[index_z];
    }
  }
  for (size_t index_z = 0; index_z < z_size; index_z++) {
    in_channels[index_z * columns + nu_size] = greens.energy[index_z];
  }

  /** - integrate over ln(1+z). The visibility is the part of the heat that double Compton
      scattering has not turned into a higher temperature. z_th = 2e6 makes the table conserve
      energy to 1e-4; its dependence on the cosmology is eq. 5.55 of J. Chluba's PhD thesis
      (2005), which class_public uses too. */

  const double omega_b = pba->Omega0_b * pba->h * pba->h;
  const double z_th =
      2.0e6 * pow((1. - thermodynamics_module_->YHe_ / 2.) / 0.8767 * omega_b / 0.02225, -2. / 5.) *
      pow(pba->T_cmb / 2.726, 1. / 5.);

  std::vector<double> spectrum(nu_size, 0.);
  double thermalised = 0.;
  SplinedTable over_z(greens.lnz, in_channels);
  for (size_t index = 0; index < heating_.size(); index++) {
    const double z      = heating_[index].z;
    const bool at_end   = (index == 0) || (index == heating_.size() - 1);
    const double heat   = (at_end ? 0.5 : 1.) * dlnz_ * heating_[index].Total();
    const double weight = heat * exp(-pow(z / z_th, 2.5));

    const std::vector<double>& at_z = over_z.At(log1p(z));
    for (int index_nu = 0; index_nu < nu_size; index_nu++) {
      spectrum[index_nu] += weight * at_z[index_nu];
    }
    thermalised += heat - weight * at_z[nu_size];
  }

  const auto [mu, y, g_fit] = ChannelFit(y_shape, mu_shape, g_shape)(spectrum);
  mu_                       = mu;
  y_                        = y;
  /* the heat that became temperature: rho goes as T^4 */
  g_ = g_fit + thermalised / 4.;

  channels_.resize(nu_size);
  for (int index_nu = 0; index_nu < nu_size; index_nu++) {
    const double mu_part = mu_ * mu_shape[index_nu];
    const double y_part  = y_ * y_shape[index_nu];
    channels_[index_nu]  = {.nu       = psd->nu_min + index_nu * psd->nu_delta,
                            .mu       = Jy_per_sr * mu_part,
                            .y        = Jy_per_sr * y_part,
                            .g        = Jy_per_sr * g_ * g_shape[index_nu],
                            .residual = Jy_per_sr * (spectrum[index_nu] - mu_part - y_part -
                                                     g_fit * g_shape[index_nu])};
  }
}

std::vector<std::vector<double>> DistortionsModule::AverageAmplitudes(
    const FrequencyHierarchy& hierarchy) const {
  CheckComputed();
  return Amplitudes(hierarchy, heating_);
}

std::vector<std::vector<double>> DistortionsModule::Amplitudes(
    const FrequencyHierarchy& hierarchy, const std::vector<Heating>& history) const {
  const double lnz_max = log1p(history.front().z);
  const int steps      = static_cast<int>(history.size()) - 1;
  /* time runs as -ln(1+z); in between two rows both rates are close to power laws of 1+z, but the
     heat may have any sign */
  auto rates = [&](double t) -> FrequencyHierarchy::Rates {
    const double row    = std::clamp((t + lnz_max) / dlnz_, 0., static_cast<double>(steps));
    const int index     = std::min(static_cast<int>(row), steps - 1);
    const double f      = row - index;
    const Heating& from = history[index];
    const Heating& to   = history[index + 1];
    return {.scattering = pow(from.scattering, 1. - f) * pow(to.scattering, f),
            .heat       = (1. - f) * from.Total() + f * to.Total(),
            .theta_z    = ThetaZ(expm1(-t))};
  };
  return hierarchy.Evolve(-lnz_max, dlnz_, steps, rates);
}

DistortionsModule::Projection DistortionsModule::ProjectOnChannels(
    const FrequencyHierarchy& hierarchy) const {
  CheckComputed();
  const size_t nu_size   = channels_.size();
  const double GHz_per_x = _k_B_ * pba->T_cmb / _h_P_ * 1.e-9;
  std::vector<double> y_shape(nu_size);
  std::vector<double> mu_shape(nu_size);
  std::vector<double> g_shape(nu_size);
  for (size_t index_nu = 0; index_nu < nu_size; index_nu++) {
    const Shapes shapes = ShapesAt(channels_[index_nu].nu / GHz_per_x);
    y_shape[index_nu]   = shapes.y;
    mu_shape[index_nu]  = shapes.mu;
    g_shape[index_nu]   = shapes.g;
  }
  const ChannelFit fit(y_shape, mu_shape, g_shape);

  Projection projection;
  for (int amplitude = 0; amplitude < hierarchy.size(); amplitude++) {
    std::vector<double> one(hierarchy.size(), 0.);
    one[amplitude] = 1.;
    std::vector<double> spectrum(nu_size);
    for (size_t index_nu = 0; index_nu < nu_size; index_nu++) {
      spectrum[index_nu] = hierarchy.Spectrum(one, channels_[index_nu].nu / GHz_per_x);
    }
    const auto [mu, y, g] = fit(spectrum);
    projection.mu.push_back(mu);
    projection.y.push_back(y);
  }
  return projection;
}

DistortionHierarchy::Average DistortionsModule::AverageForAnisotropies(
    const FrequencyHierarchy& hierarchy) const {
  CheckComputed();
  const std::vector<Heating> history = HeatingHistory(ppr->sd_z_min_anisotropies, true);
  DistortionHierarchy::Average average{.lnz_start  = log1p(history.front().z),
                                       .dlnz       = dlnz_,
                                       .theta_0    = ThetaZ(0.),
                                       .amplitudes = Amplitudes(hierarchy, history)};
  const double shift = average.amplitudes.back()[FrequencyHierarchy::index_G];
  for (std::vector<double>& amplitudes : average.amplitudes) {
    amplitudes[FrequencyHierarchy::index_G] -= shift;
  }
  for (const Heating& heating : history) {
    average.heat.push_back(heating.Total());
    const double z            = heating.z;
    const double decay        = thermodynamics_module_->DecayInjection(z);
    const double annihilation = thermodynamics_module_->AnnihilationInjection(z);
    double annihilation_power = 0.;
    double decays_per_efold   = 0.;
    double share_of_decay     = 0.;
    if (decay + annihilation > 0.) {
      share_of_decay = decay / (decay + annihilation);
    }
    /* annihilation goes with the square of the density of the dark matter: the average rate, a
       function of (1+z)^3, tells the power, with halos or other changes in it */
    if (annihilation > 0.) {
      constexpr double kStep = 1e-3;
      auto ln_rate           = [&](double lnz) {
        return log(thermodynamics_module_->AnnihilationInjection(expm1(lnz)));
      };
      annihilation_power = (ln_rate(log1p(z) + kStep) - ln_rate(log1p(z) - kStep)) / (6. * kStep);
    }
    /* decays go with the density, which falls with time as exp(-t/lifetime) */
    if (pth->decay_lifetime > 0.) {
      const double H   = background_module_->GetBackgroundAtZ(z)[background_module_->index_bg_H_];
      decays_per_efold = _Mpc_over_m_ / _c_ / pth->decay_lifetime / H;
    }
    average.heat_time.push_back(heating.exotic * share_of_decay * decays_per_efold);
    average.heat_dark.push_back(heating.exotic *
                                (share_of_decay + (1. - share_of_decay) * annihilation_power));
  }
  if (psd->f_NL != 0.) {
    /* Where a long mode has the curvature zeta, the small waves have 1 + 12/5 f_NL zeta times their
       power. The curvature R of the perturbations module is -zeta: positive in voids. */
    std::vector<Heating> modulated = history;
    for (Heating& heating : modulated) {
      heating.acoustic *= -12. / 5. * psd->f_NL * ppr->curvature_ini;
      heating.cooling   = 0.;
      heating.exotic    = 0.;
      average.heat_curvature.push_back(heating.acoustic);
      average.sound_horizon.push_back(
          background_module_->GetBackgroundAtZ(heating.z)[background_module_->index_bg_rs_]);
    }
    average.amplitudes_curvature = Amplitudes(hierarchy, modulated);
  }
  return average;
}

double DistortionsModule::ThetaZ(double z) const {
  return _k_B_ * pba->T_cmb * (1. + z) / (_m_e_ * _c_ * _c_);
}

void DistortionsModule::CheckComputed() const {
  class_test_severe(!psd->has_distortions,
                    "No spectral distortions computed: add 'Sd' to the field 'output'.");
}

OutputTable DistortionsModule::GetOutputTable() const {
  CheckComputed();
  OutputTable table("spectral distortions");
  table.ReserveRows(channels_.size());
  for (const Channel& channel : channels_) {
    table.Set("nu [GHz]", channel.nu);
    table.Set("DI_tot [Jy/sr]", channel.Total());
    table.Set("DI_mu [Jy/sr]", channel.mu);
    table.Set("DI_y [Jy/sr]", channel.y);
    table.Set("DI_res [Jy/sr]", channel.residual);
    table.Set("DI_g [Jy/sr]", channel.g);
    table.EndRow();
  }
  return table;
}

OutputTable DistortionsModule::GetHeatingOutputTable() const {
  CheckComputed();
  OutputTable table("heating of the photons");
  table.ReserveRows(heating_.size());
  for (const Heating& heating : heating_) {
    table.Set("z", heating.z);
    table.Set("dQ_tot", heating.Total());
    table.Set("dQ_acoustic", heating.acoustic);
    table.Set("dQ_cooling", heating.cooling);
    table.Set("dQ_exotic", heating.exotic);
    table.EndRow();
  }
  return table;
}

const DerivedParameterTable<DistortionsModule>& DistortionsModule::DerivedParameters() {
  using M                                     = DistortionsModule;
  static const DerivedParameterTable<M> table = {
      {"mu_sd",
       [](const M& m) {
         m.CheckComputed();
         return m.mu_;
       }},
      {"y_sd",
       [](const M& m) {
         m.CheckComputed();
         return m.y_;
       }},
      {"g_sd",
       [](const M& m) {
         m.CheckComputed();
         return m.g_;
       }},
  };
  return table;
}
