// Combinations of inputs that each work alone and used to fail together. Every case compares with
// a run that reaches the same physics by another way, or with a formula.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <initializer_list>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include "constants.h"
#include "cosmology.h"
#include "lensing_module.h"
#include "nonfinite.h"
#include "perturbations_module.h"
#include "primordial_module.h"
#include "spectra_module.h"
#include "thermodynamics_module.h"

namespace {

constexpr int kLmax = 2500;  // the default

using Inputs = std::initializer_list<std::pair<const char*, const char*>>;

FileContent With(Inputs inputs) {
  FileContent fc;
  fc.set("write warnings", "no");
  fc.set("write parameters", "no");
  for (const auto& [name, value] : inputs) {
    fc.set(name, value);
  }
  return fc;
}

/* max |a/b - 1| over l = 2..lmax */
double MaxDeviation(const std::vector<double>& a, const std::vector<double>& b, int lmax) {
  double worst = 0.;
  for (int l = 2; l <= lmax; ++l) {
    worst = std::max(worst, std::fabs(a[l] / b[l] - 1.));
  }
  return worst;
}

/* HMcode's baryonic feedback has to reach the modes beyond the last computed one, which C_L^phiphi
   uses. Their buffers were too short (a heap overflow), and the response stopped at the last mode. */
void CheckFeedbackInLensing() {
  std::vector<std::vector<double>> pp;
  for (const char* solve_to : {"2", "70"}) {
    FileContent fc = With({{"output", "tCl,lCl"},
                           {"lensing", "yes"},
                           {"non_linear", "hmcode"},
                           {"hmcode_version", "2020_baryonic_feedback"},
                           {"log10T_heat_hmcode", "8.3"},
                           {"nonlinear_min_k_max", solve_to}});
    Cosmology cosmology{fc};
    pp.push_back(cosmology.GetSpectraModule()->cl_output(kLmax).at("pp"));
  }
  const double d = MaxDeviation(pp[0], pp[1], kLmax);
  std::printf("HMcode feedback, C_L^phiphi against modes solved to 70/Mpc: %.1e\n", d);
  assert(d < 5e-4);  // 5e-5 measured
}

/* The lensed spectra up to the last computed multipole, or close to it: the grid of l was read
   past its end. */
void CheckLensingMargin() {
  std::vector<std::vector<double>> tt;
  for (const char* margin : {"0", "20", "1000"}) {
    FileContent fc = With({{"output", "tCl,lCl"}, {"lensing", "yes"}, {"delta_l_max", margin}});
    Cosmology cosmology{fc};
    const auto& lensing = cosmology.GetLensingModule();
    assert(lensing->cl_output(0).at("tt").size() == 1);
    tt.push_back(lensing->cl_output(kLmax).at("tt"));
  }
  /* without a margin the lensed spectrum is inaccurate near its end, by construction */
  const double d = std::max(MaxDeviation(tt[0], tt[2], 1500), MaxDeviation(tt[1], tt[2], 1500));
  std::printf("lensed TT to l = 1500 with a margin of 0 or 20 against 1000: %.1e\n", d);
  assert(d < 2e-3);
}

/* Dark radiation without idm_dr: the gauge shift of the absent component was 0/0. */
void CheckDarkRadiationGauge() {
  std::vector<std::vector<double>> tt;
  for (const char* gauge : {"synchronous", "newtonian"}) {
    FileContent fc = With({{"output", "tCl"}, {"N_idr", "0.3"}, {"gauge", gauge}});
    Cosmology cosmology{fc};
    tt.push_back(cosmology.GetSpectraModule()->cl_output(kLmax).at("tt"));
  }
  const double d = MaxDeviation(tt[0], tt[1], kLmax);
  std::printf("N_idr = 0.3, synchronous against Newtonian TT: %.1e\n", d);
  assert(d < 2e-3);  // 5e-4 measured
}

/* The streaming approximation of the interacting dark radiation is for radiation that streams
   freely: a fluid must not notice that it is asked for, and free-streaming radiation must. */
void CheckDarkRadiationStreaming() {
  for (const char* nature : {"fluid", "free_streaming"}) {
    std::vector<std::vector<double>> tt;
    for (const char* approximation : {"0", "1"}) {
      FileContent fc = With({{"output", "tCl"},
                             {"N_idr", "0.3"},
                             {"idr_nature", nature},
                             {"idr_streaming_approximation", approximation}});
      Cosmology cosmology{fc};
      tt.push_back(cosmology.GetSpectraModule()->cl_output(kLmax).at("tt"));
    }
    const double d = MaxDeviation(tt[0], tt[1], kLmax);
    std::printf("idr_nature = %s, TT with and without its streaming approximation: %.1e\n",
                nature,
                d);
    assert((d == 0.) == (std::string(nature) == "fluid"));
    assert(d < 1e-3);
  }
}

/* In the streaming approximation the radiation still belongs to the total density and pressure:
   they drive H_T_Nb' (N-body gauge), where it counts far inside the horizon as well. */
void CheckDarkRadiationInTotals() {
  std::vector<std::vector<double>> h_t;
  std::vector<double> k;
  for (const char* approximation : {"0", "1"}) {
    FileContent fc = With({{"output", "dTk"},
                           {"P_k_max_1/Mpc", "0.3"},
                           {"extra metric transfer functions", "yes"},
                           {"N_ur", "0"},
                           {"N_idr", "3.044"},
                           {"tol_perturb_integration", "1e-6"},
                           {"idr_streaming_approximation", approximation}});
    Cosmology cosmology{fc};
    const auto& pert   = cosmology.GetPerturbationsModule();
    const int md       = pert->index_md_scalars_;
    const int k_size   = pert->k_size_[md];
    const auto& source = pert->sources_[md][pert->index_tp_H_T_Nb_prime_];
    k                  = std::vector<double>(pert->k_[md].begin(), pert->k_[md].begin() + k_size);
    h_t.emplace_back(source.end() - k_size, source.end());  // today
  }
  double product = 0.;
  double square  = 0.;
  for (size_t i = 0; i < k.size(); ++i) {
    if (k[i] > 0.015) {
      product += h_t[0][i] * h_t[1][i];
      square  += h_t[0][i] * h_t[0][i];
    }
  }
  std::printf("H_T_Nb' with the streaming approximation, relative to without: %.3f\n",
              product / square);
  assert(std::fabs(product / square - 1.) < 0.05);  // 0.6 without its density and pressure
}

/* The approximation waits until the radiation has stopped scattering off itself, too. With a
   self-interaction that lasts until today it must never start. */
void CheckDarkRadiationSelfInteraction() {
  for (const char* b_idr : {"0", "1e17"}) {
    std::vector<std::vector<double>> tt;
    for (const char* approximation : {"0", "1"}) {
      FileContent fc = With({{"output", "tCl"},
                             {"N_idr", "0.3"},
                             {"omega_idm_dr", "0.02"},
                             {"a_idm_dr", "1"},
                             {"nindex_idm_dr", "2"},
                             {"b_idr", b_idr},
                             {"idr_streaming_approximation", approximation}});
      Cosmology cosmology{fc};
      tt.push_back(cosmology.GetSpectraModule()->cl_output(kLmax).at("tt"));
    }
    const double d = MaxDeviation(tt[0], tt[1], kLmax);
    std::printf("b_idr = %s, TT with and without the streaming approximation: %.1e\n", b_idr, d);
    assert((d == 0.) == (std::string(b_idr) != "0"));
    assert(d < 1e-3);
  }
}

/* Radiation that scatters off itself at any rate far above the expansion is a perfect fluid. The rate
   is capped: uncapped, ndf15 could not take a first step for the larger one. */
void CheckStrongDarkRadiationSelfInteraction() {
  std::vector<std::vector<double>> tt;
  for (const char* b_idr : {"0", "1e20", "1e25"}) {
    const bool fluid = std::string(b_idr) == "0";
    FileContent fc   = With({{"output", "tCl"},
                             {"N_idr", "0.3"},
                             {"omega_idm_dr", "0.02"},
                             {"a_idm_dr", "1"},
                             {"nindex_idm_dr", "2"},
                             {"b_idr", b_idr},
                             {"tol_perturb_integration", "1e-5"},
                             {"idr_nature", fluid ? "fluid" : "free_streaming"}});
    Cosmology cosmology{fc};
    tt.push_back(cosmology.GetSpectraModule()->cl_output(kLmax).at("tt"));
  }
  const double d = std::max(MaxDeviation(tt[1], tt[0], kLmax), MaxDeviation(tt[2], tt[0], kLmax));
  std::printf("b_idr = 1e20 and 1e25 against a fluid, TT: %.1e\n", d);
  assert(d < 2e-4);
}

/* A dark-radiation fluid has no multipoles above l = 1, so l_max_idr = 1 is allowed and only
   changes the rounding. The list of its coupling coefficients is then empty. */
void CheckDarkRadiationFluidLmax() {
  std::vector<std::vector<double>> tt;
  for (const char* l_max : {"1", "5"}) {
    FileContent fc = With({{"output", "tCl"},
                           {"N_idr", "0.3"},
                           {"omega_idm_dr", "0.02"},
                           {"a_idm_dr", "1000"},
                           {"nindex_idm_dr", "4"},
                           {"idr_nature", "fluid"},
                           {"l_max_idr", l_max}});
    Cosmology cosmology{fc};
    tt.push_back(cosmology.GetSpectraModule()->cl_output(kLmax).at("tt"));
  }
  const double d = MaxDeviation(tt[0], tt[1], kLmax);
  std::printf("idr_nature = fluid, l_max_idr = 1 against 5, TT: %.1e\n", d);
  assert(d < 1e-3);  // 6e-5 measured, 0 without fast-math
}

/* reio_half_tanh from an optical depth: the history started above z_reio, where the half tanh is
   negative, and the run never came back. */
void CheckHalfTanhFromTau() {
  FileContent fc_tau = With(
      {{"output", ""}, {"reio_parametrization", "reio_half_tanh"}, {"tau_reio", "0.0544"}});
  Cosmology from_tau{fc_tau};
  const double z   = from_tau.GetThermodynamicsModule()->z_reionization_;
  FileContent fc_z = With({{"output", ""},
                           {"reio_parametrization", "reio_half_tanh"},
                           {"z_reio", std::to_string(z).c_str()}});
  Cosmology from_z{fc_z};
  const double tau = from_z.GetThermodynamicsModule()->tau_reionization_;
  std::printf("reio_half_tanh: tau_reio = 0.0544 gives z_reio = %.4f, which gives %.6f\n", z, tau);
  assert(std::fabs(tau / 0.0544 - 1.) < 1e-3);
}

/* Inflation still going on at phi_end, stopped there by hand: the pivot has to lie N_star e-folds
   before phi_end. With V = V_0 + V_1 phi slow roll puts it at phi = -N |V_1| / (8 pi V_0), and
   A_s = 128 pi/3 V^3/V'^2, which depends on N through V there. */
void CheckInflationStoppedByHand() {
  const double V0 = 1e-12;
  const double V1 = -9e-14;
  for (const char* efolds : {"40", "60"}) {
    FileContent fc = With({{"output", "tCl"},
                           {"modes", "s,t"},
                           {"P_k_ini type", "inflation_V_end"},
                           {"full_potential", "polynomial"},
                           {"phi_end", "0"},
                           {"Vparam0", "1e-12"},
                           {"Vparam1", "-9e-14"},
                           {"Vparam2", "0"},
                           {"Vparam3", "0"},
                           {"Vparam4", "0"},
                           {"N_star", efolds}});
    Cosmology cosmology{fc};
    const double V   = V0 + V1 * (std::stod(efolds) * V1 / (8. * _PI_ * V0));
    const double A_s = 128. * _PI_ / 3. * V * V * V / (V1 * V1);
    const double got = cosmology.GetPrimordialModule()->A_s_;
    std::printf("inflation_V_end, N = %s: A_s = %.5e, slow roll %.5e\n", efolds, got, A_s);
    assert(std::fabs(got / A_s - 1.) < 3e-3);  // 5e-4 measured at N = 60, 3% between the two N
  }
}

/* Quadratic inflation from its one parameter: Vparam0 and Vparam1 are 0 when they are not given, not
   the defaults of another potential (n_s was 0.9575 for 0.9634, #586). In slow roll 1 - n_s = 2/N and
   r = 8/N with N counted to phi = 0. */
void CheckInflationFromOneParameter() {
  FileContent one = With({{"output", "tCl"},
                          {"modes", "s,t"},
                          {"P_k_ini type", "inflation_V_end"},
                          {"full_potential", "polynomial"},
                          {"phi_end", "0"},
                          {"Vparam2", "1.64e-12"},
                          {"N_star", "55"}});
  FileContent all = one;
  for (const char* name : {"Vparam0", "Vparam1", "Vparam3", "Vparam4"}) {
    all.set(name, "0");
  }
  Cosmology from_one{one};
  Cosmology from_all{all};
  const auto& a = *from_one.GetPrimordialModule();
  const auto& b = *from_all.GetPrimordialModule();
  std::printf("quadratic inflation: n_s = %.5f, r = %.5f; with zeros given %.5f, %.5f\n",
              a.n_s_,
              a.r_,
              b.n_s_,
              b.r_);
  assert(a.n_s_ == b.n_s_ && a.r_ == b.r_);
  assert(std::fabs((1. - a.n_s_) * 55. / 2. - 1.) < 0.02);
}

/* In a closed universe the first point of the sum over wavenumbers has a weight of its own, which
   depends on the first k of the mode. Vectors and tensors took that of the scalars beside them. */
void CheckClosedModes() {
  for (const char* mode : {"v", "t"}) {
    const bool vectors = std::string(mode) == "v";
    std::vector<std::vector<double>> tt;
    for (const bool with_scalars : {false, true}) {
      FileContent fc = With({{"output", "tCl"},
                             {"modes", mode},
                             {"Omega_k", "-0.2"},
                             {vectors ? "l_max_vectors" : "l_max_tensors", "300"}});
      if (with_scalars) {
        fc.set("modes", std::string("s,") + mode);
      }
      Cosmology cosmology{fc};
      const auto& pt     = cosmology.GetPerturbationsModule();
      const int index_md = vectors ? pt->index_md_vectors_ : pt->index_md_tensors_;
      tt.push_back(cosmology.GetSpectraModule()->cl_output(300, index_md).at("tt"));
    }
    /* the end of the range is less exact; r scales the tensors that have scalars beside them */
    const double ratio = tt[1][50] / tt[0][50];
    double d           = 0.;
    for (int l = 2; l <= 100; ++l) {
      d = std::max(d, std::fabs(tt[1][l] / tt[0][l] / ratio - 1.));
    }
    std::printf("Omega_k = -0.2, mode %s: TT alone and beside scalars: %.1e\n", mode, d);
    assert(d < 1e-6);  // 3e-2 to 5e-2 at l = 2 with the scalars' k
  }
}

/* Modes that stop at different k share one list of q: vectors to l = 200 beside tensors to l = 500
   were refused, since the list was compared with the k of the first mode alone. */
void CheckVectorsBesideTensors() {
  std::vector<std::vector<double>> tt;
  for (const char* modes : {"v", "v,t"}) {
    FileContent fc = With({{"output", "tCl"}, {"modes", modes}, {"l_max_vectors", "200"}});
    Cosmology cosmology{fc};
    tt.push_back(cosmology.GetSpectraModule()
                     ->cl_output(200, cosmology.GetPerturbationsModule()->index_md_vectors_)
                     .at("tt"));
  }
  const double d = MaxDeviation(tt[0], tt[1], 150);
  std::printf("vector TT alone and beside tensors: %.1e\n", d);
  assert(d < 1e-4);  // 5e-6 measured
}

/* The densities in the N-body gauge do not depend on the gauge the run was made in, and neither does
   delta_scf of the k_output_values files, which is given in the Newtonian gauge. The shift to the
   N-body gauge lacked its 1/k^2 for every species, and the scalar field had both shifts wrong. */
void CheckGaugeOfTheOutput() {
  std::vector<std::vector<OutputTable>> nbody;
  std::vector<double> newtonian;
  for (const char* gauge : {"synchronous", "newtonian"}) {
    FileContent fc = With({{"output", "dTk,vTk"},
                           {"gauge", gauge},
                           {"Omega_scf", "0.1"},
                           {"scf_parameters", "10, 0, 0, 0"},
                           {"Nbody gauge transfer functions", "yes"},
                           {"z_pk", "20"},
                           {"k_output_values", "0.001"},
                           {"P_k_max_1/Mpc", "0.1"},
                           {"tol_perturb_integration", "1e-7"}});
    Cosmology cosmology{fc};
    const auto& pt = cosmology.GetPerturbationsModule();
    nbody.push_back(pt->GetTransferTables(file_format::class_format, 20.));
    const auto tables        = pt->GetPerturbationTables(pt->index_md_scalars_);
    const OutputColumn a     = tables.at(0).column("a");
    const OutputColumn delta = tables.at(0).column("delta_scf");
    size_t r                 = 0;
    while (a[r] < 0.05) {
      ++r;
    }
    const double f = (0.05 - a[r - 1]) / (a[r] - a[r - 1]);
    newtonian.push_back(delta[r - 1] + f * (delta[r] - delta[r - 1]));
  }
  for (const char* name : {"d_b", "d_cdm", "d_g", "d_scf"}) {
    const OutputColumn s = nbody[0].at(0).column(name);
    const OutputColumn n = nbody[1].at(0).column(name);
    double difference    = 0.;
    double largest       = 0.;
    for (size_t r = 0; r < s.size(); ++r) {
      difference = std::max(difference, std::fabs(s[r] - n[r]));
      largest    = std::max(largest, std::fabs(s[r]));
    }
    std::printf("%-5s in the N-body gauge, synchronous - Newtonian run: %.1e of its maximum\n",
                name,
                difference / largest);
    assert(difference < 5e-3 * largest);  // 1.2e-3 measured for d_scf, 8e-4 for d_g
  }
  std::printf("delta_scf in the Newtonian gauge at a = 0.05: %.6e and %.6e\n",
              newtonian[0],
              newtonian[1]);
  assert(std::fabs(newtonian[0] / newtonian[1] - 1.) < 1e-3);
}

}  // namespace

/* H_T_Nb' and gamma are gauge invariant. Both gauges took the comoving density from phi alone. The
   integrated phi of Newtonian gauge meets the Poisson equation only as well as the streaming
   approximations do, and the phi of synchronous gauge lacks the radiation that streams freely. Well
   inside the horizon these errors, times c_a^2, are not small against the signal, which is the
   pressure of the radiation: 15 times the signal today in Newtonian gauge, and 4% at z = 100 in
   synchronous gauge. */
void CheckNbodyMetricGauge() {
  std::vector<std::vector<OutputTable>> tables;
  for (const char* gauge : {"synchronous", "newtonian"}) {
    FileContent fc = With({{"output", "dTk"},
                           {"P_k_max_1/Mpc", "1"},
                           {"extra metric transfer functions", "yes"},
                           {"Nbody gauge transfer functions", "yes"},
                           {"z_max_pk", "100"},
                           {"gauge", gauge}});
    Cosmology cosmology{fc};
    const auto& pert = cosmology.GetPerturbationsModule();
    tables.push_back({pert->GetTransferTables(file_format::class_format, 0.).at(0),
                      pert->GetTransferTables(file_format::class_format, 100.).at(0)});
  }
  struct Band {
    int table;
    double k_min;
    double k_max;
    double tolerance;
  };
  /* 2 to 10 times what was measured */
  for (const Band& band : {Band{0, 0., 0.01, 0.03},
                           Band{0, 0.01, 0.1, 2e-3},
                           Band{0, 0.1, 2., 2e-3},
                           Band{1, 0., 0.01, 1e-3},
                           Band{1, 0.3, 2., 5e-3}}) {
    const OutputTable& s = tables[0][band.table];
    const OutputTable& n = tables[1][band.table];
    const OutputColumn k = s.column("k (h/Mpc)");
    for (const char* name : {"H_T_Nb_prime", "k2gamma_Nb"}) {
      const OutputColumn xs = s.column(name);
      const OutputColumn xn = n.column(name);
      double error          = 0.;
      double square         = 0.;
      for (size_t i = 0; i < k.size(); ++i) {
        if (k[i] >= band.k_min && k[i] < band.k_max) {
          error  += std::pow(xn[i] - xs[i], 2);
          square += std::pow(xs[i], 2);
        }
      }
      const double d = std::sqrt(error / square);
      std::printf("%s in the two gauges, z = %d, k = %g to %g h/Mpc: %.1e\n",
                  name,
                  100 * band.table,
                  band.k_min,
                  band.k_max,
                  d);
      assert(d < band.tolerance);
    }
  }
}

/* hyper_phi_min_abs = 0 neglects no part of the Bessel functions. Today itself is a time of the
   sources, and the radial functions of polarisation and tensors divide by sin(chi) = 0 there: every
   multipole was NaN in a curved universe. */
void CheckNoBesselCut() {
  for (const char* Omega_k : {"-0.01", "0", "0.01"}) {
    for (const char* modes : {"s", "t"}) {
      std::vector<std::map<std::string, std::vector<double>>> cl;
      for (const char* phi_min : {"1e-8", "0"}) {
        FileContent fc = With({{"output", "tCl,pCl"},
                               {"modes", modes},
                               {(modes[0] == 's') ? "l_max_scalars" : "l_max_tensors", "100"},
                               {"Omega_k", Omega_k},
                               {"hyper_phi_min_abs", phi_min}});
        Cosmology cosmology{fc};
        cl.push_back(cosmology.GetSpectraModule()->cl_output(100));
      }
      for (const char* spectrum : {"tt", "ee"}) {
        const double d = MaxDeviation(cl[0].at(spectrum), cl[1].at(spectrum), 100);
        std::printf("Omega_k = %s, modes = %s: %s without a cut of the Bessel functions, %.1e\n",
                    Omega_k,
                    modes,
                    spectrum,
                    d);
        for (int l = 2; l <= 100; ++l) {  // MaxDeviation skips NaN
          assert(!IsNonFinite(cl[0].at(spectrum)[l]) && !IsNonFinite(cl[1].at(spectrum)[l]));
        }
        assert(d < 1e-4);
      }
    }
  }
}

int main() {
  CheckFeedbackInLensing();
  CheckLensingMargin();
  CheckDarkRadiationGauge();
  CheckDarkRadiationStreaming();
  CheckDarkRadiationInTotals();
  CheckDarkRadiationSelfInteraction();
  CheckStrongDarkRadiationSelfInteraction();
  CheckDarkRadiationFluidLmax();
  CheckHalfTanhFromTau();
  CheckInflationStoppedByHand();
  CheckInflationFromOneParameter();
  CheckClosedModes();
  CheckVectorsBesideTensors();
  CheckGaugeOfTheOutput();
  CheckNbodyMetricGauge();
  CheckNoBesselCut();
  std::printf("input_combinations_test passed\n");
  return 0;
}
