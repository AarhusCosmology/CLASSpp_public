/** @file decay_cascade.cpp Command-line driver for DecayCascade (tools/decay_harness.h):
 *  Hannestad & Madsen's three-level cascade nu_tau -> nu_mu + phi, nu_mu -> nu_e + phi
 *  through the MeV era, outside CLASS (issue #389, step 3).
 *
 *  Arguments are key=value pairs, every one optional:
 *
 *      decay_cascade [m_tau=2] [m_mu=0.5] [m_e=0.005] [m_phi=0.005]
 *                    [tau_tau=0.2] [tau_mu=1] [T_start=5] [T_end=0.01]
 *                    [samples=2.3,1] [samples_Tgamma=2.3,1.1,0.5] [spectra=1]
 *                    [n_eff_spectator=0] [inverse_decays=1] [quantum_statistics=1]
 *                    [balanced_gather=1] [gather_floor=1e-10] [emission_gauss=2]
 *                    [tau_n=48] [mu_n=112] [e_n=128] [phi_n=160]
 *                    [tau_q_min=1e-2] [mu_q_min=1e-3] [e_q_min=1e-4] [phi_q_min=1e-5]
 *                    [tau_q_max=30] [mu_q_max=0] [e_q_max=0] [phi_q_max=0] [rtol=1e-6]
 *
 *  Masses and temperatures in MeV, lifetimes in s. `samples` are T_nu values and
 *  `samples_Tgamma` real photon temperatures (converted through the plasma's entropy,
 *  DecayNetwork::TnuAtTgamma) at which to print the state in addition to T_end.
 *
 *  Output on stdout: one block per sample, blank-line separated. Each block starts
 *  with `#` lines: T_nu, T_gamma, t, the bare numbers N_s = Sum q^2 dq f per dof, and
 *  n_s / n_gamma with the real T_gamma. Unless spectra=0, one row per bin follows,
 *
 *      <species> q f q^2 f
 *
 *  with q = p/T_nu and species one of tau, mu, e, phi. The conservation diagnostics and
 *  the integrator's counters follow on stderr.
 */

#include <cstdio>
#include <exception>
#include <string>
#include <vector>

#include "common.h"
#include "decay_harness.h"
#include "parser.h"

namespace {

constexpr double kZeta3 = 1.2020569031595942;

}  // namespace

int main(int argc, char** argv) {
  try {
    FileContent args;
    for (int i = 1; i < argc; ++i) {
      std::string key;
      std::string value;
      if (!FileContent::parse_line(argv[i], key, value)) {
        std::fprintf(stderr, "decay_cascade: argument '%s' is not key=value\n", argv[i]);
        return 2;
      }
      args.set(key, value);
    }

    DecayCascade::Config c;
    const auto flag = [&args](const char* key, bool fallback) {
      return args.get_or<int>(key, fallback ? 1 : 0) != 0;
    };
    c.m_tau_mev                 = args.get_or("m_tau", c.m_tau_mev);
    c.m_mu_mev                  = args.get_or("m_mu", c.m_mu_mev);
    c.m_e_mev                   = args.get_or("m_e", c.m_e_mev);
    c.m_phi_mev                 = args.get_or("m_phi", c.m_phi_mev);
    c.tau_tau_s                 = args.get_or("tau_tau", c.tau_tau_s);
    c.tau_mu_s                  = args.get_or("tau_mu", c.tau_mu_s);
    c.T_start_mev               = args.get_or("T_start", c.T_start_mev);
    c.T_end_mev                 = args.get_or("T_end", c.T_end_mev);
    c.n_eff_spectator           = args.get_or("n_eff_spectator", c.n_eff_spectator);
    c.tau_q_min                 = args.get_or("tau_q_min", c.tau_q_min);
    c.tau_q_max                 = args.get_or("tau_q_max", c.tau_q_max);
    c.mu_q_min                  = args.get_or("mu_q_min", c.mu_q_min);
    c.mu_q_max                  = args.get_or("mu_q_max", c.mu_q_max);
    c.e_q_min                   = args.get_or("e_q_min", c.e_q_min);
    c.e_q_max                   = args.get_or("e_q_max", c.e_q_max);
    c.phi_q_min                 = args.get_or("phi_q_min", c.phi_q_min);
    c.phi_q_max                 = args.get_or("phi_q_max", c.phi_q_max);
    c.rtol                      = args.get_or("rtol", c.rtol);
    c.kernel.gather_floor       = args.get_or("gather_floor", c.kernel.gather_floor);
    c.tau_n                     = args.get_or("tau_n", c.tau_n);
    c.mu_n                      = args.get_or("mu_n", c.mu_n);
    c.e_n                       = args.get_or("e_n", c.e_n);
    c.phi_n                     = args.get_or("phi_n", c.phi_n);
    c.kernel.emission_gauss     = args.get_or("emission_gauss", c.kernel.emission_gauss);
    c.mu_thermal                = flag("mu_thermal", c.mu_thermal);
    c.e_thermal                 = flag("e_thermal", c.e_thermal);
    c.kernel.inverse_decays     = flag("inverse_decays", c.kernel.inverse_decays);
    c.kernel.quantum_statistics = flag("quantum_statistics", c.kernel.quantum_statistics);
    c.kernel.balanced_gather    = flag("balanced_gather", c.kernel.balanced_gather);
    c.kernel.lumped_loss        = flag("lumped_loss", c.kernel.lumped_loss);
    const bool spectra          = flag("spectra", true);
    std::vector<double> samples = args.get_or("samples", std::vector<double>());
    const auto samples_tg       = args.get_or("samples_Tgamma", std::vector<double>());
    // An unread key is a typo, and a typo silently runs the default.
    const auto unread = args.unread_parameters();
    if (!unread.empty()) {
      std::fprintf(stderr, "decay_cascade: unknown argument '%s'\n", unread.front().c_str());
      return 2;
    }

    DecayCascade h(c);
    for (double Tg : samples_tg) {
      samples.push_back(h.TnuAtTgamma(Tg));
    }
    const char* names[DecayCascade::kNumSpecies] = {"tau", "mu", "e", "phi"};
    const double g[DecayCascade::kNumSpecies]    = {2., 2., 2., 1.};
    h.Run(samples, [&](const DecayCascade::Snapshot& s) {
      const double* f[DecayCascade::kNumSpecies] = {s.f_tau, s.f_mu, s.f_e, s.f_phi};
      std::printf("# T_nu = %.10g MeV\n# T_gamma = %.10g MeV\n# t = %.10g s\n# W = %.10g\n",
                  s.T_nu,
                  s.T_gamma,
                  s.t,
                  s.W);
      // n_s = g_s/(2 pi^2) T_nu^3 N_s and n_gamma = 2 zeta(3)/pi^2 T_gamma^3.
      const double r3 = (s.T_nu / s.T_gamma) * (s.T_nu / s.T_gamma) * (s.T_nu / s.T_gamma);
      for (int k = 0; k < DecayCascade::kNumSpecies; ++k) {
        const double N = h.BareNumber(k, f[k]);
        std::printf("# N_%s = %.12g\n# E_%s = %.12g\n# n_over_ngamma_%s = %.10g\n",
                    names[k],
                    N,
                    names[k],
                    h.BareEnergy(k, f[k], s.T_nu),
                    names[k],
                    g[k] * N * r3 / (4. * kZeta3));
      }
      if (spectra) {
        for (int k = 0; k < DecayCascade::kNumSpecies; ++k) {
          const auto& q = h.q(k);
          for (size_t j = 0; j < q.size(); ++j) {
            std::printf("%s %.10e %.10e %.10e\n", names[k], q[j], f[k][j], q[j] * q[j] * f[k][j]);
          }
        }
      }
      std::printf("\n\n");
    });
    const auto& d = h.diagnostics();
    std::fprintf(stderr,
                 "decay_cascade: fermion number drift %.3e, phi-leg drift %.3e, energy defect "
                 "%.3e; N_phi,end = %.6f (4 N_tau,0 + 2 N_mu,0 = %.6f); %lld steps (%lld "
                 "rejected), %lld right-hand sides, %lld Jacobians, %lld LU\n",
                 d.fermion_number_defect,
                 d.phi_number_defect,
                 d.energy_defect,
                 d.N_end[DecayCascade::kPhi],
                 4. * d.N_ini[DecayCascade::kTau] + 2. * d.N_ini[DecayCascade::kMu],
                 d.stats.steps_accepted,
                 d.stats.steps_rejected,
                 d.stats.derivs_evaluations,
                 d.stats.jacobians,
                 d.stats.lu_decompositions);
  }
  catch (const std::exception& e) {
    std::fprintf(stderr, "decay_cascade: %s\n", e.what());
    return 1;
  }
  return 0;
}
