#pragma once

#include <string>

#include "errors.h"
#include "species_collection.h"

class BackgroundModule;
struct perturb_workspace;
struct precision;

/**
 * A component whose scalar perturbations are those of the parametrised post-Friedmann (PPF)
 * closure (Hu & Sawicki 0708.1190; Fang, Hu & Lewis 0808.3125).
 *
 * PPF does not evolve the component's delta and theta. It evolves one variable, Gamma, and defines
 * the component's density, momentum and pressure perturbations from the Einstein equations, so
 * that the total stress-energy is conserved. Outside the transition scale c_Gamma k_H the
 * component comoves with the rest of the universe; inside it, it is smooth. That holds for any
 * background, including one where w = p/rho crosses -1 or rho crosses zero: the closure reads the
 * component's rho, p and p' only, and never divides by rho.
 *
 * A species is a PPF component by implementing this interface next to BaseSpecies, as the
 * dark-energy fluid with use_ppf = yes (PpfFluid) and the sign-switching Lambda do. It registers
 * one perturbation, Gamma, whose derivative is ppw->Gamma_prime_ppf, and its stress-energy tally
 * holds its background rho and p only. The perturbation module calls ComputePpf once the other
 * species have tallied, and adds the *_ppf fields of the workspace to the totals. PPF is defined
 * relative to the whole universe, so at most one species may be a PPF component.
 *
 * Where Gamma's equation is too stiff for an explicit method (c_Gamma k/aH large, beyond
 * c_gamma_k_H_square_max) the closure takes Gamma's quasi-static value, continuously: see Close.
 *
 * Design: docs/superpowers/specs/2026-12-16-sign-switching-lambda-ppf-design.md
 */
class PpfComponent {
 public:
  virtual ~PpfComponent()                      = default;
  PpfComponent(const PpfComponent&)            = delete;
  PpfComponent& operator=(const PpfComponent&) = delete;
  PpfComponent(PpfComponent&&)                 = delete;
  PpfComponent& operator=(PpfComponent&&)      = delete;

  /** Sets ppw's delta_rho_ppf, rho_plus_p_theta_ppf, delta_p_ppf and Gamma_prime_ppf. On entry
   *  ppw's totals hold every species' tally, this component's background rho + p included. */
  virtual void ComputePpf(double k,
                          double a,
                          double a_prime_over_a,
                          const precision* ppr,
                          const double* y,
                          perturb_workspace* ppw) const = 0;

 protected:
  PpfComponent() = default;

  /** The component's background: rho, p and p' = dp/dtau. */
  struct Background {
    double rho;
    double p;
    double p_prime;
  };

  /** The closure itself, for a component with background `own` and Gamma = `Gamma` in y. `cs2`
   *  scales the transition scale, (c_Gamma k/aH)^2 cs2. */
  static void Close(const Background& own,
                    double Gamma,
                    double cs2,
                    double c_gamma_over_c,
                    double k,
                    double a,
                    double a_prime_over_a,
                    const precision* ppr,
                    const double* y,
                    const BackgroundModule& bgm,
                    perturb_workspace* ppw);
};

/** The PPF component, or nullptr. At most one: a statement about the input (severe). */
inline const PpfComponent* FindPpfComponent(const SpeciesCollection& all_species) {
  const PpfComponent* found = nullptr;
  std::string found_name;
  for (const auto& [name, sp] : all_species) {
    if (const auto* ppf = dynamic_cast<const PpfComponent*>(sp.get())) {
      class_test_severe(found != nullptr,
                        "'%s' and '%s' both use the PPF closure, but at most one species may: PPF "
                        "is defined relative to the rest of the universe (a fluid can drop it with "
                        "use_ppf = no)",
                        found_name.c_str(),
                        name.c_str());
      found      = ppf;
      found_name = name;
    }
  }
  return found;
}
