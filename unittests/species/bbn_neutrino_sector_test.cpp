// The Standard-Model neutrinos of the density matrices as species of the background
// (species/bbn_neutrino_sector.h, docs/superpowers/specs/2026-12-18-bbn-neutrinos-to-background-design.md).
//
// 'bbn_neutrinos = density_matrix' builds one ncdm species per massive mass eigenstate, with
// the stage's spectrum, and one massless species for the rest; N_ur then defaults to 0, and a
// given N_ur is radiation beside them, which joins the stage's expansion (refused after a
// reheating). 12 momenta here, for
// speed.
#include "../species/bbn_neutrino_sector.h"

#include <cassert>
#include <cmath>
#include <cstdio>
#include <exception>
#include <functional>
#include <string>

#include "background_module.h"
#include "cosmology.h"
#include "errors.h"
#include "thermodynamics_module.h"

namespace {

FileContent Input() {
  FileContent fc;
  fc.set("YHe", "network");
  fc.set("output", "");
  fc.set("input_verbose", "0");
  fc.set("background_verbose", "0");
  fc.set("thermodynamics_verbose", "0");
  fc.set("write warnings", "no");
  fc.set("bbn_neutrinos", "density_matrix");
  fc.set("bbn_density_matrix_momenta", "12");
  fc.set("bbn_density_matrix_y_max", "20"); /* twelve nodes up to 30 are too sparse */
  return fc;
}

FileContent With(const FileContent& base, const std::function<void(FileContent&)>& change) {
  FileContent fc = base;
  change(fc);
  return fc;
}

bool Refused(FileContent fc) {
  try {
    Cosmology cosmology{fc};
    cosmology.GetThermodynamicsModule();
  }
  catch (const std::exception&) {
    return true;
  }
  return false;
}

/* What a run threw, if anything: its message, and whether it is a computation error (classy's
   CosmoComputationError) or a severe one. */
struct Outcome {
  bool thrown      = false;
  bool computation = false;
  std::string message;
};

Outcome Run(FileContent fc) {
  try {
    Cosmology cosmology{fc};
    cosmology.GetThermodynamicsModule();
  }
  catch (const std::exception& e) {
    return {true, IsComputationError(e), e.what()};
  }
  return {};
}

bool SaysFailedBefore(const Outcome& outcome) {
  return outcome.message.find("failed before") != std::string::npos;
}

}  // namespace

int main() {
  /* All massless (a mass sum of 0): one massless species with the three eigenstates, and no
     default N_ur beside it. The background's N_eff is the stage's. */
  FileContent massless_input = With(Input(),
                                    [](FileContent& fc) { fc.set("bbn_neutrino_mass_sum", "0"); });
  Cosmology massless{massless_input};
  const auto& thermo  = massless.GetThermodynamicsModule();
  const auto& species = thermo->all_species_;
  const auto* sector  = BbnNeutrinoSector::Find(species);
  assert(sector != nullptr);
  assert(species.find("BbnNuMassless") != nullptr);
  assert(species.find("UR") == nullptr);
  assert(species.find("BbnNu1") == nullptr && species.find("BbnNu3") == nullptr);
  const double neff = sector->NeffTotal();
  std::printf("massless: N_eff %.6f, background %.6f\n",
              neff,
              massless.GetBackgroundModule()->Neff_);
  assert(std::fabs(neff - 3.044) < 2.0e-3);
  assert(std::fabs(massless.GetBackgroundModule()->Neff_ - neff) < 1.0e-6);
  assert(std::fabs(massless.GetDerivedParameter("Neff_bbn_stage") - neff) < 1.0e-12);

  /* A shooting rebuilds the species at every step: the stage is solved once (the same result
     object), and a second cosmology with the same input reuses it too. */
  FileContent shooting = With(massless_input,
                              [](FileContent& fc) { fc.set("100*theta_s", "1.0411"); });
  Cosmology shot{shooting};
  assert(BbnNeutrinoSector::Find(shot.GetThermodynamicsModule()->all_species_)->stage.get() ==
         sector->stage.get());

  /* The default: the normal ordering's smallest mass sum, so eigenstate 1 is massless and 2 and
     3 are ncdm species with the stage's spectra (8.7 and 50 meV). Their quadrature gives their
     N_eff to well below the 1e-3 the BBN check allows. */
  FileContent planck_input = Input();
  Cosmology planck{planck_input};
  const auto& planck_species = planck.GetThermodynamicsModule()->all_species_;
  assert(planck_species.find("BbnNu1") == nullptr);
  assert(planck_species.find("BbnNu2") != nullptr && planck_species.find("BbnNu3") != nullptr);
  assert(planck_species.find("BbnNuMassless") != nullptr);
  const auto* planck_sector = BbnNeutrinoSector::Find(planck_species);
  std::printf("default masses: %.5f, %.5f, %.5f eV (sum %.5f)\n",
              planck_sector->masses[0],
              planck_sector->masses[1],
              planck_sector->masses[2],
              planck_sector->mass_sum);
  assert(planck_sector->masses[0] == 0.0);
  assert(std::fabs(planck_sector->mass_sum - 0.05879) < 1.0e-4);
  const double eigenstate3 = (*planck_species.find("BbnNu3"))->NeffContribution(0.);
  std::printf("eigenstate 3: N_eff %.6f, its quadrature %.6f\n",
              planck_sector->Neff(2),
              eigenstate3);
  assert(std::fabs(eigenstate3 / planck_sector->Neff(2) - 1.0) < 1.0e-4);
  /* The same stage as the massless run: the masses do not enter it. */
  assert(planck_sector->stage.get() == sector->stage.get());
  /* Its quadrature is fixed, Fermi-Dirac's rule with 6 nodes for the background and the
     perturbations, so that it cannot jump as T_RH or the masses vary; its keys choose another. */
  const auto* nu3 = dynamic_cast<const BbnNeutrinoEigenstate*>(
      planck_species.find("BbnNu3")->get());
  assert(nu3 != nullptr && nu3->q_size() == 6 && nu3->q_size_bg() == 6);
  FileContent laguerre_input = With(planck_input, [](FileContent& fc) {
    fc.set("bbn_nu_3.quadrature_strategy", "1");
    fc.set("bbn_nu_3.momenta_bins", "8");
  });
  Cosmology laguerre{laguerre_input};
  const auto* nu3_laguerre = dynamic_cast<const BbnNeutrinoEigenstate*>(
      laguerre.GetThermodynamicsModule()->all_species_.find("BbnNu3")->get());
  assert(nu3_laguerre->q_size() == 8 && nu3_laguerre->q_size_bg() == 8);

  /* 'averaged': each eigenstate takes the mean. */
  FileContent averaged_input = With(planck_input, [](FileContent& fc) {
    fc.set("bbn_neutrino_eigenstates", "averaged");
  });
  Cosmology averaged{averaged_input};
  const auto* mean = BbnNeutrinoSector::Find(averaged.GetThermodynamicsModule()->all_species_);
  assert(std::fabs(mean->Neff(0) - mean->Neff(2)) < 1.0e-12);
  assert(std::fabs(mean->NeffTotal() - neff) < 1.0e-12);

  /* Radiation beside the neutrinos joins the stage's expansion: N_ur = 0.5 is counted exactly,
     the faster expansion leaves the neutrinos' N_eff lower, and Y_He rises as for extra
     radiation in a standard history (about 0.013 per unit of N_eff). */
  FileContent beside_input = With(massless_input, [](FileContent& fc) { fc.set("N_ur", "0.5"); });
  Cosmology beside{beside_input};
  const auto& beside_thermo = beside.GetThermodynamicsModule();
  const auto* beside_sector = BbnNeutrinoSector::Find(beside_thermo->all_species_);
  std::printf(
      "N_ur = 0.5 beside: other radiation %.6f, neutrinos %.6f, Y_He %.5f against %.5f, "
      "%d solve(s)\n",
      beside_sector->other_radiation_neff,
      beside_sector->NeffTotal(),
      beside_thermo->YHe_,
      thermo->YHe_,
      beside_sector->stage->solves);
  assert(std::fabs(beside_sector->other_radiation_neff - 0.5) < 1.0e-6);
  assert(beside_sector->NeffTotal() < neff);
  assert(beside_thermo->YHe_ > thermo->YHe_ + 4.0e-3);

  /* After a reheating radiation beside the neutrinos is refused, before the stage is solved:
     how much of it there was during the reheating depends on where it comes from. */
  assert(Refused(With(massless_input, [](FileContent& fc) {
    fc.set("bbn_reheating_temperature", "3");
    fc.set("N_ur", "0.5");
  })));
  assert(Refused(With(massless_input, [](FileContent& fc) {
    fc.set("bbn_reheating_temperature", "3");
    fc.set("N_ncdm", "1");
    fc.set("m_ncdm", "1");
  })));

  /* The inverted ordering: its own mixing, so its own stage, and eigenstate 3 is the massless
     one at its smallest sum (0.0994 eV with NuFIT 7.0's splittings). */
  FileContent inverted_input = With(Input(), [](FileContent& fc) {
    fc.set("bbn_neutrino_ordering", "inverted");
  });
  Cosmology inverted{inverted_input};
  const auto& inverted_species = inverted.GetThermodynamicsModule()->all_species_;
  const auto* inverted_sector  = BbnNeutrinoSector::Find(inverted_species);
  std::printf("inverted: masses %.5f, %.5f, %.5f eV, N_eff %.6f against %.6f\n",
              inverted_sector->masses[0],
              inverted_sector->masses[1],
              inverted_sector->masses[2],
              inverted_sector->NeffTotal(),
              neff);
  assert(inverted_species.find("BbnNu3") == nullptr);
  assert(inverted_species.find("BbnNu1") != nullptr && inverted_species.find("BbnNu2") != nullptr);
  assert(inverted_sector->stage.get() != sector->stage.get());
  assert(std::fabs(inverted_sector->mass_sum - 0.09935) < 1.0e-4);

  /* The last three solves are kept: an MCMC that rejects a proposed T_RH returns to the one
     before. The normal ordering's stage was followed by those of N_ur = 0.5 and the inverted
     ordering, so it is still kept, as the same result object. */
  FileContent normal_input = Input();
  Cosmology normal_again{normal_input};
  assert(
      BbnNeutrinoSector::Find(normal_again.GetThermodynamicsModule()->all_species_)->stage.get() ==
      sector->stage.get());

  /* A stage that fails with a computation error is solved once per process and then refused at
     once, quoting the first message. A tolerance far below what radau5 can reach fails at its
     first step, on every platform. */
  FileContent tight_input = With(massless_input, [](FileContent& fc) {
    fc.set("tol_bbn_density_matrix", "1e-30");
  });

  const Outcome tight_first = Run(tight_input);
  const Outcome tight_again = Run(tight_input);
  std::printf("tolerance 1e-30, first: %s\n", tight_first.message.c_str());
  std::printf("tolerance 1e-30, again: %s\n", tight_again.message.c_str());
  assert(tight_first.thrown && tight_first.computation && !SaysFailedBefore(tight_first));
  assert(tight_again.thrown && tight_again.computation && SaysFailedBefore(tight_again));
  assert(tight_again.message.find(tight_first.message) != std::string::npos);

  /* A severe error is not remembered: it is the input's structure, the machine or a bug. A start
     after the stage's end is refused inside the stage, twice alike. */
  FileContent late_input = With(massless_input, [](FileContent& fc) {
    fc.set("bbn_density_matrix_x_start", "1000");
  });

  const Outcome late_first = Run(late_input);
  const Outcome late_again = Run(late_input);
  std::printf("x_start 1000, again: %s\n", late_again.message.c_str());
  assert(late_first.thrown && !late_first.computation);
  assert(late_again.thrown && !late_again.computation && !SaysFailedBefore(late_again));
  assert(late_again.message == late_first.message);

  /* Failures take no place among the three kept solves, and the stage still solves after them. */
  Cosmology normal_after{normal_input};
  assert(
      BbnNeutrinoSector::Find(normal_after.GetThermodynamicsModule()->all_species_)->stage.get() ==
      sector->stage.get());
  FileContent loose_input = With(massless_input,
                                 [](FileContent& fc) { fc.set("tol_bbn_density_matrix", "1e-4"); });
  Cosmology loose{loose_input};
  const auto* loose_sector = BbnNeutrinoSector::Find(loose.GetThermodynamicsModule()->all_species_);
  std::printf("tolerance 1e-4 after the failures: N_eff %.6f\n", loose_sector->NeffTotal());
  assert(loose_sector->stage.get() != sector->stage.get());
  assert(std::fabs(loose_sector->NeffTotal() - neff) < 1.0e-3);

  /* Refused: a negative mass sum, an unknown ordering; an eigenstate's temperature, degeneracy
     or mass set through its instance; keys of an eigenstate that is not built; a species beside
     the neutrinos whose density is not known before the background is solved. */
  assert(Refused(
      With(massless_input, [](FileContent& fc) { fc.set("bbn_neutrino_mass_sum", "-0.1"); })));
  assert(Refused(
      With(massless_input, [](FileContent& fc) { fc.set("bbn_neutrino_ordering", "flat"); })));
  assert(Refused(With(planck_input, [](FileContent& fc) { fc.set("bbn_nu_3.T", "0.7"); })));
  assert(Refused(With(planck_input, [](FileContent& fc) { fc.set("bbn_nu_3.deg", "1"); })));
  assert(
      Refused(With(planck_input, [](FileContent& fc) { fc.set("bbn_nu_1.momenta_bins", "20"); })));
  assert(
      !Refused(With(planck_input, [](FileContent& fc) { fc.set("bbn_nu_3.momenta_bins", "12"); })));
  assert(Refused(With(massless_input, [](FileContent& fc) {
    fc.set("Omega_dcdmdr", "0.1");
    fc.set("Gamma_dcdm", "1000");
  })));
  assert(Refused(With(massless_input,
                      [](FileContent& fc) { fc.set("bbn_neutrino_eigenstates", "flavour"); })));
  std::printf("bbn_neutrino_sector_test: all passed\n");
  return 0;
}
