#pragma once

#include <memory>
#include <string>

#include "base_species.h"

/**
 * A species whose scalar perturbations are its density contrast delta and its velocity divergence
 * theta, and nothing else: cold matter and the fluids.
 *
 * Here is what follows from having these two variables: their slots in the perturbation vector,
 * their transfer sources, the columns d_<label> and t_<label> of the transfer functions and
 * delta_<label> and theta_<label> of the k_output_values tables, the change of gauge of the
 * initial conditions and the copy across a switch. The species itself brings its background, its
 * equations, its stress-energy and its initial conditions; the gauge terms take its
 * RhoPrimeOverRho. A species that differs in one of these overrides it: cold dark matter has no
 * theta in the synchronous gauge, which moves with it. A theta that is not registered is zero.
 */
class DeltaThetaSpecies : public BaseSpecies {
 public:
  struct PerturbLayout : BaseSpecies::PerturbLayout {
    int idx_delta = -1;
    int idx_theta = -1;
  };
  std::unique_ptr<BaseSpecies::PerturbLayout> CreatePerturbLayout() const override {
    return std::make_unique<PerturbLayout>();
  }

  void RegisterTransferSourceIndices(int& index_tp, const SourceRequestContext& ctx) override;
  void RegisterPerturbationIndices(BaseSpecies::PerturbLayout& base,
                                   perturb_vector* pv,
                                   const precision* ppr,
                                   int& index_pt,
                                   const perturb_workspace* ppw,
                                   possible_gauges gauge) override;
  void PerturbSynchronousToNewtonian(const BaseSpecies::PerturbLayout& base,
                                     double* y,
                                     const PerturbIcContext& ctx) override;
  void CopyPerturbationsAcrossSwitch(const BaseSpecies::PerturbLayout& old_base,
                                     const BaseSpecies::PerturbLayout& new_base,
                                     const double* old_y,
                                     double* new_y,
                                     const PerturbSwitchContext& ctx) const override;
  void FillSources(const BaseSpecies::PerturbLayout& base,
                   const double* y,
                   const double* dy,
                   PerturbSourceContext& ctx) const override;
  void AddTransferOutput(OutputTable& row,
                         const double* tk,
                         const PerturbationsModule& mod,
                         file_format fmt,
                         TransferColumnSection section = TransferColumnSection::all) const override;
  void AddPerturbationOutput(OutputTable& row,
                             const BaseSpecies::PerturbLayout& base,
                             double tau,
                             const double* y,
                             const PerturbationsModule& mod,
                             const perturb_workspace* ppw) const override;

 protected:
  DeltaThetaSpecies(std::string name, EnergyType energy_type, std::string label)
      : BaseSpecies(std::move(name), energy_type), label_(std::move(label)) {}

  std::string label_;        ///< names the output columns
  int index_tp_delta_ = -1;  // transfer-source slots
  int index_tp_theta_ = -1;
};
