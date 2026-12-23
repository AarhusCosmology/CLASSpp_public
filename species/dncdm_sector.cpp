#include "dncdm_sector.h"

#include <cmath>

#include "background.h"
#include "errors.h"

namespace {

// With inverse decays the parent is held at chemical equilibrium until it goes
// non-relativistic, so the sector ends with a universal comoving energy: 1.233 times its
// initial one, independent of Gamma above H(a_nr) and of the mass (psd on converged grids,
// m = 0.06 and 0.3 eV; the proxy's 16-bin grid gives 1.2235-1.2254 for Gamma12 >= 1e-4).
// A seed only: the fixed point checks it. Spec (C), seed table.
constexpr double kEquilibriumEnergyGain = 1.233;

// Deep enough in the radiation era that (M a / q)^2 ~ 1e-14: a^4 rho is the massless limit.
constexpr double kRadiationEraA = 1e-10;

}  // namespace

DNCDMSector::DNCDMSector(DNCDMSpecies* parent)
    : CompositeSpecies(parent->name(), BaseSpecies::EnergyType::Other), sector_parent_(parent) {}

void DNCDMSector::RequireKernelSetup(const DNCDMSpecies& parent,
                                     const SpeciesBuildContext& ctx,
                                     const char* representation) {
  const std::string& name = parent.name();

  // The collision terms are written in the synchronous gauge and for scalars only.
  RequireSynchronousGauge(*ctx.pfc, "species '" + name + "': " + representation);
  if (auto modes = ctx.pfc->get<std::string>("modes")) {
    class_test_severe(modes->find_first_of("tT") != std::string::npos,
                      "species '%s': %s does not support tensor modes",
                      name.c_str(),
                      representation);
  }

  // The parent's f-per-bin variable and its ComputeMomenta integration share one grid.
  class_test_severe(parent.q_size() != parent.q_size_bg(),
                    "species '%s': %s requires a single parent momentum grid (q_size=%d != "
                    "q_size_bg=%d); set momenta_bins_bg == momenta_bins (or a manual "
                    "quadrature_strategy, or tol_ncdm == tol_ncdm_bg)",
                    name.c_str(),
                    representation,
                    parent.q_size(),
                    parent.q_size_bg());

  // KappaStoredToBare assumes that the parent's stored f is a single deg_H-suppressed
  // Fermi-Dirac (#385): neither a PSD of arbitrary shape nor FD(q-ksi)+FD(q+ksi) has such a
  // reading. ksi is a value a sampler may vary, so it only rejects the point.
  class_test_severe(parent.UsesPsdFile(),
                    "species '%s': %s requires an analytic (non-file) parent PSD; remove "
                    "'%s.use_psd_file' (the kernel boundary's bare-occupation reading assumes a "
                    "single Fermi-Dirac shape, #385)",
                    name.c_str(),
                    representation,
                    name.c_str());
  class_test(parent.GetKsi() != 0.,
             "species '%s': %s requires the parent's chemical potential ksi = 0 "
             "(FD(q-ksi)+FD(q+ksi) has no single bare-occupation reading at the kernel boundary, "
             "#385)",
             name.c_str(),
             representation);
}

int DNCDMSector::ReadDaughterMultiplicity(const SpeciesInput& in) {
  // How many parent / daughter mass eigenstates are in the sector. (1,1) is the
  // two-state system and Chen et al.'s scenario A; (1,2) is their B1 (normal
  // ordering, nu_3 -> nu_1, nu_2) and (2,1) their B2 (inverted, nu_1, nu_2 -> nu_3).
  // The kernel's Config::n_parent documents the per-leg counting.
  //
  // Structural (it names the sector's content, not a value a sampler varies), so a
  // bad one is severe rather than clamped.
  const int n_parent   = in.get_or("dr_n_parent", 1);
  const int n_daughter = in.get_or("dr_n_daughter", 1);
  class_test_severe(n_parent < 1 || n_daughter < 1,
                    "species '%s': dr_n_parent (=%d) and dr_n_daughter (=%d) are counts "
                    "of mass eigenstates and must both be >= 1",
                    in.instance_name().c_str(),
                    n_parent,
                    n_daughter);

  // dr_n_parent > 1 IS NOT SUPPORTED, and the reason is worth stating because the
  // obvious workaround is wrong.
  //
  // `deg` cannot carry a species count. In the Omega_dncdmdr shooting path it is a PSD
  // AMPLITUDE -- a genuinely diluted population, for which f_bare = deg * f0 IS the
  // physical occupation and KappaStoredToBare() is right to carry GetDeg(). A species
  // count is the opposite: n identical species share ONE per-dof occupation. Setting
  // deg = n to weight the parent therefore also scales the occupation the kernel sees,
  // and the collision is nonlinear in it (Lambda carries f_l f_phi and f_H(f_l - f_phi)),
  // so the rate comes out far more than n times too large.
  //
  // MEASURED (proxy background, m = 0.06, Gamma = 1e7), sector a^4 rho drift across the
  // decay epoch: 0.0043% at (deg 1, n_p 1); 0.0207% at (deg 2, n_p 1); 3.64% at
  // (deg 2, n_p 2). And rho_phi, which starts empty and is pure decay product, is 7.4x
  // at deg = 2 where a pure weight would give 2x.
  //
  // Supporting it properly means giving the parent a species count SEPARATE from deg --
  // one that multiplies factor() (hence rho/n/Pi) without touching the kernel boundary.
  // That is a change to NCDMBaseSpecies, not to this file, and it is deliberately not
  // bundled here. Until then scenario B2 (inverted ordering, two parents) cannot be run;
  // B1 (normal ordering, two daughters) is unaffected and IS supported, because
  // dr_n_daughter is applied to rho/n outside the kernel and never reaches the boundary.
  class_test_severe(n_parent != 1,
                    "species '%s': dr_n_parent (=%d) > 1 is not supported yet. `deg` is a "
                    "PSD amplitude, not a species count, so it cannot weight a second "
                    "parent without also scaling the occupation the collision kernel "
                    "sees -- measured, that leaks 3.64%% of the sector's comoving energy "
                    "across the decay epoch. Use dr_n_daughter for scenario B1 (normal "
                    "ordering); B2 needs a parent species count separate from deg.",
                    in.instance_name().c_str(),
                    n_parent);
  return n_daughter;
}

bool DNCDMSector::CombinedMode() const {
  return sector_parent_->Omega_dncdmdr_pending().has_value();
}

double DNCDMSector::GetOmega0() const {
  if (const auto& reserve = sector_parent_->Omega_dncdmdr_reserve()) {
    return *reserve;
  }
  if (CombinedMode()) {
    return *sector_parent_->Omega_dncdmdr_pending();
  }
  return CompositeSpecies::GetOmega0();
}

std::vector<ShootingTarget> DNCDMSector::GetShootingTargets() const {
  if (CombinedMode()) {
    // target_name = the input key; unknown_param = the fc key DoShooting varies.
    return {{name() + ".Omega_dncdmdr", name() + ".deg", *sector_parent_->Omega_dncdmdr_pending()}};
  }
  // Initial and deg modes: the reserve is a fixed point, so there is no target value.
  return {{name() + ".Omega_dncdmdr_fixedpoint", name() + ".Omega_dncdmdr_reserve", 0.}};
}

void DNCDMSector::ComputeShootingGuess(const SpeciesBuildContext& ctx,
                                       std::vector<double>& guess,
                                       std::vector<double>& dxdy) const {
  const double H0 = ctx.pba->H0;
  if (CombinedMode()) {
    // Below H0 the sector today is barely decayed: the parent's stable density, which deg
    // scales, plus its daughters' initial populations, which deg does not.
    double target = *sector_parent_->Omega_dncdmdr_pending();
    if (sector_parent_->Gamma() < H0) {
      target -= DaughtersInitialRadiationOmega0(H0);
    }
    auto [g, d] = sector_parent_->DegGuessFromOmegaToday(ctx, target);
    guess.push_back(g);
    dxdy.push_back(d);
    return;
  }
  // The residual is reserve - Omega_sector(reserve), with d Omega_sector / d reserve ~ 0.
  guess.push_back(ReserveSeed(H0));
  dxdy.push_back(1.);
}

double DNCDMSector::ComputeShootingResidual(const ShootingResidualContext& ctx,
                                            const ShootingTarget& target) const {
  const double H0     = ctx.pba->H0;
  const double sector = Rho(ctx.bg_today) / (H0 * H0);
  if (target.target_name == name() + ".Omega_dncdmdr_fixedpoint") {
    return GetOmega0() - sector;
  }
  return sector - target.target_value;
}

double DNCDMSector::StableOmega0(double H0) const {
  return sector_parent_->BackgroundDensityOverH0Sq(1., H0) + DaughtersInitialRadiationOmega0(H0);
}

double DNCDMSector::RadiationOmega0(double H0) const {
  const double a4 = std::pow(kRadiationEraA, 4);
  return a4 * sector_parent_->BackgroundDensityOverH0Sq(kRadiationEraA, H0) +
         DaughtersInitialRadiationOmega0(H0);
}

double DNCDMSector::ReserveSeed(double H0) const {
  // Below H0 the parent has barely decayed by today; above it, it has gone, and the sector is
  // radiation carrying its initial energy (plus the rest mass inverse decays convert).
  if (sector_parent_->Gamma() < H0) {
    return StableOmega0(H0);
  }
  return (HasInverseDecays() ? kEquilibriumEnergyGain : 1.) * RadiationOmega0(H0);
}
