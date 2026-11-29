// Thawing gravity: the factory's keys and guards, the closure of the budget it takes over
// from Lambda, the shooting of V0, and the exponential potential against finite differences.
// Design: docs/superpowers/specs/2026-11-29-thawing-gravity-design.md
#include <cassert>
#include <cmath>
#include <exception>
#include <functional>
#include <string>
#include <utility>
#include <vector>

#include "background.h"
#include "parser.h"
#include "species_build_context.h"
#include "thawing_gravity_species.h"

namespace {

constexpr double kClosure = 0.68;

SpeciesBuildContext MakeCtx(FileContent& fc, const background& pba, bool pass2 = true) {
  SpeciesBuildContext ctx{};
  ctx.pfc = &fc;
  ctx.pba = &pba;
  if (pass2) {
    ctx.omega0_closure_override = kClosure;
  }
  return ctx;
}

bool Throws(const std::function<void()>& f) {
  try {
    f();
  }
  catch (const std::exception&) {
    return true;
  }
  return false;
}

// The World Cup's posterior mean: xi phi_ini^2 = -0.04, phi_ini = -0.2, lambda = 1.4.
FileContent WorldCup() {
  FileContent fc;
  fc.set("lambda_tg", "1.4");
  fc.set("xi_phi_ini2_tg", "-0.04");
  fc.set("phi_ini_tg", "-0.2");
  return fc;
}

struct Built {
  std::unique_ptr<BaseSpecies> owner;
  ThawingGravitySpecies* tg = nullptr;
};

Built Build(FileContent fc, const background& pba) {
  auto ctx    = MakeCtx(fc, pba);
  auto result = ThawingGravitySpecies::CreateAll(ctx);
  assert(result.size() == 1);
  assert(result[0].key == "ThawingGravity");
  Built b;
  b.owner = std::move(result[0].species);
  b.tg    = static_cast<ThawingGravitySpecies*>(b.owner.get());
  return b;
}

}  // namespace

int main() {
  background pba{};
  pba.H0 = 2.2e-4;

  // ── Absent lambda_tg: no species. Pass 1 (no closure value yet) builds nothing either:
  //    the species closes the budget and is built in Pass 2.
  {
    FileContent fc;
    auto ctx = MakeCtx(fc, pba);
    assert(ThawingGravitySpecies::CreateAll(ctx).empty());
    FileContent wc = WorldCup();
    auto pass1     = MakeCtx(wc, pba, /*pass2=*/false);
    assert(ThawingGravitySpecies::CreateAll(pass1).empty());
  }

  // ── xi from the World Cup's xi phi_ini^2: f(phi_ini) = 1 + xi phi_ini^2.
  {
    Built b = Build(WorldCup(), pba);
    assert(std::fabs(b.tg->F(-0.2) - 0.96) < 1e-15);
    assert(std::fabs(b.tg->F(0.) - 1.) < 1e-15);
  }

  // ── xi_tg directly, at phi_ini = 0 (Ye's PRL), and the default xi = 0.
  {
    FileContent fc;
    fc.set("lambda_tg", "1.41");
    fc.set("xi_tg", "-0.61");
    Built b = Build(fc, pba);
    assert(std::fabs(b.tg->F(0.5) - (1. - 0.61 * 0.25)) < 1e-15);
    FileContent minimal;
    minimal.set("lambda_tg", "1.");
    Built q = Build(minimal, pba);
    assert(q.tg->F(3.) == 1.);
  }

  // ── Refused: both forms of xi; xi phi_ini^2 at phi_ini = 0; a non-positive Planck mass at
  //    the start; no room left in the budget; and ScalarTensorSpecies' structural limits.
  {
    FileContent both = WorldCup();
    both.set("xi_tg", "-1.");
    auto c1 = MakeCtx(both, pba);
    assert(Throws([&] { ThawingGravitySpecies::CreateAll(c1); }));

    FileContent at_zero = WorldCup();
    at_zero.set("phi_ini_tg", "0.");
    auto c2 = MakeCtx(at_zero, pba);
    assert(Throws([&] { ThawingGravitySpecies::CreateAll(c2); }));

    FileContent no_planck_mass = WorldCup();
    no_planck_mass.set("xi_phi_ini2_tg", "-1.");
    auto c3 = MakeCtx(no_planck_mass, pba);
    assert(Throws([&] { ThawingGravitySpecies::CreateAll(c3); }));

    FileContent fc             = WorldCup();
    auto c4                    = MakeCtx(fc, pba);
    c4.omega0_closure_override = -0.1;
    assert(Throws([&] { ThawingGravitySpecies::CreateAll(c4); }));

    const std::vector<std::pair<std::string, std::string>> refused = {
        {"gauge", "newtonian"},
        {"modes", "s,t"},
        {"ic", "ad,cdi"},
    };
    for (const auto& [key, value] : refused) {
      FileContent bad = WorldCup();
      bad.set(key, value);
      auto ctx = MakeCtx(bad, pba);
      assert(Throws([&] { ThawingGravitySpecies::CreateAll(ctx); }));
    }
  }

  // ── Closure: Omega0 is the closure value, the shooting target; V0 in units of 3 H0^2 is
  //    the unknown, guessed for a frozen field, V(phi_ini) = 3 H0^2 Omega_closure. A given
  //    Omega_V0_tg (the resolved value of the final build) switches shooting off.
  {
    Built b = Build(WorldCup(), pba);
    assert(b.tg->GetOmega0() == kClosure);
    const auto targets = b.tg->GetShootingTargets();
    assert(targets.size() == 1);
    assert(targets[0].unknown_param == "Omega_V0_tg");
    assert(targets[0].target_value == kClosure);
    std::vector<double> guess;
    std::vector<double> dxdy;
    FileContent fc = WorldCup();
    auto ctx       = MakeCtx(fc, pba);
    b.tg->ComputeShootingGuess(ctx, guess, dxdy);
    assert(guess.size() == 1 && dxdy.size() == 1);
    assert(std::fabs(guess[0] - kClosure * std::exp(1.4 * -0.2)) < 1e-15);
    /* the build before shooting carries the guess */
    assert(std::fabs(b.tg->V(-0.2) / (3. * pba.H0 * pba.H0 * kClosure) - 1.) < 1e-14);

    FileContent given = WorldCup();
    given.set("Omega_V0_tg", "0.72");
    Built g = Build(given, pba);
    assert(g.tg->GetShootingTargets().empty());
    assert(std::fabs(g.tg->V(0.) / (3. * pba.H0 * pba.H0 * 0.72) - 1.) < 1e-15);
    assert(std::fabs(*g.tg->GetParam("Omega_V0_tg") - 0.72) < 1e-15);
  }

  // ── The potential V0 exp(-lambda phi) and its derivatives, against finite differences.
  {
    FileContent fc = WorldCup();
    fc.set("Omega_V0_tg", "0.72");
    Built b        = Build(fc, pba);
    const double h = 1e-5;
    for (const double phi : {-2., -0.2, 0., 0.3, 1.}) {
      const double V   = b.tg->V(phi);
      const double dV  = (b.tg->V(phi + h) - b.tg->V(phi - h)) / (2. * h);
      const double ddV = (b.tg->dV(phi + h) - b.tg->dV(phi - h)) / (2. * h);
      assert(std::fabs(V / (3. * pba.H0 * pba.H0 * 0.72 * std::exp(-1.4 * phi)) - 1.) < 1e-14);
      assert(std::fabs(b.tg->dV(phi) / dV - 1.) < 1e-8);
      assert(std::fabs(b.tg->ddV(phi) / ddV - 1.) < 1e-8);
    }
  }

  return 0;
}
