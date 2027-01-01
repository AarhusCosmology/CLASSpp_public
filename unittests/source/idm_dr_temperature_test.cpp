// The sound speed of dark matter that scatters with dark radiation,
//   c^2 = k_B T / m (1 + dlnT/dln(1+z) / 3).
//
// T goes like 1+z as long as the dark matter follows the dark radiation, and like (1+z)^2 once it has
// decoupled: the bracket is 4/3 and 5/3. With dT/dz / (3 T) in it, without the factor 1+z, it was 1 at
// high redshift.
//
// The temperature itself has a closed form when the decoupling falls into radiation domination. There the
// heating rate, twice the rate at which the radiation drags the dark matter, is
// Gamma = A (1+z)^4 aH for nindex_idm_dr = 4, and long after it
//   T / T_idr = (1+z) (A/4)^(1/4) Gamma_function(3/4).
// It was up to 38% too low: Euler steps of 0.3 in ln(1+z), where the rows of the table are far apart.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <utility>
#include <vector>

#include "cosmology.h"
#include "nonfinite.h"
#include "test_util.h"
#include "thermodynamics_module.h"

namespace {

constexpr double kBoltzmannInEv = 8.617333e-5;  // eV/K
constexpr double kMass          = 1e3;          // eV
constexpr double kXi            = 0.3;
constexpr double kTcmb          = 2.7255;  // K

FileContent Input(const char* a_idm_dr, const char* nindex) {
  FileContent fc = Quiet();
  fc.set("f_idm_dr", "0.5");
  fc.set("xi_idr", "0.3");
  fc.set("T_cmb", "2.7255");
  fc.set("m_idm", "1e3");
  fc.set("a_idm_dr", a_idm_dr);
  fc.set("nindex_idm_dr", nindex);
  return fc;
}

struct History {
  explicit History(FileContent fc)
      : table(Cosmology(fc).GetThermodynamicsModule()->GetOutputTable()) {}

  int size() const {
    return static_cast<int>(table.column("z").size());
  }
  double z(int i) const {
    return table.column("z")[i];
  }
  double T(int i) const {
    return table.column("T_idm_dr")[i];
  }
  double c2(int i) const {
    return table.column("c_idm_dr^2")[i];
  }
  /** 1 + dlnT/dln(1+z) / 3, as the sound speed has it. */
  double Bracket(int i) const {
    return c2(i) * kMass / (kBoltzmannInEv * T(i));
  }

  OutputTable table;
};

bool Near(double value, double expected, double tolerance) {
  const bool near = std::fabs(value / expected - 1.) < tolerance;  // false for NaN
  if (!near) {
    std::printf("  %.6g instead of %.6g\n", value, expected);
  }
  return near;
}

}  // namespace

int main() {
  // The rate goes like (1+z)^5 and crosses the expansion rate inside the table.
  run("coupled at first, then decoupled", [] {
    const History h(Input("1e4", "4"));
    const int last = h.size() - 1;
    expect(Near(h.T(last), kXi * kTcmb * (1. + h.z(last)), 1e-5),
           "T is that of the dark radiation");
    expect(Near(h.Bracket(last), 4. / 3., 1e-5), "4/3 while coupled");
    expect(Near(h.Bracket(0), 5. / 3., 1e-5), "5/3 today");

    int first_decoupled = last;
    while (first_decoupled > 0 &&
           !(h.T(first_decoupled) < 0.01 * kXi * kTcmb * (1. + h.z(first_decoupled)))) {
      --first_decoupled;
    }
    expect(h.z(first_decoupled) > 100., "the dark matter decouples at high redshift");
    expect(Near(h.Bracket(first_decoupled), 5. / 3., 2e-3), "5/3 after decoupling");

    // In between: the slope of the temperature itself, where the rows are close enough for it.
    double worst   = 0.;
    int compared   = 0;
    int not_finite = 0;
    for (int i = 1; i < last; ++i) {
      const double up   = std::log((1. + h.z(i + 1)) / (1. + h.z(i)));
      const double down = std::log((1. + h.z(i)) / (1. + h.z(i - 1)));
      if (h.z(i) < 10. || up > 0.05 || down > 0.05) {
        continue;
      }
      const double above  = std::log(h.T(i + 1) / h.T(i)) / up;
      const double below  = std::log(h.T(i) / h.T(i - 1)) / down;
      const double slope  = (above * down + below * up) / (up + down);
      const double error  = std::fabs(h.Bracket(i) / (1. + slope / 3.) - 1.);
      not_finite         += IsNonFinite(error) ? 1 : 0;  // std::max skips NaN
      worst               = std::max(worst, error);
      ++compared;
    }
    std::printf("  %d rows, largest difference from the slope of T %.2g\n", compared, worst);
    expect(compared > 100, "enough rows to compare");
    expect(not_finite == 0, "finite at every redshift");
    expect(worst < 1e-3, "the slope of T at every redshift");
  });

  run("the temperature after decoupling", [] {
    const double omega_g   = 2.4728e-5;
    const double omega_idr = 7. / 8. * std::pow(kXi, 4) * omega_g;
    const double omega_r   = omega_g * (1. + 0.22711 * 3.044) + omega_idr;
    const double H_over_h  = 1. / 2997.92458;  // 1/Mpc
    // for 1e-8 and 1e-6 it decouples above and near the first redshift of the table
    for (const char* a_idm_dr : {"1e-8", "1e-6", "1e1", "1e2", "1e3", "1e4"}) {
      FileContent fc = Input(a_idm_dr, "4");
      fc.set("N_ur", "3.044");
      const History h(fc);
      const double A = 8. / 3. * omega_idr * std::stod(a_idm_dr) * 1e-28 /
                       (H_over_h * std::sqrt(omega_r));
      expect(Near(h.T(0) / (kXi * kTcmb), std::pow(A / 4., 0.25) * std::tgamma(0.75), 1e-3),
             "T today");
    }
  });

  // A rate of (1+z) stays the same small fraction of aH during radiation domination, and T the same
  // small fraction of the dark radiation's.
  run("hardly coupled at all", [] {
    const History h(Input("1e-4", "0"));
    const int last = h.size() - 1;
    expect(h.T(last) < 1e-3 * kXi * kTcmb * (1. + h.z(last)),
           "much colder than the dark radiation");
    expect(Near(h.Bracket(last), 4. / 3., 2e-3), "4/3 at the first redshift");
  });

  // The rows are far apart at high redshift: 1 - T/T_idr = 1e-16 must keep its digits across them.
  run("strongly coupled", [] {
    const History h(Input("1e10", "4"));
    for (int i = h.size() - 1; h.z(i) > 1e7; --i) {
      if (!Near(h.Bracket(i), 4. / 3., 1e-3)) {
        expect(false, "4/3 while coupled");
        break;
      }
    }
  });

  // (1+z)^23 overflows at the first redshift of the background, the rate itself does not.
  run("a steep rate", [] {
    const History h(Input("1", "22"));
    expect(Near(h.Bracket(h.size() - 1), 4. / 3., 1e-5), "4/3 while coupled");
    expect(Near(h.Bracket(0), 5. / 3., 1e-5), "5/3 today");
  });

  // Above the table T and c^2 are extrapolated: no step at its first redshift.
  run("above the table", [] {
    for (const auto& [a_idm_dr, nindex] : {std::pair{"1", "0"}, {"100", "0"}, {"1e-8", "4"}}) {
      FileContent fc = Input(a_idm_dr, nindex);
      Cosmology cosmo(fc);
      const auto& th                  = *cosmo.GetThermodynamicsModule();
      const double top                = th.GetOutputTable().column("z")[th.tt_size_ - 1];
      const std::vector<double> below = th.GetThermodynamicsAtZ(top * (1. - 1e-6));
      const std::vector<double> above = th.GetThermodynamicsAtZ(top * (1. + 1e-6));
      for (const int column : {th.index_th_Tidm_dr_, th.index_th_cidm_dr2_}) {
        expect(Near(above[column], below[column], 1e-4), "continuous at the first redshift");
      }
    }
  });

  run("no coupling", [] {
    const History h(Input("0", "4"));
    expect(h.c2(h.size() - 1) == 0. && h.c2(0) == 0., "cold, not NaN");
  });

  return (failures == 0) ? 0 : 1;
}
