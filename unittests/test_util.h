/** @file test_util.h  Helpers shared by the unit tests. */
#ifndef TEST_UTIL_H
#define TEST_UTIL_H

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <exception>
#include <string>

#include "background.h"
#include "cosmology.h"
#include "output_table.h"
#include "parser.h"
#include "species_build_context.h"

/** An input that prints nothing and asks for no output. */
inline FileContent Quiet() {
  FileContent fc;
  fc.set("output", "");
  fc.set("input_verbose", "0");
  fc.set("background_verbose", "0");
  fc.set("thermodynamics_verbose", "0");
  fc.set("perturbations_verbose", "0");
  fc.set("write warnings", "no");
  fc.set("write parameters", "no");
  return fc;
}

inline SpeciesBuildContext MakeCtx(FileContent& fc, const background& pba) {
  SpeciesBuildContext ctx{};
  ctx.pfc = &fc;
  ctx.pba = &pba;
  return ctx;
}

inline bool Contains(const std::string& text, const std::string& part) {
  return text.find(part) != std::string::npos;
}

/** True if f() throws an E; any other exception passes through. */
template <class E = std::exception, class F>
bool Throws(const F& f) {
  try {
    f();
  }
  catch (const E&) {
    return true;
  }
  return false;
}

/** The message of the E that f() throws, empty if it throws nothing. */
template <class E, class F>
std::string MessageOf(const F& f) {
  try {
    f();
  }
  catch (const E& e) {
    return e.what();
  }
  return "";
}

/** The input fc must be refused with an E whose message contains `fragment`, when the input
 *  is read, or with `perturbations` at the latest when they are computed. */
template <class E>
void ExpectThrow(FileContent fc, const char* fragment, bool perturbations = false) {
  fc.set("output", perturbations ? "mPk" : "");
  const std::string what = MessageOf<E>([&]() {
    Cosmology cosmo(fc);
    if (perturbations) {
      cosmo.GetPerturbationsModule();  // modules are built on demand
    }
  });
  if (!Contains(what, fragment)) {
    std::printf("expected an error with '%s', got '%s'\n", fragment, what.c_str());
    assert(false);
  }
}

/** Tests that count their failures instead of stopping at the first one. */
inline int failures = 0;

inline void expect(bool ok, const char* what) {
  if (!ok) {
    ++failures;
    std::printf("  FAILED: %s\n", what);
  }
}

template <class F>
void run(const char* name, const F& test) {
  std::printf("%s\n", name);
  try {
    test();
  }
  catch (const std::exception& e) {
    ++failures;
    std::printf("  FAILED: threw: %s\n", e.what());
  }
}

/** Largest difference of a column between the perturbation tables of one wavenumber in the two
 *  gauges, over the column's maximum, from a_min on. The synchronous rows, converted to
 *  Newtonian gauge by AddPerturbationOutput, are interpolated in ln a to the Newtonian ones with
 *  the cubic through four rows: they are the evolver's steps, 0.2 long at late times in LambdaCDM,
 *  where a straight line is off by 1e-3 of phi. */
inline double MaxGaugeDifference(const OutputTable& synchronous,
                                 const OutputTable& newtonian,
                                 const char* column,
                                 double a_min) {
  const OutputColumn aS = synchronous.column("a");
  const OutputColumn aN = newtonian.column("a");
  const OutputColumn xs = synchronous.column(column);
  const OutputColumn xn = newtonian.column(column);
  double d              = 0.;
  double max            = 0.;
  size_t j              = 1;
  for (size_t r = 0; r < aN.size(); ++r) {
    if (aN[r] < a_min || aN[r] < aS[0] || aN[r] > aS[aS.size() - 1]) {
      continue;
    }
    while (j + 1 < aS.size() && aS[j] < aN[r]) {
      ++j;
    }
    const size_t first = std::min(j < 2 ? size_t{0} : j - 2, aS.size() - 4);
    double x           = 0.;
    for (size_t m = first; m < first + 4; ++m) {
      double weight = 1.;
      for (size_t n = first; n < first + 4; ++n) {
        if (n != m) {
          weight *= std::log(aN[r] / aS[n]) / std::log(aS[m] / aS[n]);
        }
      }
      x += weight * xs[m];
    }
    d   = std::max(d, std::fabs(x - xn[r]));
    max = std::max(max, std::fabs(xn[r]));
  }
  return (max > 0.) ? d / max : 1e30;
}

#endif
