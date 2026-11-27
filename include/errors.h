/** @file errors.h Error-reporting (C++ exceptions). */
#ifndef CLASS_ERRORS_H
#define CLASS_ERRORS_H

#include <cstdio>  // fopen / nullptr-compare in class_open
#include <exception>

[[noreturn]] void ThrowFormatted(
    const char* func, int line, const char* prefix, const char* fmt, ...);

[[noreturn]] void ThrowFormattedSevere(
    const char* func, int line, const char* prefix, const char* fmt, ...);

/* class_test / class_stop throw std::runtime_error from the error origin
   (computation errors). The severe variants further down throw
   std::invalid_argument; see their comment block for which to use when. */

#define class_test(condition, args, ...)                     \
  {                                                          \
    if (condition) {                                         \
      ThrowFormatted(__func__,                               \
                     __LINE__,                               \
                     "condition (" #condition ") is true; ", \
                     args,                                   \
                     ##__VA_ARGS__);                         \
    }                                                        \
  }

#define class_stop(args, ...)                                           \
  {                                                                     \
    ThrowFormatted(__func__, __LINE__, "error; ", args, ##__VA_ARGS__); \
  }

/* Severe variants: throw std::invalid_argument (classy: CosmoSevereError, the
   sampler ABORTS). Use ONLY for checks that depend exclusively on the
   STRUCTURE of the input: key presence, mutual exclusivity, unparseable
   strings, unknown enum names, list-length/count consistency, API-argument
   validation. A severe check must never depend on possibly-varying (numeric)
   parameters: range checks on cosmological values and all numerical failures
   use class_test/class_stop (std::runtime_error -> CosmoComputationError, the
   sampler rejects the point and the chain survives).

   "Possibly-varying" is the operative test, not "numeric". Precision and
   run-configuration parameters are fixed for a whole run -- a sampler never
   varies them -- so a numeric check depending only on those is a statement
   about the CONFIGURATION and belongs in the severe channel. Putting such a
   check in class_test is actively harmful: whether it fires is then
   cosmology-dependent, so the sampler reads a broken setup as zero likelihood
   and silently carves a hole out of the posterior instead of reporting it
   (#395). The rule is about who can change the operand, not its type. */

#define class_test_severe(condition, args, ...)                    \
  {                                                                \
    if (condition) {                                               \
      ThrowFormattedSevere(__func__,                               \
                           __LINE__,                               \
                           "condition (" #condition ") is true; ", \
                           args,                                   \
                           ##__VA_ARGS__);                         \
    }                                                              \
  }

#define class_stop_severe(args, ...)                                          \
  {                                                                           \
    ThrowFormattedSevere(__func__, __LINE__, "error; ", args, ##__VA_ARGS__); \
  }

#define class_open(pointer, filename, mode)                        \
  {                                                                \
    (pointer) = fopen(filename, mode);                             \
    if ((pointer) == nullptr) {                                    \
      ThrowFormatted(__func__,                                     \
                     __LINE__,                                     \
                     "",                                           \
                     "could not open %s with name %s and mode %s", \
                     #pointer,                                     \
                     filename,                                     \
                     #mode);                                       \
    }                                                              \
  }

/* Whether an exception means that this point cannot be computed (classy:
   CosmoComputationError, the sampler rejects the point and the chain survives)
   or that the run is wrong (CosmoSevereError, the sampler aborts). The macros
   above make that choice where they throw; for any other exception its base
   class makes it:
   - std::runtime_error and its subclasses: a computation error. class_test
     throws it, and overflow_error, underflow_error and range_error report a
     computed number out of range, which correct code meets for some parameters.
   - std::system_error, although a runtime_error: severe. It reports the
     machine (a thread that did not start, a mutex), not the cosmology.
   - everything else, class_test_severe's invalid_argument, logic_error
     invariants, out_of_range, length_error and bad_alloc among them: severe.
     These are the input's structure, the configuration or a bug, and a
     rejected point would hide them as a hole in the posterior (#395). A size
     that depends on the parameters gets a class_test where it is computed.
   Code that catches exceptions to retry must rethrow every exception this
   returns false for.
   docs/superpowers/specs/2026-11-27-classy-exception-translation-design.md */
bool IsComputationError(const std::exception& e);

#endif  // CLASS_ERRORS_H
