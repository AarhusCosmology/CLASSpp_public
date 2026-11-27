#include "errors.h"

#include <cassert>
#include <new>
#include <stdexcept>
#include <string>
#include <system_error>
#include <typeinfo>

// class_test: runtime_error, message carries func name, condition text, %g-formatted arg.
static void test_class_test_type_and_message() {
  bool threw     = false;
  const double q = 1.5e-12;
  try {
    class_test(q > 0., "q = %g must not be positive", q);
  }
  catch (const std::invalid_argument&) {
    assert(false && "class_test must throw runtime_error, not invalid_argument");
  }
  catch (const std::runtime_error& e) {
    threw                 = true;
    const std::string msg = e.what();
    assert(msg.find("test_class_test_type_and_message") != std::string::npos);
    assert(msg.find("condition (q > 0.) is true") != std::string::npos);
    assert(msg.find("1.5e-12") != std::string::npos);
  }
  assert(threw);
}

// class_test_severe: identical format, but invalid_argument.
static void test_class_test_severe_type_and_message() {
  bool threw = false;
  try {
    class_test_severe(1 == 1, "keys '%s' and '%s' are mutually exclusive", "a", "b");
  }
  catch (const std::invalid_argument& e) {
    threw                 = true;
    const std::string msg = e.what();
    assert(msg.find("condition (1 == 1) is true") != std::string::npos);
    assert(msg.find("keys 'a' and 'b' are mutually exclusive") != std::string::npos);
  }
  assert(threw);
}

// invalid_argument IS-A logic_error, NOT runtime_error: severe must not be
// catchable as runtime_error (that would re-blur the severity channel).
static void test_severe_is_not_runtime_error() {
  bool caught_as_runtime = false;
  bool caught_as_other   = false;
  try {
    class_stop_severe("structural failure");
  }
  catch (const std::runtime_error&) {
    caught_as_runtime = true;
  }
  catch (const std::exception&) {
    caught_as_other = true;
  }
  assert(!caught_as_runtime && caught_as_other);
}

static void test_class_stop_and_stop_severe() {
  bool threw = false;
  try {
    class_stop("gave up after %d iterations", 20);
  }
  catch (const std::runtime_error& e) {
    threw = true;
    assert(std::string(e.what()).find("error; gave up after 20 iterations") != std::string::npos);
  }
  assert(threw);

  threw = false;
  try {
    class_stop_severe("incomprehensible input '%s'", "spam");
  }
  catch (const std::invalid_argument& e) {
    threw = true;
    assert(std::string(e.what()).find("error; incomprehensible input 'spam'") != std::string::npos);
  }
  assert(threw);
}

static void test_false_condition_does_not_throw() {
  class_test(false, "unreachable");
  class_test_severe(false, "unreachable");
}

// IsComputationError: the macros' choice, and the base class's for every other exception
// (docs/superpowers/specs/2026-11-27-classy-exception-translation-design.md).
static void test_is_computation_error() {
  bool threw = false;
  try {
    class_stop("numerical failure");
  }
  catch (const std::exception& e) {
    threw = true;
    assert(IsComputationError(e));
  }
  assert(threw);
  threw = false;
  try {
    class_stop_severe("structural failure");
  }
  catch (const std::exception& e) {
    threw = true;
    assert(!IsComputationError(e));
  }
  assert(threw);

  // A computed number out of range: the sampler rejects the point.
  assert(IsComputationError(std::runtime_error("")));
  assert(IsComputationError(std::overflow_error("")));
  assert(IsComputationError(std::underflow_error("")));
  assert(IsComputationError(std::range_error("")));

  // The machine, the input's structure, the configuration or a bug: the sampler aborts.
  assert(!IsComputationError(
      std::system_error(std::make_error_code(std::errc::resource_unavailable_try_again))));
  assert(!IsComputationError(std::invalid_argument("")));
  assert(!IsComputationError(std::logic_error("")));
  assert(!IsComputationError(std::domain_error("")));
  assert(!IsComputationError(std::out_of_range("")));
  assert(!IsComputationError(std::length_error("")));
  assert(!IsComputationError(std::bad_alloc()));
  assert(!IsComputationError(std::bad_array_new_length()));
  assert(!IsComputationError(std::bad_cast()));
}

int main() {
  test_class_test_type_and_message();
  test_class_test_severe_type_and_message();
  test_severe_is_not_runtime_error();
  test_class_stop_and_stop_severe();
  test_false_condition_does_not_throw();
  test_is_computation_error();
  return 0;
}
