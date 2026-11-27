#include "common.h"

#include <cstdarg>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <system_error>

namespace {

std::string FormatThrowMessage(
    const char* func, int line, const char* prefix, const char* fmt, va_list args) {
  va_list args_copy;
  va_copy(args_copy, args);
  const int n = std::vsnprintf(nullptr, 0, fmt, args_copy);
  // va_copy initialised args_copy; the analyzer misreads va_copy on AArch64, where
  // va_list is a struct.
  va_end(args_copy);  // NOLINT(clang-analyzer-security.VAList)

  std::string body;
  if (n > 0) {
    body.resize(static_cast<std::size_t>(n));
    std::vsnprintf(body.data(), static_cast<std::size_t>(n) + 1, fmt, args);
  }

  // Preserves the historical "<func>(L:<line>) :<message>" format.
  return std::string(func) + "(L:" + std::to_string(line) + ") :" + prefix + body;
}

}  // namespace

[[noreturn]] void ThrowFormatted(
    const char* func, int line, const char* prefix, const char* fmt, ...) {
  va_list args;
  va_start(args, fmt);
  const std::string message = FormatThrowMessage(func, line, prefix, fmt, args);
  va_end(args);
  throw std::runtime_error(message);
}

[[noreturn]] void ThrowFormattedSevere(
    const char* func, int line, const char* prefix, const char* fmt, ...) {
  va_list args;
  va_start(args, fmt);
  const std::string message = FormatThrowMessage(func, line, prefix, fmt, args);
  va_end(args);
  throw std::invalid_argument(message);
}

bool IsComputationError(const std::exception& e) {
  return dynamic_cast<const std::runtime_error*>(&e) != nullptr &&
         dynamic_cast<const std::system_error*>(&e) == nullptr;
}
