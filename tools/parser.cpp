#include "parser.h"

#include <algorithm>
#include <cctype>
#include <cerrno>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <sstream>
#include <stdexcept>

namespace {

/** The text without the leading and trailing characters that are in chars. */
std::string trim(const std::string& text, const char* chars) {
  const auto first = text.find_first_not_of(chars);
  if (first == std::string::npos) {
    return {};
  }
  return text.substr(first, text.find_last_not_of(chars) - first + 1);
}

}  // namespace

/*****************************************************************************
 * FileContent – C++ implementation
 *****************************************************************************/

/* static */ FileContent FileContent::from_file(const std::string& filename) {
  // std::ifstream is not guaranteed to set errno on failure, so reset it first
  // and only report a strerror reason when the open actually set one.
  errno = 0;
  std::ifstream in(filename);
  if (!in) {
    const std::string reason = errno ? std::strerror(errno) : "unable to open file";
    throw std::invalid_argument("Cannot open file '" + filename + "': " + reason);
  }
  FileContent fc;
  fc.filename_ = filename;

  std::string line;
  while (std::getline(in, line)) {
    std::string name;
    std::string value;
    if (!parse_line(line, name, value)) {
      continue;
    }
    if (fc.params_.contains(name)) {
      throw std::invalid_argument("Multiple entries of parameter '" + name + "' in file '" +
                                  filename + "'");
    }
    fc.keys_.push_back(name);
    fc.params_[name] = value;
  }
  if (fc.params_.empty()) {
    throw std::invalid_argument("No readable input in file '" + filename + "'");
  }
  return fc;
}

void FileContent::set(const std::string& name, const std::string& value) {
  if (!params_.contains(name)) {
    keys_.push_back(name);
  }
  params_[name] = value;
  read_params_.erase(name);
}

FileContent& FileContent::operator+=(const FileContent& other) {
  for (const auto& key : other.keys_) {
    if (params_.contains(key)) {
      throw std::invalid_argument("Multiple entries of parameter '" + key + "' in files '" +
                                  filename_ + "' and '" + other.filename_ + "'");
    }
    keys_.push_back(key);
    params_[key] = other.params_.at(key);
  }
  if (filename_.empty()) {
    filename_ = other.filename_;
  }
  else if (!other.filename_.empty()) {
    filename_ += " or " + other.filename_;
  }
  return *this;
}

std::vector<std::string> FileContent::instances_with(const std::string& field,
                                                     const std::string& value) const {
  std::vector<std::string> out;
  const std::string suffix = "." + field;
  for (const std::string& key : keys_) {
    if (!key.ends_with(suffix)) {
      continue;
    }
    const std::string name = key.substr(0, key.size() - suffix.size());
    if (is_instance_name(name) && params_.at(key) == value) {
      out.push_back(name);
    }
  }
  return out;
}

/* static */ bool FileContent::is_instance_name(const std::string& name) {
  if (name.empty() || std::isdigit(static_cast<unsigned char>(name[0]))) {
    return false;
  }
  return std::ranges::all_of(name, [](char c) {
    return std::isalnum(static_cast<unsigned char>(c)) || c == '_';
  });
}

std::vector<std::string> FileContent::unread_parameters() const {
  std::vector<std::string> unread;
  for (const auto& key : keys_) {
    if (!read_params_.contains(key)) {
      unread.push_back(key);
    }
  }
  return unread;
}

void FileContent::for_each(
    const std::function<void(const std::string&, const std::string&, bool)>& fn) const {
  for (const auto& key : keys_) {
    fn(key, params_.at(key), read_params_.contains(key));
  }
}

// ---------------------------------------------------------------------------
// Explicit specializations of get<T> — the single source of truth for parsing
// ---------------------------------------------------------------------------

template <>
std::optional<std::string> FileContent::get<std::string>(const std::string& name) const {
  auto it = params_.find(name);
  if (it == params_.end()) {
    return std::nullopt;
  }
  read_params_.insert(name);
  return it->second;
}

template <>
std::optional<std::vector<std::string>> FileContent::get<std::vector<std::string>>(
    const std::string& name) const {
  const auto text = get<std::string>(name);
  if (!text) {
    return std::nullopt;
  }
  return split_csv(*text);
}

template <>
std::optional<int> FileContent::get<int>(const std::string& name) const {
  const auto text = get<std::string>(name);
  if (!text) {
    return std::nullopt;
  }
  int value;
  if (std::sscanf(text->c_str(), "%d", &value) != 1) {
    throw std::invalid_argument("Cannot read integer value of parameter '" + name + "' in file '" +
                                filename_ + "'");
  }
  return value;
}

template <>
std::optional<double> FileContent::get<double>(const std::string& name) const {
  const auto text = get<std::string>(name);
  if (!text) {
    return std::nullopt;
  }
  double value;
  if (std::sscanf(text->c_str(), "%lg", &value) != 1) {
    throw std::invalid_argument("Cannot read double value of parameter '" + name + "' in file '" +
                                filename_ + "'");
  }
  return value;
}

template <>
std::optional<std::vector<double>> FileContent::get<std::vector<double>>(
    const std::string& name) const {
  const auto parts = get<std::vector<std::string>>(name);
  if (!parts) {
    return std::nullopt;
  }
  std::vector<double> values(parts->size());
  for (std::size_t i = 0; i < values.size(); ++i) {
    if (std::sscanf((*parts)[i].c_str(), "%lg", &values[i]) != 1) {
      throw std::invalid_argument("Cannot read double entry " + std::to_string(i + 1) +
                                  " of parameter '" + name + "' in file '" + filename_ + "'");
    }
  }
  return values;
}

template <>
std::optional<std::vector<int>> FileContent::get<std::vector<int>>(const std::string& name) const {
  const auto parts = get<std::vector<std::string>>(name);
  if (!parts) {
    return std::nullopt;
  }
  std::vector<int> values(parts->size());
  for (std::size_t i = 0; i < values.size(); ++i) {
    if (std::sscanf((*parts)[i].c_str(), "%d", &values[i]) != 1) {
      throw std::invalid_argument("Cannot read integer entry " + std::to_string(i + 1) +
                                  " of parameter '" + name + "' in file '" + filename_ + "'");
    }
  }
  return values;
}

std::string FileContent::get_or(const std::string& name, const char* fallback) const {
  return get<std::string>(name).value_or(fallback);
}

bool FileContent::get_yes(const std::string& name, bool fallback) const {
  const auto value = get<std::string>(name);
  return value ? (value->find_first_of("yY") != std::string::npos) : fallback;
}

std::optional<bool> FileContent::get_yes_no(const std::string& name) const {
  const auto value = get<std::string>(name);
  if (!value) {
    return std::nullopt;
  }
  if (value->find_first_of("yY") != std::string::npos) {
    return true;
  }
  class_test_severe(value->find_first_of("nN") == std::string::npos,
                    "incomprehensible input '%s' for the field '%s': expected yes or no",
                    value->c_str(),
                    name.c_str());
  return false;
}

/* static */ bool FileContent::parse_line(const std::string& line,
                                          std::string& name,
                                          std::string& value) {
  /* A valid data line must contain '=' */
  const auto eq_pos = line.find('=');
  if (eq_pos == std::string::npos) {
    return false;
  }

  /* Ignore the line if '#' appears before (or immediately after) '=' */
  const auto hash_pos = line.find('#');
  if (hash_pos != std::string::npos && hash_pos < eq_pos + 2) {
    return false;
  }

  /* Extract the name: trim whitespace and optional surrounding quotes */
  name = trim(line.substr(0, eq_pos), " '\"");
  if (name.empty()) {
    return false;
  }

  /* Extract the value: text after '=', up to '#' or end of line, trimmed */
  const auto value_end  = (hash_pos != std::string::npos) ? hash_pos : line.size();
  std::string raw_value = line.substr(eq_pos + 1, value_end - eq_pos - 1);

  /* Trim trailing whitespace / newline */
  while (!raw_value.empty() && static_cast<unsigned char>(raw_value.back()) <= ' ') {
    raw_value.pop_back();
  }
  /* Trim leading whitespace */
  raw_value.erase(0, raw_value.find_first_not_of(' '));

  if (raw_value.empty()) {
    return false;
  }

  value = std::move(raw_value);
  return true;
}

/* static */ std::vector<std::string> FileContent::split_csv(const std::string& s) {
  std::vector<std::string> parts;
  std::istringstream ss(s);
  std::string token;
  while (std::getline(ss, token, ',')) {
    token = trim(token, " ");
    if (!token.empty()) {
      parts.push_back(token);
    }
  }
  return parts;
}
