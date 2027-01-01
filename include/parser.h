#ifndef __PARSER__
#define __PARSER__

#include <algorithm>
#include <functional>
#include <initializer_list>
#include <map>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "common.h"

/** Number of the given optionals that hold a value. */
template <class... T>
int n_present(const std::optional<T>&... options) {
  return (0 + ... + (options.has_value() ? 1 : 0));
}

/** True if the text contains one of the spellings. */
inline bool contains_any(const std::string& text, std::initializer_list<const char*> spellings) {
  return std::ranges::any_of(spellings,
                             [&text](const char* spelling) { return text.contains(spelling); });
}

/**
 * Holds the parsed contents of one or more .ini/.pre files.
 *
 * Internally uses std::map for O(log N) parameter lookup and a std::vector to
 * preserve insertion order.  A std::set tracks which parameters have been
 * consumed so that callers can warn about unused entries.
 */
class FileContent {
 public:
  bool is_shooting = false;

  FileContent()                              = default;
  ~FileContent()                             = default;
  FileContent(const FileContent&)            = default;
  FileContent(FileContent&&)                 = default;
  FileContent& operator=(const FileContent&) = default;
  FileContent& operator=(FileContent&&)      = default;

  /** Load parameters from an .ini/.pre file.  Throws std::invalid_argument on
   *  I/O errors or duplicate keys within the same file. */
  static FileContent from_file(const std::string& filename);

  /** Insert or overwrite a single parameter. Marks the key as unread. */
  void set(const std::string& name, const std::string& value);

  /** Merge another FileContent into this one.  Throws std::invalid_argument if
   *  a key already present in *this also appears in @p other. */
  FileContent& operator+=(const FileContent& other);
  friend FileContent operator+(FileContent lhs, const FileContent& rhs) {
    return lhs += rhs;
  }

  /** Number of stored parameters. */
  int size() const {
    return static_cast<int>(params_.size());
  }

  /** Typed accessor: the value if @p name is present (marking it read), or
   *  std::nullopt if absent. Throws on a present-but-unparseable value.
   *  Supported T: int, double, std::string, std::vector<{int,double,std::string}>. */
  template <class T>
  std::optional<T> get(const std::string& name) const;

  /** Read-with-default: get<T>(name) if present, else @p fallback. */
  template <class T>
  T get_or(const std::string& name, T fallback) const {
    return get<T>(name).value_or(std::move(fallback));
  }
  /** Overload so a string-literal fallback does not deduce T = const char*. */
  std::string get_or(const std::string& name, const char* fallback) const;

  /** A yes/no flag as CLASS has always read it: @p fallback if @p name is absent,
   *  otherwise whether its value contains 'y' or 'Y'. */
  bool get_yes(const std::string& name, bool fallback = false) const;

  /** A strict yes/no flag: a value containing 'y' or 'Y' is yes, else one containing
   *  'n' or 'N' is no, else an error. std::nullopt if @p name is absent. */
  std::optional<bool> get_yes_no(const std::string& name) const;

  /** Set @p choice from the value of @p name, one of a fixed set of spellings (several
   *  may map to the same choice). Left unchanged if @p name is absent; an error naming
   *  the spellings if the value is none of them. */
  template <class E>
  void read_choice(const std::string& name,
                   E& choice,
                   std::initializer_list<std::pair<const char*, E>> spellings) const;

  /** Mark every parameter as unread (used before a shooting iteration). */
  void mark_all_unread() const {
    read_params_.clear();
  }

  /** Return true if @p name has been marked as read. */
  bool was_read(const std::string& name) const {
    return read_params_.contains(name);
  }

  /** Legacy-NCDM transmutation state.
   *
   *  TransmuteLegacyStandardNcdmToDot writes ncdm__N.* keys, and its own
   *  collision guard rejects exactly those keys, so it must run at most once per
   *  FileContent -- while every shooting target (100*theta_s, Omega_dcdmdr, ...)
   *  reparses the same FileContent. This flag is deliberately NOT a parameter:
   *  the parameter map accepts arbitrary user-supplied names, so a sentinel key
   *  there could be set from an input file and would silently suppress the
   *  transmutation and its collision guard. It also survives mark_all_unread(),
   *  which only clears read state. */
  bool legacy_ncdm_transmuted() const {
    return legacy_ncdm_transmuted_;
  }
  void set_legacy_ncdm_transmuted() {
    legacy_ncdm_transmuted_ = true;
  }

  /** Single-instance dot-syntax translation state, for the same reason as the
   *  NCDM flag above. TranslateSingleInstanceDotSyntax copies e.g. "f.w0" into
   *  "w0_fld" on the first pass; from then on the legacy key is the live copy.
   *  A reparse of a copy (pk_eq overriding w0_fld, a shooting step) must neither
   *  re-copy the dot value over the override nor read the override as the user
   *  setting both spellings. Not a parameter, and it survives mark_all_unread(). */
  bool single_instance_translated() const {
    return single_instance_translated_;
  }
  void set_single_instance_translated() {
    single_instance_translated_ = true;
  }

  /** Return every instance name N such that the entry "N.<field>" has the
   *  given value. The dot is a literal separator; N must match the instance
   *  regex [A-Za-z_][A-Za-z0-9_]*. Results are returned in insertion order.
   *  Does NOT mark anything as read. */
  std::vector<std::string> instances_with(const std::string& field, const std::string& value) const;

  /** Return the names of all parameters that have not yet been read. */
  std::vector<std::string> unread_parameters() const;

 private:
  std::string filename_;
  std::vector<std::string> keys_; /**< insertion-order key list */
  std::map<std::string, std::string> params_;
  mutable std::set<std::string> read_params_;
  bool legacy_ncdm_transmuted_     = false;
  bool single_instance_translated_ = false;

 public:
  /** Invoke @p fn for every parameter in insertion order.
   *  Arguments: parameter name, value string, whether it was read. */
  void for_each(
      const std::function<void(const std::string& name, const std::string& value, bool read)>& fn)
      const;

  /** Parse a single .ini line into name/value.  Returns true when the line
   *  contains a valid key=value pair. */
  static bool parse_line(const std::string& line, std::string& name, std::string& value);

  /** Split a comma-separated value string into trimmed substrings. */
  static std::vector<std::string> split_csv(const std::string& s);

  /** True if @p name is a legal species instance name: [A-Za-z_][A-Za-z0-9_]*. */
  static bool is_instance_name(const std::string& name);
};

// Explicit specialization declarations — definitions are in parser.cpp.
// These prevent implicit instantiation from the primary template in any TU.
template <>
std::optional<int> FileContent::get<int>(const std::string& name) const;
template <>
std::optional<double> FileContent::get<double>(const std::string& name) const;
template <>
std::optional<std::string> FileContent::get<std::string>(const std::string& name) const;
template <>
std::optional<std::vector<double>> FileContent::get<std::vector<double>>(
    const std::string& name) const;
template <>
std::optional<std::vector<int>> FileContent::get<std::vector<int>>(const std::string& name) const;
template <>
std::optional<std::vector<std::string>> FileContent::get<std::vector<std::string>>(
    const std::string& name) const;

// Defined after the specializations, since it uses get<std::string>.
template <class E>
void FileContent::read_choice(const std::string& name,
                              E& choice,
                              std::initializer_list<std::pair<const char*, E>> spellings) const {
  const auto value = get<std::string>(name);
  if (!value) {
    return;
  }
  std::string allowed;
  for (const auto& [spelling, option] : spellings) {
    if (*value == spelling) {
      choice = option;
      return;
    }
    allowed += (allowed.empty() ? "'" : ", '") + std::string(spelling) + "'";
  }
  class_stop_severe("%s = '%s' is not one of %s", name.c_str(), value->c_str(), allowed.c_str());
}

#endif
