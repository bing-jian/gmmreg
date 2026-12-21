#ifndef GMMREG_UTILS_CONFIG_H_
#define GMMREG_UTILS_CONFIG_H_

// Configuration files for gmmreg, in TOML or INI format.
//
// The format is chosen by file extension: ".toml" is parsed as TOML (with
// toml++), anything else as INI. Both map to the same model: named sections
// holding key/value pairs, where every value is read back as a string.
//
//   TOML                                  INI
//   [GMMREG_OPT]                          [GMMREG_OPT]
//   sigma = [2.0, 1.0, 0.5, 0.1]          sigma = 2.0 1.0 0.5 0.1
//   normalize = 1                         normalize = 1
//   model = "./model.txt"                 model = ./model.txt
//
// TOML arrays are returned as their elements joined by single spaces, numbers
// in a form that parses back to the same value, and booleans as "1" / "0", so
// callers see exactly what the equivalent INI file gives them.
//
// TOML files are checked strictly by ValidateConfigFile(): unknown sections
// and keys, nested tables and unsupported value types are errors. INI files
// are read leniently, as before, so existing configs keep working.

#include <map>
#include <memory>
#include <string>

namespace gmmreg {

class Config {
 public:
  enum class Format { kIni, kToml };

  // Parses `path`. On failure returns nullptr and, if `error` is non-null,
  // sets it to a message naming the file (and line, where known).
  static std::unique_ptr<Config> Load(const std::string& path,
                                      std::string* error = nullptr);
  // Like Load(), but a TOML file must also pass the strict checks: only
  // known sections and keys, with scalar or flat-array values.
  static std::unique_ptr<Config> LoadStrict(const std::string& path,
                                            std::string* error = nullptr);

  static Format FormatOf(const std::string& path);

  Format format() const { return format_; }
  bool Has(const std::string& section, const std::string& key) const;

  // Returns the value, or `def` if the key is missing or its value is empty.
  std::string GetString(const std::string& section, const std::string& key,
                        const std::string& def = "") const;
  // Parses a leading (possibly signed) integer from the value; returns `def`
  // if the key is missing, empty, or does not start with an integer.
  int GetInt(const std::string& section, const std::string& key,
             int def) const;

 private:
  Format format_ = Format::kIni;
  std::map<std::string, std::map<std::string, std::string>> sections_;

  static std::unique_ptr<Config> ParseIni(const std::string& path,
                                          std::string* error);
  static std::unique_ptr<Config> ParseToml(const std::string& path,
                                           bool strict, std::string* error);
};

// Checks that `path` can be read and, for TOML, that it only uses known
// sections and keys with scalar or array values. Returns false and sets
// `error` otherwise. Call once before reading a config.
bool ValidateConfigFile(const char* path, std::string* error);

// Drop-in replacements for the Windows-style GetPrivateProfileString /
// GetPrivateProfileInt calls used throughout gmmreg. The file is parsed on
// every call (as the old code reread it), so callers that rewrite a config
// between runs always see the current contents. Unlike the old port_ini
// implementation, sections and keys match exactly, copies are bounded by
// `size`, negative integers work, and a missing or unreadable file yields
// the defaults.
//
// Copies at most size - 1 characters of the value (or of `def`, or "" if
// `def` is null) into `buffer`, always NUL-terminated; returns the length
// copied.
int GetConfigString(const char* section, const char* key, const char* def,
                    char* buffer, int size, const char* path);
int GetConfigInt(const char* section, const char* key, int def,
                 const char* path);
// Returns the value (or `def`, or "" if `def` is null) whole, with no length
// limit. Use it for file paths.
std::string GetConfigString(const char* section, const char* key, const char* def,
                            const char* path);

}  // namespace gmmreg

#endif  // GMMREG_UTILS_CONFIG_H_
