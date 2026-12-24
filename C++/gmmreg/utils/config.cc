#include "gmmreg/utils/config.h"

#include <algorithm>
#include <cctype>
#include <cerrno>
#include <climits>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <set>
#include <sstream>
#include <utility>

#define TOML_EXCEPTIONS 1
#include "third_party/toml.hpp"

namespace gmmreg {

namespace {

// Every section and key gmmreg reads. TOML configs may only use these, so a
// misspelled key is reported instead of silently falling back to a default.
// Add new keys here when adding a new config read.
const std::map<std::string, std::set<std::string>>& KnownKeys() {
  static const std::map<std::string, std::set<std::string>> kKnown = {
      {"FILES",
       {"model", "scene", "ctrl_pts", "source", "init_affine", "init_tps",
        "init_params", "init_grbf", "transformed_model", "transformed_source",
        "final_rigid", "final_rigid_matrix", "final_affine", "final_tps",
        "final_params", "final_grbf", "elapsed_time_in_ms", "output_json"}},
      {"GMMREG_OPT",
       {"normalize", "level", "sigma", "max_function_evals", "lambda",
        "fix_affine", "beta", "init_rigid", "single_precision", "gpu"}},
      {"GMMREG_EM",
       {"normalize", "sigma", "lambda", "beta", "anneal", "emtol", "tol",
        "outliers", "max_iter", "max_em_iter"}},
      {"CORRESPONDENCE",
       {"num_of_thresholds", "min_threshold", "max_threshold",
        "matched_pairs"}},
  };
  return kKnown;
}

std::string Trim(const std::string& s) {
  size_t b = 0, e = s.size();
  while (b < e && std::isspace(static_cast<unsigned char>(s[b]))) ++b;
  while (e > b && std::isspace(static_cast<unsigned char>(s[e - 1]))) --e;
  return s.substr(b, e - b);
}

bool EndsWithIgnoreCase(const std::string& s, const std::string& suffix) {
  if (s.size() < suffix.size()) return false;
  return std::equal(suffix.rbegin(), suffix.rend(), s.rbegin(),
                    [](char a, char b) {
                      return std::tolower(static_cast<unsigned char>(a)) ==
                             std::tolower(static_cast<unsigned char>(b));
                    });
}

// Formats a TOML value the way the same value is written in an INI file.
// Returns false for value types gmmreg configs don't use (dates, tables).
bool RenderValue(const toml::node& node, std::string* out) {
  char buf[64];
  if (auto s = node.as_string()) {
    *out = s->get();
  } else if (auto i = node.as_integer()) {
    std::snprintf(buf, sizeof(buf), "%lld",
                  static_cast<long long>(i->get()));
    *out = buf;
  } else if (auto f = node.as_floating_point()) {
    // 17 significant digits parse back to exactly the same double.
    std::snprintf(buf, sizeof(buf), "%.17g", f->get());
    *out = buf;
  } else if (auto b = node.as_boolean()) {
    *out = b->get() ? "1" : "0";
  } else if (auto a = node.as_array()) {
    std::string joined;
    for (const toml::node& elem : *a) {
      if (elem.is_array() || elem.is_table()) return false;
      std::string v;
      if (!RenderValue(elem, &v)) return false;
      if (!joined.empty()) joined += ' ';
      joined += v;
    }
    *out = joined;
  } else {
    return false;
  }
  return true;
}

std::string Where(const std::string& path, const toml::source_region& src) {
  std::ostringstream os;
  os << path;
  if (src.begin.line > 0) os << ":" << src.begin.line << ":" << src.begin.column;
  return os.str();
}

void SetError(std::string* error, const std::string& message) {
  if (error) *error = message;
}

}  // namespace

Config::Format Config::FormatOf(const std::string& path) {
  return EndsWithIgnoreCase(path, ".toml") ? Format::kToml : Format::kIni;
}

std::unique_ptr<Config> Config::Load(const std::string& path,
                                     std::string* error) {
  return FormatOf(path) == Format::kToml ? ParseToml(path, false, error)
                                         : ParseIni(path, error);
}

// INI: "[SECTION]" headers, "key = value" lines, '#' or ';' comment lines.
// Keys and values are trimmed; the value is everything after the first '='.
// The first occurrence of a key in a section wins, as with the old reader.
std::unique_ptr<Config> Config::ParseIni(const std::string& path,
                                         std::string* error) {
  std::ifstream in(path);
  if (!in) {
    SetError(error, path + ": cannot open config file");
    return nullptr;
  }
  auto config = std::unique_ptr<Config>(new Config());
  config->format_ = Format::kIni;
  std::string line, section;
  while (std::getline(in, line)) {
    std::string t = Trim(line);  // also drops a trailing '\r'
    if (t.empty() || t[0] == '#' || t[0] == ';') continue;
    if (t.front() == '[' && t.back() == ']') {
      section = Trim(t.substr(1, t.size() - 2));
      continue;
    }
    size_t eq = t.find('=');
    if (eq == std::string::npos) continue;
    std::string key = Trim(t.substr(0, eq));
    if (key.empty()) continue;
    config->sections_[section].emplace(key, Trim(t.substr(eq + 1)));
  }
  return config;
}

std::unique_ptr<Config> Config::ParseToml(const std::string& path,
                                          bool strict, std::string* error) {
  toml::table root;
  try {
    root = toml::parse_file(path);
  } catch (const toml::parse_error& e) {
    SetError(error, Where(path, e.source()) + ": " +
                        std::string(e.description()));
    return nullptr;
  }
  auto config = std::unique_ptr<Config>(new Config());
  config->format_ = Format::kToml;
  const auto& known = KnownKeys();
  for (const auto& [section_key, section_node] : root) {
    const std::string section(section_key.str());
    const toml::table* table = section_node.as_table();
    if (table == nullptr) {
      SetError(error, Where(path, section_node.source()) + ": '" + section +
                          "' must be a section ([" + section +
                          "]), not a top-level value");
      return nullptr;
    }
    auto known_section = known.find(section);
    if (strict && known_section == known.end()) {
      SetError(error, Where(path, section_node.source()) +
                          ": unknown section [" + section + "]");
      return nullptr;
    }
    for (const auto& [key_key, value_node] : *table) {
      const std::string key(key_key.str());
      if (strict && known_section->second.count(key) == 0) {
        SetError(error, Where(path, value_node.source()) + ": unknown key '" +
                            key + "' in [" + section + "]");
        return nullptr;
      }
      std::string value;
      if (!RenderValue(value_node, &value)) {
        SetError(error, Where(path, value_node.source()) + ": '" + key +
                            "' in [" + section +
                            "] must be a string, number, boolean or a flat "
                            "array of those");
        return nullptr;
      }
      config->sections_[section][key] = value;
    }
  }
  return config;
}

bool Config::Has(const std::string& section, const std::string& key) const {
  auto s = sections_.find(section);
  return s != sections_.end() && s->second.count(key) > 0;
}

std::string Config::GetString(const std::string& section,
                              const std::string& key,
                              const std::string& def) const {
  auto s = sections_.find(section);
  if (s == sections_.end()) return def;
  auto k = s->second.find(key);
  if (k == s->second.end() || k->second.empty()) return def;
  return k->second;
}

int Config::GetInt(const std::string& section, const std::string& key,
                   int def) const {
  std::string v = GetString(section, key);
  if (v.empty()) return def;
  errno = 0;
  char* end = nullptr;
  long n = std::strtol(v.c_str(), &end, 10);
  if (end == v.c_str() || errno == ERANGE || n < INT_MIN || n > INT_MAX) {
    return def;
  }
  return static_cast<int>(n);
}

std::unique_ptr<Config> Config::LoadStrict(const std::string& path,
                                           std::string* error) {
  return FormatOf(path) == Format::kToml ? ParseToml(path, true, error)
                                         : ParseIni(path, error);
}

bool ValidateConfigFile(const char* path, std::string* error) {
  if (path == nullptr || *path == '\0') {
    SetError(error, "no config file given");
    return false;
  }
  return Config::LoadStrict(path, error) != nullptr;
}

std::string GetConfigString(const char* section, const char* key, const char* def,
                            const char* path) {
  std::string value = def ? def : "";
  if (path != nullptr) {
    std::unique_ptr<Config> config = Config::Load(path);
    if (config) value = config->GetString(section, key, value);
  }
  return value;
}

int GetConfigString(const char* section, const char* key, const char* def,
                    char* buffer, int size, const char* path) {
  if (buffer == nullptr || size <= 0) return 0;
  const std::string value = GetConfigString(section, key, def, path);
  size_t n = std::min(value.size(), static_cast<size_t>(size - 1));
  std::memcpy(buffer, value.data(), n);
  buffer[n] = '\0';
  return static_cast<int>(n);
}

int GetConfigInt(const char* section, const char* key, int def,
                 const char* path) {
  if (path == nullptr) return def;
  std::unique_ptr<Config> config = Config::Load(path);
  return config ? config->GetInt(section, key, def) : def;
}

}  // namespace gmmreg
