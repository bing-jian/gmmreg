// A TOML config and its INI original (converted by tools/ini_to_toml.py) must
// give identical registration results, for every method on every test config.

#include <gtest/gtest.h>

#include <cstdio>
#include <fstream>
#include <sstream>
#include <string>
#include <tuple>

#include "gmmreg/gmmreg_api.h"
#include "gmmreg/utils/config.h"

namespace {

// Output JSON without the run-time fields, which differ from run to run.
std::string ResultWithoutTimings(const std::string& path) {
  std::ifstream in(path);
  std::ostringstream out;
  std::string line;
  while (std::getline(in, line)) {
    if (line.find("_time_in_ms") == std::string::npos) out << line << '\n';
  }
  return out.str();
}

std::string RunAndRead(const std::string& config, const std::string& method) {
  auto parsed = gmmreg::Config::Load(config);
  if (!parsed) return "<cannot read " + config + ">";
  std::string output = parsed->GetString("FILES", "output_json");
  if (output.empty()) return "<no output_json in " + config + ">";
  std::remove(output.c_str());
  if (gmmreg_api(config.c_str(), method.c_str()) != 0) return "<run failed>";
  std::string result = ResultWithoutTimings(output);
  std::remove(output.c_str());
  // Remove the other output files the run wrote, as the other tests do.
  for (const char* key : {"transformed_model", "final_rigid", "final_affine", "final_tps",
                          "final_params", "final_grbf"}) {
    std::string file = parsed->GetString("FILES", key);
    if (!file.empty()) std::remove(file.c_str());
  }
  return result;
}

class IniTomlEquivalence : public ::testing::TestWithParam<std::tuple<std::string, std::string>> {};

TEST_P(IniTomlEquivalence, SameResult) {
  const auto& [config, method] = GetParam();
  std::string ini = RunAndRead(config + ".ini", method);
  std::string toml = RunAndRead(config + ".toml", method);
  ASSERT_FALSE(ini.empty());
  ASSERT_NE(ini.front(), '<') << ini;
  EXPECT_EQ(ini, toml) << config << " / " << method;
}

INSTANTIATE_TEST_SUITE_P(AllMethods, IniTomlEquivalence,
                         ::testing::Combine(::testing::Values("fish_full", "fish_partial", "face"),
                                            ::testing::Values("tps_l2", "tps_kc", "grbf_l2",
                                                              "grbf_kc", "em_tps", "em_grbf")),
                         [](const auto& info) {
                           return std::get<0>(info.param) + "_" + std::get<1>(info.param);
                         });

// A TOML config with a misspelled key is rejected before registration runs.
TEST(ConfigValidation, ApiRejectsUnknownTomlKey) {
  const char* path = "bad_key_for_test.toml";
  std::ofstream(path) << "[FILES]\nmodle = \"./fish_data/fish_X.txt\"\n";
  EXPECT_NE(gmmreg_api(path, "tps_l2"), 0);
  std::remove(path);
}

}  // namespace
