#include "gmmreg/utils/config.h"

#include <gtest/gtest.h>

#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <string>
#include <vector>

#include "gmmreg/utils/misc_utils.h"

using gmmreg::Config;
using gmmreg::GetConfigDouble;
using gmmreg::GetConfigInt;
using gmmreg::GetConfigString;
using gmmreg::ValidateConfigFile;

namespace {

// Writes `contents` to a file named `name` in the test temp dir.
std::string WriteFile(const std::string& name, const std::string& contents) {
  std::string path = testing::TempDir() + name;
  std::ofstream(path, std::ios::binary) << contents;
  return path;
}

std::string Str(const char* section, const char* key, const char* def, const std::string& path) {
  return GetConfigString(section, key, def ? def : "", path);
}

}  // namespace

// ── INI ──────────────────────────────────────────────────────────────────────

TEST(ConfigIni, ReadsSectionsKeysAndTrimmedValues) {
  std::string p = WriteFile("basic.ini",
                            "# comment\n"
                            "; another comment\n"
                            "[FILES]\n"
                            "model =   ./model.txt  \n"
                            "scene=./scene.txt\n"
                            "[GMMREG_OPT]\n"
                            "sigma =  .3 .2 .1 .05\n"
                            "level = 4\n");
  EXPECT_EQ(Str("FILES", "model", nullptr, p), "./model.txt");
  EXPECT_EQ(Str("FILES", "scene", nullptr, p), "./scene.txt");
  EXPECT_EQ(Str("GMMREG_OPT", "sigma", nullptr, p), ".3 .2 .1 .05");
  EXPECT_EQ(GetConfigInt("GMMREG_OPT", "level", 1, p.c_str()), 4);
}

TEST(ConfigIni, MissingOrEmptyValueGivesDefault) {
  std::string p = WriteFile("empty.ini", "[FILES]\ninit_affine =\n");
  EXPECT_EQ(Str("FILES", "init_affine", "def", p), "def");
  EXPECT_EQ(Str("FILES", "init_affine", nullptr, p), "");
  EXPECT_EQ(Str("FILES", "absent", "def", p), "def");
  EXPECT_EQ(GetConfigInt("FILES", "absent", 42, p.c_str()), 42);
}

// The old reader matched keys by prefix, so "level" also matched "level_x".
TEST(ConfigIni, KeysMatchExactlyNotByPrefix) {
  std::string p = WriteFile("prefix.ini", "[S]\nlevel_x = 9\nlevel = 2\n");
  EXPECT_EQ(GetConfigInt("S", "level", 1, p.c_str()), 2);
  EXPECT_EQ(GetConfigInt("S", "lev", 1, p.c_str()), 1);
}

// The old reader kept searching past the end of a section, so a key missing
// from [A] was taken from a later section.
TEST(ConfigIni, KeysDoNotLeakAcrossSections) {
  std::string p = WriteFile("leak.ini", "[A]\nx = 1\n[B]\nbeta = 3\n");
  EXPECT_EQ(Str("A", "beta", "1", p), "1");
  EXPECT_EQ(Str("B", "beta", "1", p), "3");
}

// The old integer reader copied only digits: "-1" read as 0.
TEST(ConfigIni, NegativeIntegers) {
  std::string p = WriteFile("neg.ini", "[S]\nn = -1\nbad = abc\n");
  EXPECT_EQ(GetConfigInt("S", "n", 5, p.c_str()), -1);
  EXPECT_EQ(GetConfigInt("S", "bad", 5, p.c_str()), 5);
}

// The old reader returned -1, not the default, when the file was missing.
TEST(ConfigIni, MissingFileGivesDefaults) {
  std::string p = testing::TempDir() + "does_not_exist.ini";
  EXPECT_EQ(GetConfigInt("S", "n", 5, p.c_str()), 5);
  EXPECT_EQ(Str("S", "k", "def", p), "def");
  std::string error;
  EXPECT_FALSE(ValidateConfigFile(p.c_str(), &error));
  EXPECT_NE(error.find("cannot open"), std::string::npos) << error;
}

// The old reader overflowed fixed buffers on long values and lines.
TEST(ConfigIni, StringVersionReturnsWholeValue) {
  std::string long_path = "/" + std::string(150, 'a') + "/" + std::string(150, 'b') + "/x.txt";
  std::string p = WriteFile("long_path.ini", "[FILES]\nctrl_pts = " + long_path + "\n");
  EXPECT_EQ(GetConfigString("FILES", "ctrl_pts", "", p), long_path);
  EXPECT_EQ(GetConfigString("FILES", "missing", "", p), "");
  EXPECT_EQ(GetConfigString("FILES", "missing", "def", p), "def");
}

// Read as atof() read the copied string before: a leading number, else 0.
TEST(ConfigIni, Doubles) {
  std::string p = WriteFile("doubles.ini", "[S]\na = 1e-3\nb = -2.5 # note\nc = abc\nd =\n");
  EXPECT_EQ(GetConfigDouble("S", "a", 7, p), 1e-3);
  EXPECT_EQ(GetConfigDouble("S", "b", 7, p), -2.5);
  EXPECT_EQ(GetConfigDouble("S", "c", 7, p), 0);
  EXPECT_EQ(GetConfigDouble("S", "d", 7, p), 7);
  EXPECT_EQ(GetConfigDouble("S", "missing", 7, p), 7);
  EXPECT_EQ(GetConfigDouble("S", "a", 7, ""), 7);
}

TEST(ConfigIni, CrlfAndNoTrailingNewline) {
  std::string p = WriteFile("crlf.ini", "[S]\r\na = 1\r\nb = last");
  EXPECT_EQ(Str("S", "a", nullptr, p), "1");
  EXPECT_EQ(Str("S", "b", nullptr, p), "last");
}

TEST(ConfigIni, FirstOccurrenceWins) {
  std::string p = WriteFile("dup.ini", "[S]\nk = first\nk = second\n");
  EXPECT_EQ(Str("S", "k", nullptr, p), "first");
}

// INI stays lenient: unknown keys are fine, as before.
TEST(ConfigIni, UnknownKeysAreAccepted) {
  std::string p = WriteFile("unknown.ini", "[FILES]\nmodle = x\n");
  std::string error;
  EXPECT_TRUE(ValidateConfigFile(p.c_str(), &error)) << error;
}

// ── TOML ─────────────────────────────────────────────────────────────────────

TEST(ConfigToml, ValuesReadLikeTheEquivalentIni) {
  std::string p = WriteFile("basic.toml",
                            "# comment\n"
                            "[FILES]\n"
                            "model = \"./model.txt\"\n"
                            "init_affine = \"\"\n"
                            "[GMMREG_OPT]\n"
                            "normalize = true\n"
                            "level = 4\n"
                            "sigma = [0.3, 0.2, 0.1, 0.05]\n"
                            "max_function_evals = [100, 200, 300, 400]\n"
                            "lambda = [1, 0.5, 0]\n"
                            "[GMMREG_EM]\n"
                            "tol = 1e-18\n");
  EXPECT_EQ(Str("FILES", "model", nullptr, p), "./model.txt");
  EXPECT_EQ(Str("FILES", "init_affine", "def", p), "def");
  EXPECT_EQ(GetConfigInt("GMMREG_OPT", "normalize", 0, p.c_str()), 1);
  EXPECT_EQ(GetConfigInt("GMMREG_OPT", "level", 1, p.c_str()), 4);
  EXPECT_EQ(Str("GMMREG_OPT", "max_function_evals", nullptr, p), "100 200 300 400");
  EXPECT_EQ(Str("GMMREG_OPT", "lambda", nullptr, p), "1 0.5 0");
  EXPECT_EQ(std::atof(Str("GMMREG_EM", "tol", nullptr, p).c_str()), 1e-18);
  std::string error;
  EXPECT_TRUE(ValidateConfigFile(p.c_str(), &error)) << error;
}

// Floats must come back as exactly the same double, so TOML and INI configs
// give bit-identical registration results.
TEST(ConfigToml, FloatsRoundTripExactly) {
  std::string p = WriteFile("floats.toml", "[GMMREG_OPT]\nsigma = [0.1, 0.05, 0.3, 2.0]\n");
  std::string s = Str("GMMREG_OPT", "sigma", nullptr, p);
  char* cursor = &s[0];
  for (double expected : {0.1, 0.05, 0.3, 2.0}) {
    EXPECT_EQ(std::strtod(cursor, &cursor), expected);
  }
}

// A TOML float is rendered with %.17g, so a small one comes back as, e.g.,
// "1.0000000000000001e-05"; the list parser must keep it in one piece.
TEST(ConfigToml, SmallFloatsInListsParse) {
  std::string p = WriteFile("small.toml", "[GMMREG_OPT]\nsigma = [1e-5, 0.3]\n");
  std::vector<float> v;
  gmmreg::ParseTokens(Str("GMMREG_OPT", "sigma", nullptr, p), gmmreg::kListDelimiters, &v);
  ASSERT_EQ(v.size(), 2u);
  EXPECT_FLOAT_EQ(v[0], 1e-5f);
  EXPECT_FLOAT_EQ(v[1], 0.3f);
}

TEST(ConfigToml, UnknownKeyIsAnErrorWithLineNumber) {
  std::string p = WriteFile("typo.toml", "[GMMREG_OPT]\nlevel = 2\nsigam = [1.0, 0.5]\n");
  std::string error;
  EXPECT_FALSE(ValidateConfigFile(p.c_str(), &error));
  EXPECT_NE(error.find("unknown key 'sigam' in [GMMREG_OPT]"), std::string::npos) << error;
  EXPECT_NE(error.find("typo.toml:3:"), std::string::npos) << error;
  // Reading stays lenient: other keys are still available.
  EXPECT_EQ(GetConfigInt("GMMREG_OPT", "level", 1, p.c_str()), 2);
}

TEST(ConfigToml, UnknownSectionIsAnError) {
  std::string p = WriteFile("section.toml", "[GMMREG_OTP]\nlevel = 2\n");
  std::string error;
  EXPECT_FALSE(ValidateConfigFile(p.c_str(), &error));
  EXPECT_NE(error.find("unknown section [GMMREG_OTP]"), std::string::npos) << error;
}

TEST(ConfigToml, TopLevelValueAndNestedTableAreErrors) {
  std::string error;
  std::string top = WriteFile("top.toml", "level = 2\n");
  EXPECT_FALSE(ValidateConfigFile(top.c_str(), &error));
  EXPECT_NE(error.find("must be a section"), std::string::npos) << error;

  std::string nested = WriteFile("nested.toml", "[GMMREG_OPT]\nsigma = { a = 1 }\n");
  EXPECT_FALSE(ValidateConfigFile(nested.c_str(), &error));
  EXPECT_NE(error.find("flat array"), std::string::npos) << error;

  std::string nested_array = WriteFile("nested_array.toml", "[GMMREG_OPT]\nsigma = [[1, 2]]\n");
  EXPECT_FALSE(ValidateConfigFile(nested_array.c_str(), &error));
}

TEST(ConfigToml, SyntaxErrorReportsLocation) {
  std::string p = WriteFile("syntax.toml", "[GMMREG_OPT]\nsigma = .1\n");
  std::string error;
  EXPECT_FALSE(ValidateConfigFile(p.c_str(), &error));
  EXPECT_NE(error.find("syntax.toml:2:"), std::string::npos) << error;
}

// ── Format selection ─────────────────────────────────────────────────────────

TEST(ConfigFormat, ChosenByExtension) {
  EXPECT_EQ(Config::FormatOf("a/b/config.toml"), Config::Format::kToml);
  EXPECT_EQ(Config::FormatOf("CONFIG.TOML"), Config::Format::kToml);
  EXPECT_EQ(Config::FormatOf("config.ini"), Config::Format::kIni);
  EXPECT_EQ(Config::FormatOf("config.cfg"), Config::Format::kIni);
  EXPECT_EQ(Config::FormatOf("toml"), Config::Format::kIni);
}

// A config rewritten between reads is re-read (no stale cache).
TEST(ConfigFormat, RewrittenFileIsReread) {
  std::string p = WriteFile("rewrite.ini", "[S]\nk = 1\n");
  EXPECT_EQ(GetConfigInt("S", "k", 0, p.c_str()), 1);
  WriteFile("rewrite.ini", "[S]\nk = 2\n");
  EXPECT_EQ(GetConfigInt("S", "k", 0, p.c_str()), 2);
}
