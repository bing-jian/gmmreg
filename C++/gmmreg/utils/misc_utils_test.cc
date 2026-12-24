#include "gmmreg/utils/misc_utils.h"

#include <gtest/gtest.h>

#include <string>
#include <vector>

namespace gmmreg {
namespace {

// ── ParseTokens (float overload) ────────────────────────────────────────────

TEST(ParseTokensFloat, SpaceDelimited) {
  const std::string buf = "1.5 2.5 3.5";
  std::vector<float> v;
  ParseTokens(buf, " ", &v);
  ASSERT_EQ(v.size(), 3u);
  EXPECT_FLOAT_EQ(v[0], 1.5f);
  EXPECT_FLOAT_EQ(v[1], 2.5f);
  EXPECT_FLOAT_EQ(v[2], 3.5f);
}

TEST(ParseTokensFloat, CommaDelimited) {
  const std::string buf = "0.1,0.2,0.3";
  std::vector<float> v;
  ParseTokens(buf, ",", &v);
  ASSERT_EQ(v.size(), 3u);
  EXPECT_FLOAT_EQ(v[0], 0.1f);
  EXPECT_FLOAT_EQ(v[1], 0.2f);
  EXPECT_FLOAT_EQ(v[2], 0.3f);
}

// Multiple delimiter characters: any char in the set acts as a separator
TEST(ParseTokensFloat, MultipleDelimChars) {
  const std::string buf = "1.0 2.0,3.0";
  std::vector<float> v;
  ParseTokens(buf, " ,", &v);
  ASSERT_EQ(v.size(), 3u);
  EXPECT_FLOAT_EQ(v[0], 1.0f);
  EXPECT_FLOAT_EQ(v[1], 2.0f);
  EXPECT_FLOAT_EQ(v[2], 3.0f);
}

// strtok skips leading and consecutive delimiters
TEST(ParseTokensFloat, LeadingAndConsecutiveDelimiters) {
  const std::string buf = "  1.0  2.0  ";
  std::vector<float> v;
  ParseTokens(buf, " ", &v);
  ASSERT_EQ(v.size(), 2u);
  EXPECT_FLOAT_EQ(v[0], 1.0f);
  EXPECT_FLOAT_EQ(v[1], 2.0f);
}

TEST(ParseTokensFloat, SingleToken) {
  const std::string buf = "3.14";
  std::vector<float> v;
  ParseTokens(buf, " ", &v);
  ASSERT_EQ(v.size(), 1u);
  EXPECT_FLOAT_EQ(v[0], 3.14f);
}

TEST(ParseTokensFloat, NegativeValues) {
  const std::string buf = "-1.5 0.0 2.5";
  std::vector<float> v;
  ParseTokens(buf, " ", &v);
  ASSERT_EQ(v.size(), 3u);
  EXPECT_FLOAT_EQ(v[0], -1.5f);
  EXPECT_FLOAT_EQ(v[1], 0.0f);
  EXPECT_FLOAT_EQ(v[2], 2.5f);
}

// Empty string produces no tokens
TEST(ParseTokensFloat, EmptyString) {
  const std::string buf = "";
  std::vector<float> v;
  ParseTokens(buf, " ", &v);
  EXPECT_TRUE(v.empty());
}

// Tokens are appended to an already-populated vector
TEST(ParseTokensFloat, AppendsToExistingVector) {
  const std::string buf = "3.0 4.0";
  std::vector<float> v = {1.0f, 2.0f};
  ParseTokens(buf, " ", &v);
  ASSERT_EQ(v.size(), 4u);
  EXPECT_FLOAT_EQ(v[0], 1.0f);
  EXPECT_FLOAT_EQ(v[1], 2.0f);
  EXPECT_FLOAT_EQ(v[2], 3.0f);
  EXPECT_FLOAT_EQ(v[3], 4.0f);
}

// ── ParseTokens (int overload) ───────────────────────────────────────────────

TEST(ParseTokensInt, SpaceDelimited) {
  const std::string buf = "10 20 30";
  std::vector<int> v;
  ParseTokens(buf, " ", &v);
  ASSERT_EQ(v.size(), 3u);
  EXPECT_EQ(v[0], 10);
  EXPECT_EQ(v[1], 20);
  EXPECT_EQ(v[2], 30);
}

TEST(ParseTokensInt, CommaDelimited) {
  const std::string buf = "1,2,3";
  std::vector<int> v;
  ParseTokens(buf, ",", &v);
  ASSERT_EQ(v.size(), 3u);
  EXPECT_EQ(v[0], 1);
  EXPECT_EQ(v[1], 2);
  EXPECT_EQ(v[2], 3);
}

TEST(ParseTokensInt, NegativeValues) {
  const std::string buf = "-3 0 7";
  std::vector<int> v;
  ParseTokens(buf, " ", &v);
  ASSERT_EQ(v.size(), 3u);
  EXPECT_EQ(v[0], -3);
  EXPECT_EQ(v[1], 0);
  EXPECT_EQ(v[2], 7);
}

TEST(ParseTokensInt, SingleToken) {
  const std::string buf = "42";
  std::vector<int> v;
  ParseTokens(buf, " ", &v);
  ASSERT_EQ(v.size(), 1u);
  EXPECT_EQ(v[0], 42);
}

TEST(ParseTokensInt, EmptyString) {
  const std::string buf = "";
  std::vector<int> v;
  ParseTokens(buf, " ", &v);
  EXPECT_TRUE(v.empty());
}

// ── kListDelimiters (the separators of config list values) ─────────────────

TEST(ListDelimiters, NegativeNumbersAndExponents) {
  std::vector<float> v;
  ParseTokens("1e-3 -0.5, 2.5e+1;\t-4", kListDelimiters, &v);
  ASSERT_EQ(v.size(), 4u);
  EXPECT_FLOAT_EQ(v[0], 1e-3f);
  EXPECT_FLOAT_EQ(v[1], -0.5f);
  EXPECT_FLOAT_EQ(v[2], 25.0f);
  EXPECT_FLOAT_EQ(v[3], -4.0f);
}

TEST(ListDelimiters, SpacesCommasSemicolonsAndTabs) {
  std::vector<int> v;
  ParseTokens(" 100\t200, 300 ;400 ", kListDelimiters, &v);
  EXPECT_EQ(v, (std::vector<int>{100, 200, 300, 400}));
}

}  // namespace
}  // namespace gmmreg
