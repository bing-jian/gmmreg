#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <string>

#include <gtest/gtest.h>

#include "gmmreg/gmmreg_api.h"
#include "gmmreg/utils/io_utils.h"
#include "gmmreg/utils/json_utils.h"

namespace gmmreg {
namespace {

// ── fish_full (2-D) ───────────────────────────────────────────────────────────

class EmTpsFishTest : public ::testing::Test {
protected:
    void TearDown() override {
        std::remove("output.json");
        std::remove("transformed_model.txt");
        std::remove("final_params.txt");
    }
};

TEST_F(EmTpsFishTest, OutputMatchesExpected) {
    ASSERT_EQ(gmmreg_api("fish_full.ini", "em_tps"), 0)
        << "gmmreg_api returned non-zero for fish em_tps";

    std::string actual   = ReadAll("output.json");
    std::string expected = ReadAll("expected_output/fish_full/em_tps.json");
    ASSERT_FALSE(actual.empty())   << "output.json was not created";
    ASSERT_FALSE(expected.empty()) << "expected_output/fish_full/em_tps.json not found";

    auto ap = ParseFlatArray(actual,   "params");
    auto ep = ParseFlatArray(expected, "params");
    ASSERT_EQ(ap.size(), ep.size()) << "params array length mismatch";
    for (size_t i = 0; i < ep.size(); ++i)
        EXPECT_NEAR(ap[i], ep[i], 1e-2) << "params[" << i << "] mismatch";

    auto am = ParseMatrix(actual,   "transformed_model");
    auto em = ParseMatrix(expected, "transformed_model");
    ASSERT_EQ(am.size(), em.size()) << "transformed_model element count mismatch";
    for (size_t i = 0; i < em.size(); ++i)
        EXPECT_NEAR(am[i], em[i], 8.0e-4)
            << "transformed_model flat index " << i << " mismatch";
}

// ── fish_partial (2-D) ───────────────────────────────────────────────────────

class EmTpsFishPartialTest : public ::testing::Test {
protected:
    void TearDown() override {
        std::remove("output.json");
        std::remove("transformed_model.txt");
        std::remove("final_params.txt");
    }
};

TEST_F(EmTpsFishPartialTest, OutputMatchesExpected) {
    ASSERT_EQ(gmmreg_api("fish_partial.ini", "em_tps"), 0)
        << "gmmreg_api returned non-zero for fish_partial em_tps";

    std::string actual   = ReadAll("output.json");
    std::string expected = ReadAll("expected_output/fish_partial/em_tps.json");
    ASSERT_FALSE(actual.empty())   << "output.json was not created";
    ASSERT_FALSE(expected.empty()) << "expected_output/fish_partial/em_tps.json not found";

    auto ap = ParseFlatArray(actual,   "params");
    auto ep = ParseFlatArray(expected, "params");
    ASSERT_EQ(ap.size(), ep.size()) << "params array length mismatch";
    for (size_t i = 0; i < ep.size(); ++i)
        EXPECT_NEAR(ap[i], ep[i], 1e-2) << "params[" << i << "] mismatch";

    auto am = ParseMatrix(actual,   "transformed_model");
    auto em = ParseMatrix(expected, "transformed_model");
    ASSERT_EQ(am.size(), em.size()) << "transformed_model element count mismatch";
    for (size_t i = 0; i < em.size(); ++i)
        EXPECT_NEAR(am[i], em[i], 8.0e-4)
            << "transformed_model flat index " << i << " mismatch";
}

// 'emtol' stops the inner EM loop. With emtol = 1e3 that loop ends after one
// step at each sigma, so the result must differ from the default run.
// (It used to be overwritten before the loop, which then compared against
// 'tol' instead, and the key had no effect.)
TEST_F(EmTpsFishPartialTest, EmtolStopsInnerLoop) {
    ASSERT_EQ(gmmreg_api("fish_partial.ini", "em_tps"), 0);
    const auto default_model = ParseMatrix(ReadAll("output.json"),
                                           "transformed_model");

    std::string config = ReadAll("fish_partial.ini");
    const std::string key = "emtol = 1e-5";
    const size_t pos = config.find(key);
    ASSERT_NE(pos, std::string::npos) << "fish_partial.ini has no '" << key << "'";
    config.replace(pos, key.size(), "emtol = 1e3");
    const char* loose_config = "fish_partial_loose_emtol.ini";
    {
        std::ofstream out(loose_config);
        out << config;
    }
    ASSERT_EQ(gmmreg_api(loose_config, "em_tps"), 0);
    std::remove(loose_config);
    const auto loose_model = ParseMatrix(ReadAll("output.json"),
                                         "transformed_model");

    ASSERT_EQ(loose_model.size(), default_model.size());
    double max_diff = 0;
    for (size_t i = 0; i < default_model.size(); ++i)
        max_diff = std::max(max_diff, std::abs(loose_model[i] - default_model[i]));
    EXPECT_GT(max_diff, 1e-3) << "emtol had no effect on the result";
}

// ── face (3-D) ────────────────────────────────────────────────────────────────

class EmTpsFaceTest : public ::testing::Test {
protected:
    void TearDown() override {
        std::remove("output.json");
        std::remove("transformed_model.txt");
        std::remove("final_params.txt");
    }
};

TEST_F(EmTpsFaceTest, OutputMatchesExpected) {
    ASSERT_EQ(gmmreg_api("face.ini", "em_tps"), 0)
        << "gmmreg_api returned non-zero for face em_tps";

    std::string actual   = ReadAll("output.json");
    std::string expected = ReadAll("expected_output/face/em_tps.json");
    ASSERT_FALSE(actual.empty())   << "output.json was not created";
    ASSERT_FALSE(expected.empty()) << "expected_output/face/em_tps.json not found";

    auto ap = ParseFlatArray(actual,   "params");
    auto ep = ParseFlatArray(expected, "params");
    ASSERT_EQ(ap.size(), ep.size()) << "params array length mismatch";
    for (size_t i = 0; i < ep.size(); ++i)
        EXPECT_NEAR(ap[i], ep[i], 1e-2) << "params[" << i << "] mismatch";

    auto am = ParseMatrix(actual,   "transformed_model");
    auto em = ParseMatrix(expected, "transformed_model");
    ASSERT_EQ(am.size(), em.size()) << "transformed_model element count mismatch";
    for (size_t i = 0; i < em.size(); ++i)
        EXPECT_NEAR(am[i], em[i], 5.0e-3)
            << "transformed_model flat index " << i << " mismatch";
}

}  // namespace
}  // namespace gmmreg
