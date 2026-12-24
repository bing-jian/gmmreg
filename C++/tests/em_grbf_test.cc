#include <cstdio>

#include <gtest/gtest.h>

#include "gmmreg/gmmreg_api.h"
#include "gmmreg/utils/io_utils.h"
#include "gmmreg/utils/json_utils.h"

namespace gmmreg {
namespace {

// ── fish_full (2-D) ───────────────────────────────────────────────────────────

class EmGrbfFishTest : public ::testing::Test {
protected:
    void TearDown() override {
        std::remove("output.json");
        std::remove("transformed_model.txt");
        std::remove("final_params.txt");
    }
};

TEST_F(EmGrbfFishTest, OutputMatchesExpected) {
    ASSERT_EQ(gmmreg_api("fish_full.ini", "em_grbf"), 0)
        << "gmmreg_api returned non-zero for fish em_grbf";

    std::string actual   = ReadAll("output.json");
    std::string expected = ReadAll("expected_output/fish_full/em_grbf.json");
    ASSERT_FALSE(actual.empty())   << "output.json was not created";
    ASSERT_FALSE(expected.empty()) << "expected_output/fish_full/em_grbf.json not found";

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

class EmGrbfFishPartialTest : public ::testing::Test {
protected:
    void TearDown() override {
        std::remove("output.json");
        std::remove("transformed_model.txt");
        std::remove("final_params.txt");
    }
};

TEST_F(EmGrbfFishPartialTest, OutputMatchesExpected) {
    ASSERT_EQ(gmmreg_api("fish_partial.ini", "em_grbf"), 0)
        << "gmmreg_api returned non-zero for fish_partial em_grbf";

    std::string actual   = ReadAll("output.json");
    std::string expected = ReadAll("expected_output/fish_partial/em_grbf.json");
    ASSERT_FALSE(actual.empty())   << "output.json was not created";
    ASSERT_FALSE(expected.empty()) << "expected_output/fish_partial/em_grbf.json not found";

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

// ── face (3-D) ────────────────────────────────────────────────────────────────

class EmGrbfFaceTest : public ::testing::Test {
protected:
    void TearDown() override {
        std::remove("output.json");
        std::remove("transformed_model.txt");
        std::remove("final_params.txt");
    }
};

TEST_F(EmGrbfFaceTest, OutputMatchesExpected) {
    ASSERT_EQ(gmmreg_api("face.ini", "em_grbf"), 0)
        << "gmmreg_api returned non-zero for face em_grbf";

    std::string actual   = ReadAll("output.json");
    std::string expected = ReadAll("expected_output/face/em_grbf.json");
    ASSERT_FALSE(actual.empty())   << "output.json was not created";
    ASSERT_FALSE(expected.empty()) << "expected_output/face/em_grbf.json not found";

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
