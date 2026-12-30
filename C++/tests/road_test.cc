// Rigid 2D accuracy tests on the CMU road (testdata/road_data, see its
// README): the road rotated by 30, 60 and 90 degrees and shifted, each with
// one degradation of the scene: clean, noise, outliers (50% extra points),
// missing (a quarter removed).
//
// The score is the RMS error from each transformed model point to its
// partner, as a percentage of the road's scale (RMS distance from its
// centroid). ID accuracy isn't checked: points along the road's main line
// are closer together (0.7% of scale) than the noise (4.2%).
//
// The thresholds are this code's results with a margin: they catch changes
// that make registration worse.

#include <gtest/gtest.h>
#include <vnl/vnl_matrix.h>

#include <cmath>
#include <cstdio>
#include <map>
#include <string>
#include <vector>

#include "gmmreg/utils/io_utils.h"
#include "golden/golden_cases.h"

namespace {

using gmmreg::golden::Case;

constexpr char kDataDir[] = ".";  // tests run in C++/testdata

// Measured RMS (% of scale, 2026-12-20) and the limit for each case. The
// noise cases sit at the noise level itself (3% per coordinate, 4.2% per
// point). In the 60 and 90 degree missing cases the removed quarter is the
// end of the road's main line, and the cost is lower with the model slid
// 0.19 x scale along the line than at the truth, at every sigma: these
// cases record that answer.
const std::map<std::string, double> kMaxRms = {
    {"road 30 clean", 0.1},      // 0.00
    {"road 30 noise", 4.81},     // 4.31
    {"road 30 outliers", 0.3},   // 0.05
    {"road 30 missing", 1.62},   // 1.12
    {"road 60 clean", 0.1},      // 0.00
    {"road 60 noise", 4.78},     // 4.28
    {"road 60 outliers", 0.3},   // 0.07
    {"road 60 missing", 20.15},  // 19.65
    {"road 90 clean", 0.1},      // 0.00
    {"road 90 noise", 4.68},     // 4.18
    {"road 90 outliers", 0.3},   // 0.05
    {"road 90 missing", 20.15},  // 19.65
};

TEST(RoadTest, RigidMeetsAccuracyThresholds) {
  const std::vector<Case> cases = gmmreg::golden::RoadCases(kDataDir);
  ASSERT_EQ(cases.size(), kMaxRms.size());
  for (const Case& c : cases) {
    const auto r = gmmreg::golden::RunCase(c, "rigid", "road_rigid");
    ASSERT_TRUE(r.ok) << "rigid failed on " << c.name;
    std::printf("  %-18s RMS %6.2f%%\n", c.name.c_str(), r.score.rms);
    EXPECT_LE(r.score.rms, kMaxRms.at(c.name)) << c.name;
  }
}

// Rigid registration recovers rotations up to 90 degrees and turns the road
// the wrong way round from about 105 degrees (road_data/README.md). If the
// 120 or 180 degree case starts passing, the capture range has grown:
// update the README and this test.
TEST(RoadTest, CaptureRange) {
  vnl_matrix<double> road;
  ASSERT_GT(gmmreg::LoadMatrixFromTxt("cmu_road_data.txt", road), 0);
  double cx = 0, cy = 0;
  for (unsigned i = 0; i < road.rows(); ++i) {
    cx += road(i, 0) / road.rows();
    cy += road(i, 1) / road.rows();
  }
  for (int degrees : {90, 120, 180}) {
    const double t = degrees * 3.14159265358979323846 / 180;
    vnl_matrix<double> scene(road.rows(), 2);
    for (unsigned i = 0; i < road.rows(); ++i) {
      const double x = road(i, 0) - cx, y = road(i, 1) - cy;
      scene(i, 0) = std::cos(t) * x - std::sin(t) * y + cx;
      scene(i, 1) = std::sin(t) * x + std::cos(t) * y + cy;
    }
    const std::string scene_path = "road_capture_" + std::to_string(degrees) + ".txt";
    gmmreg::SaveMatrixToAsciiFile(scene_path.c_str(), scene);
    Case c = gmmreg::golden::RoadCases(kDataDir)[0];
    c.name = "road rotated " + std::to_string(degrees);
    c.scene_path = "./" + scene_path;
    c.scene = scene;
    c.partner.resize(road.rows());
    for (unsigned i = 0; i < road.rows(); ++i) c.partner[i] = i;
    const auto r = gmmreg::golden::RunCase(c, "rigid", "road_capture");
    std::remove(scene_path.c_str());
    ASSERT_TRUE(r.ok) << c.name;
    std::printf("  %-18s RMS %6.2f%%\n", c.name.c_str(), r.score.rms);
    if (degrees <= 90)
      EXPECT_LT(r.score.rms, 0.1) << c.name;
    else
      EXPECT_GT(r.score.rms, 100) << c.name << ": recovered, see the comment above";
  }
}

TEST(RoadData, TruthIsConsistent) {
  for (const Case& c : gmmreg::golden::RoadCases(kDataDir)) {
    ASSERT_EQ(c.partner.size(), c.model.rows()) << c.name;
    std::vector<bool> used(c.scene.rows(), false);
    int with_partner = 0;
    for (int row : c.partner) {
      if (row < 0) continue;
      ASSERT_LT(row, int(c.scene.rows())) << c.name;
      EXPECT_FALSE(used[row]) << c.name << ": scene row " << row << " used twice";
      used[row] = true;
      ++with_partner;
    }
    if (c.name.find("missing") == std::string::npos)
      EXPECT_EQ(with_partner, int(c.model.rows())) << c.name;
    else
      EXPECT_EQ(with_partner, int(c.model.rows()) - int(c.model.rows()) / 4) << c.name;
  }
}

}  // namespace
