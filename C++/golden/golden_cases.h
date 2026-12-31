// Registration problems with known answers ("golden cases"), and how to run
// and score them. Shared by the accuracy tests (tests/neuropal_test.cc,
// tests/synthetic_test.cc, tests/road_test.cc, tests/dragon_test.cc) and bench_golden.
//
// The data lives under C++/testdata; every function takes the path of that
// folder (`data_dir`), and the READMEs in its subfolders describe the data.

#ifndef GMMREG_GOLDEN_GOLDEN_CASES_H_
#define GMMREG_GOLDEN_GOLDEN_CASES_H_

#include <Eigen/Core>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include "gmmreg/utils/eigen_types.h"

namespace gmmreg {
namespace golden {

// partner[i] is the scene row of model point i, or -1 if it has none.
using Partners = std::vector<int>;

// A registration problem: register `model` to `scene`, whose true
// correspondence is `partner`. Errors are reported in `unit`, after
// dividing by `scale` (1 to keep the data's own units).
struct Case {
  std::string group;  // e.g. "neuropal-within"
  std::string name;   // e.g. "sub-55-YAaDV -> warped copy"
  std::string model_path, scene_path;
  std::string ctrl_pts_path;  // empty: the model's own points
  PointSet<double> model, scene;
  PointSet<double> scene_normals;  // unit surface normals per scene row, or empty
  Partners partner;
  double scale = 1;
  std::string unit;
  bool rigid = false;  // a rigid problem: run with the rigid settings
};

struct Score {
  double rms;          // over model points with a partner, in the case's unit
  double id_accuracy;  // fraction whose nearest scene point is their partner
  // RMS of the error along the partner's surface normal: how far points end
  // up off the scene's surface, ignoring sliding along it. 0 if the case has
  // no normals.
  double normal_rms = 0;
};

// Scores `transformed` (the model after registration) against the case.
Score ScoreRegistration(const PointSet<double>& transformed, const Case& c);

// Registration settings used for all non-rigid golden cases, with the
// model points as control points. The L2/KC methods use four levels,
// sigma 0.3, 0.2, 0.1, 0.05 (the schedule of data/fish_partial.ini), and a
// bending penalty that depends on the method: lambda 0.001 for TPS, 0 for
// GRBF, whose penalty also resists the warp's rotation and scaling. The EM
// methods use the EM settings of data/face.ini. synthetic_data/README.md
// has the measurements behind these choices.
double GoldenLambda(const std::string& method);
// `ctrl_pts_path`, if not empty, replaces the model points as control points.
// `single_precision` and `gpu` set the config keys of those names (see
// data/fish_full.ini).
void WriteNonRigidConfig(const std::string& config_path, const std::string& model_path,
                         const std::string& scene_path, const std::string& transformed_path,
                         const std::string& method, const std::string& ctrl_pts_path = "",
                         bool single_precision = false, bool gpu = false);

// The [GMMREG_OPT] settings of a rigid config. The defaults are those of the
// rigid golden cases (road, dragon and bunny): normalization, four levels,
// sigma 0.5, 0.2, 0.1, 0.05, 100 function evaluations each.
struct RigidSettings {
  int normalize = 1;
  std::vector<double> sigma = {0.5, 0.2, 0.1, 0.05};
  std::vector<int> max_function_evals = {100, 100, 100, 100};
};
// The settings of expts/lounge.ini, which docs/lounge_results.md used: no
// normalization, sigma 0.1 then 0.05 (metres), 20 function evaluations each.
RigidSettings LoungeSettings();

// Writes a rigid config. If elapsed_path is not empty, the registration
// writes its own time (in milliseconds) there.
void WriteRigidConfig(const std::string& config_path, const std::string& model_path,
                      const std::string& scene_path, const std::string& transformed_path,
                      bool single_precision = false, bool gpu = false,
                      const RigidSettings& settings = RigidSettings(),
                      const std::string& elapsed_path = "");

struct RunResult {
  bool ok;  // gmmreg_api returned 0 and wrote a result of the right size
  Score score;
  double elapsed_ms;  // wall time of the gmmreg_api call
};

// Runs `method` on `c`, with the rigid settings if `c.rigid` and the
// non-rigid ones otherwise, using `prefix` for the temporary config and
// result files (removed afterwards), and single precision at the coarse levels
// if `single_precision`, or the GPU there if `gpu`.
RunResult RunCase(const Case& c, const std::string& method, const std::string& prefix,
                  bool single_precision = false, bool gpu = false);

// NeuroPAL worms (neuropal_data/). Errors in micrometres.
std::vector<Case> NeuroPalWithinWormCases(const std::string& data_dir);
std::vector<Case> NeuroPalAcrossWormCases(
    const std::string& data_dir, const std::vector<std::pair<std::string, std::string>>& pairs);
// The 4 pairs the tests use (two per orientation group), and all 20
// same-orientation pairs.
std::vector<std::pair<std::string, std::string>> NeuroPalTestPairs();
std::vector<std::pair<std::string, std::string>> NeuroPalAllPairs();

// Synthetic warps of the fish and face (synthetic_data/). Errors as a
// percentage of the model's scale (RMS distance from its centroid).
std::vector<Case> SyntheticCases(const std::string& data_dir);
std::vector<std::string> SyntheticDegradations();  // clean, noise, outliers, missing

// The CMU road (road_data/): rigid copies rotated by 30, 60 and 90 degrees,
// each with the four synthetic degradations. Rigid only; errors in % of the
// road's scale.
std::vector<int> RoadAngles();
std::vector<Case> RoadCases(const std::string& data_dir);

// Large synthetic 3D cases for timing (scaling_data/): a bumpy sphere at
// each size, under one smooth warp, with a 5 x 5 x 5 grid of control
// points. Not committed: make_scaling.py writes them, and only the sizes
// whose files exist are returned. Errors in % of the model's scale.
std::vector<Case> ScalingCases(const std::string& data_dir);

// Dragon scans (dragon_data/): rigid only.
using Mat3 = Eigen::Matrix3d;
using Mat4 = Eigen::Matrix4d;
// Use this instead of Mat4::inverse(), which is wrong in Eigen 3.4.0 (Ubuntu
// 24.04's) when compiled with -ffast-math.
Mat4 InversePose(const Mat4& pose);
std::map<int, Mat4> LoadDragonPoses(const std::string& data_dir);
PointSet<double> LoadDragonView(const std::string& data_dir, int degrees);

// The rotation that best maps a (centred) onto b (centred).
Mat3 FitRotation(const PointSet<double>& a, const PointSet<double>& b);
double RotationAngleDegrees(const Mat3& R);
// The paper's success criterion: cos(error / 2) > 0.99, about 16.22 degrees.
double DragonSuccessDegrees();

struct RigidPairResult {
  bool ok;
  double rotation_error;   // degrees
  double rms;              // millimetres, transformed model vs. true positions
  double elapsed_ms;       // wall time of the gmmreg_api call
  double registration_ms;  // the registration alone, as gmmreg times it
};
using DragonResult = RigidPairResult;

// Rigidly registers view `a` to view `b` with the rigid settings.
DragonResult RunDragonPair(const std::string& data_dir, int a, int b,
                           const std::map<int, Mat4>& poses, const std::string& prefix,
                           bool single_precision = false, bool gpu = false);

// Bunny scans (bunny_data/): rigid only. Scans are named by their nominal
// turntable angle (bun000, bun045, bun090, bun180, bun270, bun315); poses
// use the dragon's convention (world into scan frame).
std::vector<std::string> BunnyScans();
std::map<std::string, Mat4> LoadBunnyPoses(const std::string& data_dir);
PointSet<double> LoadBunnyView(const std::string& data_dir, const std::string& scan);

// Rigidly registers scan `a` to scan `b` with the rigid settings. With
// outlier_percent > 0 the model is scan a plus enough rows of outliers.txt
// (uniform in bun000's bounding box) to make up that percentage of all its
// points; errors are measured on scan a's own points. outliers.txt has as
// many rows as bun000, so up to 50% with a = bun000.
RigidPairResult RunBunnyPair(const std::string& data_dir, const std::string& a,
                             const std::string& b, const std::map<std::string, Mat4>& poses,
                             const std::string& prefix, double outlier_percent = 0,
                             bool single_precision = false, bool gpu = false);

// Lounge frames (lounge_data/): rigid only. frames_dir is the committed
// subset (lounge_data/) or every frame (lounge_data/all/, written by
// make_lounge.py --all). Poses are camera to world.
std::vector<std::pair<int, int>> LoungeSubsetPairs();  // as in make_lounge.py
std::map<int, Mat4> LoadLoungePoses(const std::string& frames_dir);

// Rigidly registers frame a to frame b with LoungeSettings().
RigidPairResult RunLoungePair(const std::string& frames_dir, int a, int b,
                              const std::map<int, Mat4>& poses, const std::string& prefix,
                              bool single_precision = false, bool gpu = false);

}  // namespace golden
}  // namespace gmmreg

#endif  // GMMREG_GOLDEN_GOLDEN_CASES_H_
