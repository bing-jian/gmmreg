#include "golden/golden_cases.h"

#include <vnl/algo/vnl_svd.h>
#include <vnl/vnl_det.h>
#include <vnl/vnl_inverse.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <limits>
#include <sstream>

#include "gmmreg/gmmreg_api.h"
#include "gmmreg/utils/io_utils.h"

namespace gmmreg {
namespace golden {

namespace {

const double kPi = 3.14159265358979323846;

vnl_matrix<double> LoadPoints(const std::string& path) {
  vnl_matrix<double> m;
  if (LoadMatrixFromTxt(path.c_str(), m) <= 0) {
    std::fprintf(stderr, "golden: cannot read %s\n", path.c_str());
  }
  return m;
}

std::vector<std::string> LoadLines(const std::string& path) {
  std::vector<std::string> lines;
  std::ifstream in(path);
  for (std::string line; std::getline(in, line);) lines.push_back(line);
  return lines;
}

Partners LoadPartners(const std::string& path) {
  Partners p;
  std::ifstream in(path);
  for (int row; in >> row;) p.push_back(row);
  return p;
}

// Partners by name: model points whose label ("-" = none) is in the scene.
Partners PartnersByName(const std::vector<std::string>& model,
                        const std::vector<std::string>& scene) {
  std::map<std::string, int> index;
  for (unsigned j = 0; j < scene.size(); ++j)
    if (scene[j] != "-") index[scene[j]] = j;
  Partners p(model.size(), -1);
  for (unsigned i = 0; i < model.size(); ++i) {
    auto it = index.find(model[i]);
    if (it != index.end()) p[i] = it->second;
  }
  return p;
}

// RMS distance of the points from their centroid.
double ShapeScale(const vnl_matrix<double>& x) {
  const unsigned d = x.cols();
  std::vector<double> mean(d, 0);
  for (unsigned i = 0; i < x.rows(); ++i)
    for (unsigned k = 0; k < d; ++k) mean[k] += x(i, k) / x.rows();
  double sum_sq = 0;
  for (unsigned i = 0; i < x.rows(); ++i)
    for (unsigned k = 0; k < d; ++k) sum_sq += (x(i, k) - mean[k]) * (x(i, k) - mean[k]);
  return std::sqrt(sum_sq / x.rows());
}

vnl_matrix<double> Apply(const Mat4& T, const vnl_matrix<double>& x) {
  vnl_matrix<double> y(x.rows(), 3);
  for (unsigned i = 0; i < x.rows(); ++i)
    for (unsigned r = 0; r < 3; ++r)
      y(i, r) = T(r, 0) * x(i, 0) + T(r, 1) * x(i, 1) + T(r, 2) * x(i, 2) + T(r, 3);
  return y;
}

double ElapsedMs(std::chrono::steady_clock::time_point start) {
  return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start)
      .count();
}

}  // namespace

Score ScoreRegistration(const vnl_matrix<double>& transformed, const Case& c) {
  const unsigned d = c.scene.cols();
  double sum_sq = 0, sum_sq_normal = 0;
  int matched = 0, correct = 0;
  const bool normals = c.scene_normals.rows() == c.scene.rows();
  for (unsigned i = 0; i < c.partner.size(); ++i) {
    if (c.partner[i] < 0) continue;
    double best = std::numeric_limits<double>::max();
    int nearest = -1;
    for (unsigned j = 0; j < c.scene.rows(); ++j) {
      double d2 = 0;
      for (unsigned k = 0; k < d; ++k) {
        double t = transformed(i, k) - c.scene(j, k);
        d2 += t * t;
      }
      if (d2 < best) {
        best = d2;
        nearest = j;
      }
      if (int(j) == c.partner[i]) sum_sq += d2;
    }
    correct += (nearest == c.partner[i]);
    ++matched;
    if (normals) {
      const int j = c.partner[i];
      double along = 0;
      for (unsigned k = 0; k < d; ++k)
        along += (transformed(i, k) - c.scene(j, k)) * c.scene_normals(j, k);
      sum_sq_normal += along * along;
    }
  }
  if (matched == 0) return {0, 0};
  return {std::sqrt(sum_sq / matched) / c.scale, double(correct) / matched,
          std::sqrt(sum_sq_normal / matched) / c.scale};
}

double GoldenLambda(const std::string& method) {
  return method.compare(0, 4, "tps_") == 0 ? 0.001 : 0.0;
}

void WriteNonRigidConfig(const std::string& config_path, const std::string& model_path,
                         const std::string& scene_path, const std::string& transformed_path,
                         const std::string& method, const std::string& ctrl_pts_path,
                         bool single_precision, bool gpu) {
  const double lambda = GoldenLambda(method);
  std::ofstream f(config_path);
  f << "[FILES]\n"
    << "model = \"" << model_path << "\"\n"
    << "scene = \"" << scene_path << "\"\n"
    << "transformed_model = \"" << transformed_path << "\"\n";
  if (!ctrl_pts_path.empty()) f << "ctrl_pts = \"" << ctrl_pts_path << "\"\n";
  f << "[GMMREG_OPT]\n"
    << "normalize = 1\n"
    << "level = 4\n"
    << "sigma = [0.3, 0.2, 0.1, 0.05]\n"
    << "lambda = [" << lambda << ", " << lambda << ", " << lambda << ", " << lambda << "]\n"
    << "fix_affine = [0, 0, 0, 0]\n"
    << "max_function_evals = [100, 200, 300, 400]\n";
  // The opt-in keys are written only when set, so versions that predate
  // them (and reject unknown keys) can run these configs too.
  if (single_precision) f << "single_precision = 1\n";
  if (gpu) f << "gpu = 1\n";
  f << "[GMMREG_EM]\n"
    << "normalize = 1\n"
    << "outliers = 1\n"
    << "sigma = 0.5\n"
    << "beta = 1\n"
    << "lambda = 1\n"
    << "anneal = 0.97\n"
    << "tol = 1e-18\n"
    << "emtol = 1e-15\n"
    << "max_iter = 80\n"
    << "max_em_iter = 8\n";
}

RigidSettings LoungeSettings() {
  RigidSettings s;
  s.normalize = 0;
  s.sigma = {0.1, 0.05};
  s.max_function_evals = {20, 20};
  return s;
}

void WriteRigidConfig(const std::string& config_path, const std::string& model_path,
                      const std::string& scene_path, const std::string& transformed_path,
                      bool single_precision, bool gpu, const RigidSettings& settings,
                      const std::string& elapsed_path) {
  std::ofstream f(config_path);
  f << "[FILES]\n"
    << "model = \"" << model_path << "\"\n"
    << "scene = \"" << scene_path << "\"\n"
    << "transformed_model = \"" << transformed_path << "\"\n";
  if (!elapsed_path.empty()) f << "elapsed_time_in_ms = \"" << elapsed_path << "\"\n";
  f << "[GMMREG_OPT]\n"
    << "normalize = " << settings.normalize << "\n"
    << "level = " << settings.sigma.size() << "\n"
    << "sigma = [";
  for (size_t i = 0; i < settings.sigma.size(); ++i) f << (i ? ", " : "") << settings.sigma[i];
  f << "]\n"
    << "max_function_evals = [";
  for (size_t i = 0; i < settings.max_function_evals.size(); ++i)
    f << (i ? ", " : "") << settings.max_function_evals[i];
  f << "]\n";
  if (single_precision) f << "single_precision = 1\n";  // see WriteNonRigidConfig
  if (gpu) f << "gpu = 1\n";
}

RunResult RunCase(const Case& c, const std::string& method, const std::string& prefix,
                  bool single_precision, bool gpu) {
  const std::string config = prefix + ".toml";
  const std::string transformed = "./" + prefix + "_transformed.txt";
  if (c.rigid)
    WriteRigidConfig(config, c.model_path, c.scene_path, transformed, single_precision, gpu);
  else
    WriteNonRigidConfig(config, c.model_path, c.scene_path, transformed, method, c.ctrl_pts_path,
                        single_precision, gpu);
  const auto start = std::chrono::steady_clock::now();
  const int status = gmmreg_api(config.c_str(), method.c_str());
  const double ms = ElapsedMs(start);
  vnl_matrix<double> result;
  const bool read = status == 0 && LoadMatrixFromTxt(transformed.c_str(), result) > 0;
  std::remove(config.c_str());
  std::remove(transformed.c_str());
  if (!read || result.rows() != c.model.rows()) return {false, {0, 0}, ms};
  return {true, ScoreRegistration(result, c), ms};
}

// ── NeuroPAL ────────────────────────────────────────────────────────────────

std::vector<std::pair<std::string, std::string>> NeuroPalTestPairs() {
  return {{"sub-38-YAaDV", "sub-64-YAaDV"},
          {"sub-55-YAaDV", "sub-76-YAaDV"},
          {"sub-7-YAaLR", "sub-70-YAaLR"},
          {"sub-62-YAaLR", "sub-70-YAaLR"}};
}

std::vector<std::pair<std::string, std::string>> NeuroPalAllPairs() {
  const std::vector<std::vector<std::string>> groups = {
      {"sub-38-YAaDV", "sub-55-YAaDV", "sub-56-YAaDV", "sub-64-YAaDV", "sub-76-YAaDV"},
      {"sub-7-YAaLR", "sub-11-YAaLR", "sub-20-YAaLR", "sub-62-YAaLR", "sub-70-YAaLR"}};
  std::vector<std::pair<std::string, std::string>> pairs;
  for (const auto& g : groups)
    for (unsigned i = 0; i < g.size(); ++i)
      for (unsigned j = i + 1; j < g.size(); ++j) pairs.push_back({g[i], g[j]});
  return pairs;
}

std::vector<Case> NeuroPalAcrossWormCases(
    const std::string& data_dir, const std::vector<std::pair<std::string, std::string>>& pairs) {
  const std::string dir = data_dir + "/neuropal_data/";
  std::vector<Case> cases;
  for (const auto& p : pairs) {
    Case c;
    c.group = "neuropal-across";
    c.name = p.first + " -> " + p.second;
    c.model_path = dir + p.first + ".txt";
    c.scene_path = dir + p.second + ".txt";
    c.model = LoadPoints(c.model_path);
    c.scene = LoadPoints(c.scene_path);
    c.partner = PartnersByName(LoadLines(dir + p.first + "_labels.txt"),
                               LoadLines(dir + p.second + "_labels.txt"));
    c.unit = "um";
    cases.push_back(c);
  }
  return cases;
}

std::vector<Case> NeuroPalWithinWormCases(const std::string& data_dir) {
  const std::string dir = data_dir + "/neuropal_data/";
  std::vector<Case> cases;
  for (const char* worm : {"sub-38-YAaDV", "sub-55-YAaDV", "sub-7-YAaLR", "sub-70-YAaLR"}) {
    Case c;
    c.group = "neuropal-within";
    c.name = std::string(worm) + " -> warped copy";
    c.model_path = dir + worm + ".txt";
    c.scene_path = dir + "warps/" + worm + "_warp.txt";
    c.model = LoadPoints(c.model_path);
    c.scene = LoadPoints(c.scene_path);
    c.partner = LoadPartners(dir + "warps/" + worm + "_warp_truth.txt");
    c.unit = "um";
    cases.push_back(c);
  }
  return cases;
}

// ── Synthetic ───────────────────────────────────────────────────────────────

std::vector<std::string> SyntheticDegradations() {
  return {"clean", "noise", "outliers", "missing"};
}

std::vector<Case> SyntheticCases(const std::string& data_dir) {
  const std::vector<std::pair<std::string, std::string>> shapes = {
      {"fish", data_dir + "/fish_data/fish_X.txt"}, {"face", data_dir + "/face_data/face_X.txt"}};
  std::vector<Case> cases;
  for (const auto& shape : shapes) {
    for (const auto& kind : SyntheticDegradations()) {
      const std::string stem = data_dir + "/synthetic_data/" + shape.first + "_" + kind;
      Case c;
      c.group = "synthetic";
      c.name = shape.first + " " + kind;
      c.model_path = shape.second;
      c.scene_path = stem + "_scene.txt";
      c.model = LoadPoints(c.model_path);
      c.scene = LoadPoints(c.scene_path);
      c.partner = LoadPartners(stem + "_truth.txt");
      c.scale = ShapeScale(c.model) / 100;  // report errors in % of the scale
      c.unit = "% of scale";
      cases.push_back(c);
    }
  }
  return cases;
}

// ── Road ────────────────────────────────────────────────────────────────────

std::vector<int> RoadAngles() { return {30, 60, 90}; }

std::vector<Case> RoadCases(const std::string& data_dir) {
  std::vector<Case> cases;
  for (int degrees : RoadAngles()) {
    for (const auto& kind : SyntheticDegradations()) {
      const std::string stem = data_dir + "/road_data/road_" + std::to_string(degrees) + "_" + kind;
      Case c;
      c.group = "road";
      c.name = "road " + std::to_string(degrees) + " " + kind;
      c.model_path = data_dir + "/cmu_road_data.txt";
      c.scene_path = stem + "_scene.txt";
      c.model = LoadPoints(c.model_path);
      c.scene = LoadPoints(c.scene_path);
      c.partner = LoadPartners(stem + "_truth.txt");
      c.scale = ShapeScale(c.model) / 100;
      c.unit = "% of scale";
      c.rigid = true;
      cases.push_back(c);
    }
  }
  return cases;
}

// ── Scaling ─────────────────────────────────────────────────────────────────

std::vector<Case> ScalingCases(const std::string& data_dir) {
  std::vector<Case> cases;
  for (int n : {1000, 5000, 20000}) {
    const std::string stem = data_dir + "/scaling_data/blob_" + std::to_string(n);
    if (!std::ifstream(stem + "_model.txt")) continue;
    Case c;
    c.group = "scaling";
    c.name = "blob " + std::to_string(n);
    c.model_path = stem + "_model.txt";
    c.scene_path = stem + "_scene.txt";
    c.ctrl_pts_path = stem + "_ctrl.txt";
    c.model = LoadPoints(c.model_path);
    c.scene = LoadPoints(c.scene_path);
    c.scene_normals = LoadPoints(stem + "_normals.txt");
    c.partner = LoadPartners(stem + "_truth.txt");
    c.scale = ShapeScale(c.model) / 100;
    c.unit = "% of scale";
    cases.push_back(c);
  }
  return cases;
}

// ── Dragon ──────────────────────────────────────────────────────────────────

std::map<int, Mat4> LoadDragonPoses(const std::string& data_dir) {
  std::map<int, Mat4> poses;
  std::ifstream in(data_dir + "/dragon_data/poses.txt");
  for (std::string line; std::getline(in, line);) {
    std::istringstream row(line);
    int deg;
    row >> deg;
    Mat4 T;
    for (int i = 0; i < 4; ++i)
      for (int j = 0; j < 4; ++j) row >> T(i, j);
    poses[deg] = T;
  }
  return poses;
}

vnl_matrix<double> LoadDragonView(const std::string& data_dir, int degrees) {
  return LoadPoints(data_dir + "/dragon_data/view_" + std::to_string(degrees) + ".txt");
}

Mat3 FitRotation(const vnl_matrix<double>& a, const vnl_matrix<double>& b) {
  double ma[3] = {0, 0, 0}, mb[3] = {0, 0, 0};
  for (unsigned i = 0; i < a.rows(); ++i)
    for (int k = 0; k < 3; ++k) {
      ma[k] += a(i, k) / a.rows();
      mb[k] += b(i, k) / b.rows();
    }
  vnl_matrix<double> H(3, 3, 0.0);  // sum (b_i - mb)(a_i - ma)^T
  for (unsigned i = 0; i < a.rows(); ++i)
    for (int r = 0; r < 3; ++r)
      for (int c = 0; c < 3; ++c) H(r, c) += (b(i, r) - mb[r]) * (a(i, c) - ma[c]);
  vnl_svd<double> svd(H);
  vnl_matrix<double> U = svd.U(), V = svd.V();
  vnl_matrix<double> D(3, 3, 0.0);
  D(0, 0) = D(1, 1) = 1;
  D(2, 2) = vnl_det(Mat3((U * V.transpose()).data_block())) < 0 ? -1 : 1;
  return Mat3((U * D * V.transpose()).data_block());
}

double RotationAngleDegrees(const Mat3& R) {
  double c = (R(0, 0) + R(1, 1) + R(2, 2) - 1) / 2;
  return std::acos(std::max(-1.0, std::min(1.0, c))) * 180 / kPi;
}

double DragonSuccessDegrees() { return 2 * std::acos(0.99) * 180 / kPi; }

namespace {

// Registers the points in model_path to scene_path and scores the first
// model.rows() rows of the result against T_true applied to `model`.
RigidPairResult RunRigidPair(const std::string& model_path, const std::string& scene_path,
                             const vnl_matrix<double>& model, unsigned model_rows,
                             const Mat4& T_true, const std::string& prefix, bool single_precision,
                             bool gpu, const RigidSettings& settings = RigidSettings()) {
  const std::string config = prefix + ".toml";
  const std::string transformed = "./" + prefix + "_transformed.txt";
  const std::string elapsed = "./" + prefix + "_elapsed.txt";
  WriteRigidConfig(config, model_path, scene_path, transformed, single_precision, gpu, settings,
                   elapsed);
  const auto start = std::chrono::steady_clock::now();
  const int status = gmmreg_api(config.c_str(), "rigid");
  const double ms = ElapsedMs(start);
  vnl_matrix<double> result, registration_ms;
  const bool read = status == 0 && LoadMatrixFromTxt(transformed.c_str(), result) > 0;
  const double reg_ms =
      read && LoadMatrixFromTxt(elapsed.c_str(), registration_ms) > 0 ? registration_ms(0, 0) : -1;
  std::remove(config.c_str());
  std::remove(transformed.c_str());
  std::remove(elapsed.c_str());
  if (!read || result.rows() != model_rows) return {false, 180, 1e9, ms, reg_ms};
  result = result.extract(model.rows(), 3);

  Mat3 R_true;
  for (int r = 0; r < 3; ++r)
    for (int c = 0; c < 3; ++c) R_true(r, c) = T_true(r, c);
  const vnl_matrix<double> truth = Apply(T_true, model);
  double sum_sq = 0;
  for (unsigned i = 0; i < model.rows(); ++i)
    for (int k = 0; k < 3; ++k) sum_sq += std::pow(result(i, k) - truth(i, k), 2);
  return {true, RotationAngleDegrees(FitRotation(model, result) * R_true.transpose()),
          1000 * std::sqrt(sum_sq / model.rows()), ms, reg_ms};
}

}  // namespace

DragonResult RunDragonPair(const std::string& data_dir, int a, int b,
                           const std::map<int, Mat4>& poses, const std::string& prefix,
                           bool single_precision, bool gpu) {
  const std::string dir = data_dir + "/dragon_data/";
  const vnl_matrix<double> model = LoadDragonView(data_dir, a);
  const Mat4 T = poses.at(b) * vnl_inverse(poses.at(a));  // a -> world -> b
  return RunRigidPair(dir + "view_" + std::to_string(a) + ".txt",
                      dir + "view_" + std::to_string(b) + ".txt", model, model.rows(), T, prefix,
                      single_precision, gpu);
}

// ── Bunny ───────────────────────────────────────────────────────────────────

std::vector<std::string> BunnyScans() {
  return {"bun000", "bun045", "bun090", "bun180", "bun270", "bun315"};
}

std::map<std::string, Mat4> LoadBunnyPoses(const std::string& data_dir) {
  std::map<std::string, Mat4> poses;
  std::ifstream in(data_dir + "/bunny_data/poses.txt");
  for (std::string line; std::getline(in, line);) {
    std::istringstream row(line);
    std::string scan;
    row >> scan;
    Mat4 T;
    for (int i = 0; i < 4; ++i)
      for (int j = 0; j < 4; ++j) row >> T(i, j);
    poses[scan] = T;
  }
  return poses;
}

vnl_matrix<double> LoadBunnyView(const std::string& data_dir, const std::string& scan) {
  return LoadPoints(data_dir + "/bunny_data/" + scan + ".txt");
}

RigidPairResult RunBunnyPair(const std::string& data_dir, const std::string& a,
                             const std::string& b, const std::map<std::string, Mat4>& poses,
                             const std::string& prefix, double outlier_percent,
                             bool single_precision, bool gpu) {
  const std::string dir = data_dir + "/bunny_data/";
  const vnl_matrix<double> model = LoadBunnyView(data_dir, a);
  const Mat4 T = poses.at(b) * vnl_inverse(poses.at(a));  // a -> world -> b
  std::string model_path = dir + a + ".txt";
  unsigned model_rows = model.rows();
  if (outlier_percent > 0) {
    const vnl_matrix<double> outliers = LoadPoints(dir + "outliers.txt");
    const unsigned k = static_cast<unsigned>(
        std::lround(model.rows() * outlier_percent / (100 - outlier_percent)));
    if (k > outliers.rows()) return {false, 180, 1e9, 0, -1};
    model_path = "./" + prefix + "_model.txt";
    std::ofstream f(model_path);
    f.precision(10);
    for (unsigned i = 0; i < model.rows() + k; ++i) {
      const vnl_matrix<double>& m = i < model.rows() ? model : outliers;
      const unsigned r = i < model.rows() ? i : i - model.rows();
      f << m(r, 0) << " " << m(r, 1) << " " << m(r, 2) << "\n";
    }
    model_rows += k;
  }
  const RigidPairResult r = RunRigidPair(model_path, dir + b + ".txt", model, model_rows, T, prefix,
                                         single_precision, gpu);
  if (outlier_percent > 0) std::remove(model_path.c_str());
  return r;
}

// ── Lounge ──────────────────────────────────────────────────────────────────

std::vector<std::pair<int, int>> LoungeSubsetPairs() {
  std::vector<std::pair<int, int>> pairs;
  for (int n = 1; n < 3000; n += 400) pairs.push_back({n, n + 5});
  return pairs;
}

std::map<int, Mat4> LoadLoungePoses(const std::string& frames_dir) {
  std::map<int, Mat4> poses;
  std::ifstream in(frames_dir + "/poses.txt");
  for (std::string line; std::getline(in, line);) {
    std::istringstream row(line);
    int n;
    if (!(row >> n)) continue;
    Mat4 T;
    for (int i = 0; i < 4; ++i)
      for (int j = 0; j < 4; ++j) row >> T(i, j);
    poses[n] = T;
  }
  return poses;
}

RigidPairResult RunLoungePair(const std::string& frames_dir, int a, int b,
                              const std::map<int, Mat4>& poses, const std::string& prefix,
                              bool single_precision, bool gpu) {
  auto frame = [&](int n) {
    char name[32];
    std::snprintf(name, sizeof name, "/frame_%05d.txt", n);
    return frames_dir + name;
  };
  const vnl_matrix<double> model = LoadPoints(frame(a));
  const Mat4 T = vnl_inverse(poses.at(b)) * poses.at(a);  // camera a -> world -> camera b
  return RunRigidPair(frame(a), frame(b), model, model.rows(), T, prefix, single_precision, gpu,
                      LoungeSettings());
}

}  // namespace golden
}  // namespace gmmreg
