// Runs the registration methods on the golden cases (data with known answers)
// and reports accuracy and time, so a change can be judged on both.
//
// Usage: bench_golden [options]   (run from C++/testdata, or pass --data_dir)
//   --data_dir DIR     folder holding neuropal_data/, dragon_data/, ... (default .)
//   --groups LIST      comma-separated, from: synthetic, road (rigid copies
//                      of the CMU road, rigid only), neuropal-within,
//                      neuropal-across (the tests' 4 pairs), neuropal-across-all
//                      (all 20 same-orientation pairs), dragon (24/48/72/96
//                      degrees, rigid only), bunny (neighbouring scans both
//                      ways, and bun000 -> bun045 with 0-50% outliers; rigid
//                      only), lounge (frame i to frame i+5 for i = 1..295 of
//                      the Stanford lounge sequence, rigid only), lounge-all
//                      (i = 1..2995; both need lounge_data/make_lounge.py
//                      --all first), scaling (a 3D shape at 1k, 5k and
//                      20k points, one row per method and size; needs
//                      scaling_data/make_scaling.py first)
//                      (default: synthetic,road,neuropal-within,neuropal-across,
//                      dragon,bunny)
//   --methods LIST     comma-separated (default: all 7)
//   --repeat N         run each case N times and report the median time (default 1)
//   --csv FILE         also write one row per case and method (off_surface_rms
//                      is filled in for the scaling group only)
//   --single_precision let the hash grid sum in single precision at every
//                      level but the last (the config key single_precision)
//   --gpu              sum the Gauss transforms on the GPU at every level but
//                      the last (the config key gpu; needs a build with
//                      -DGMMREG_USE_CUDA=ON and a GPU, else the CPU is used)
//   --verbose          keep the registration code's own progress output
//
// Accuracy is deterministic (results don't depend on the thread count), so
// --repeat only matters for timing. Set OMP_NUM_THREADS to choose threads.

#include <fcntl.h>
#include <unistd.h>

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include "golden/golden_cases.h"

namespace {

using gmmreg::golden::Case;
using gmmreg::golden::Mat3;
using gmmreg::golden::Mat4;

// The report goes here; stdout itself is silenced unless --verbose, because
// the registration code prints its progress there.
FILE* out = stdout;

std::vector<std::string> Split(const std::string& s) {
  std::vector<std::string> out;
  std::stringstream ss(s);
  for (std::string item; std::getline(ss, item, ',');)
    if (!item.empty()) out.push_back(item);
  return out;
}

double Median(std::vector<double> v) {
  if (v.empty()) return 0;
  std::sort(v.begin(), v.end());
  const size_t n = v.size();
  return n % 2 ? v[n / 2] : (v[n / 2 - 1] + v[n / 2]) / 2;
}

struct Options {
  std::string data_dir = ".";
  std::vector<std::string> groups = {"synthetic",       "road",   "neuropal-within",
                                     "neuropal-across", "dragon", "bunny"};
  std::vector<std::string> methods = {"rigid",   "tps_l2", "tps_kc", "grbf_l2",
                                      "grbf_kc", "em_tps", "em_grbf"};
  int repeat = 1;
  std::string csv;
  bool verbose = false;
  bool single_precision = false;
  bool gpu = false;
};

bool ParseArgs(int argc, char** argv, Options* o) {
  for (int i = 1; i < argc; ++i) {
    const std::string a = argv[i];
    auto next = [&]() -> const char* { return i + 1 < argc ? argv[++i] : nullptr; };
    const char* v = nullptr;
    if (a == "--data_dir" && (v = next()))
      o->data_dir = v;
    else if (a == "--groups" && (v = next()))
      o->groups = Split(v);
    else if (a == "--methods" && (v = next()))
      o->methods = Split(v);
    else if (a == "--repeat" && (v = next()))
      o->repeat = std::max(1, std::atoi(v));
    else if (a == "--csv" && (v = next()))
      o->csv = v;
    else if (a == "--verbose")
      o->verbose = true;
    else if (a == "--single_precision")
      o->single_precision = true;
    else if (a == "--gpu")
      o->gpu = true;
    else {
      std::fprintf(stderr, "bench_golden: unknown or incomplete option %s\n", a.c_str());
      return false;
    }
  }
  return true;
}

std::vector<Case> CasesFor(const std::string& group, const std::string& data_dir) {
  namespace g = gmmreg::golden;
  if (group == "synthetic") return g::SyntheticCases(data_dir);
  if (group == "road") return g::RoadCases(data_dir);
  if (group == "neuropal-within") return g::NeuroPalWithinWormCases(data_dir);
  if (group == "neuropal-across")
    return g::NeuroPalAcrossWormCases(data_dir, g::NeuroPalTestPairs());
  if (group == "neuropal-across-all")
    return g::NeuroPalAcrossWormCases(data_dir, g::NeuroPalAllPairs());
  return {};
}

// One table row per method, plus a row per case to the CSV. Rigid groups
// (road) run the rigid method only.
void RunCaseGroup(const std::string& group, const Options& o, std::ofstream* csv) {
  const std::vector<Case> cases = CasesFor(group, o.data_dir);
  if (cases.empty()) {
    std::fprintf(stderr, "bench_golden: no cases for group %s\n", group.c_str());
    return;
  }
  std::vector<std::string> methods = o.methods;
  if (cases[0].rigid) {
    const bool has_rigid = std::find(methods.begin(), methods.end(), "rigid") != methods.end();
    methods.assign(has_rigid ? 1 : 0, "rigid");
    if (methods.empty()) return;
  }
  const std::string unit = cases[0].unit;
  std::fprintf(out, "\n### %s (%zu cases; RMS in %s)\n\n", group.c_str(), cases.size(),
               unit.c_str());
  std::fprintf(out,
               "| Method | Mean RMS | Worst RMS | Mean ID accuracy | Lowest ID accuracy "
               "| Failed runs | Median time (ms) | Total time (s) |\n");
  std::fprintf(out, "| --- | --- | --- | --- | --- | --- | --- | --- |\n");
  for (const auto& method : methods) {
    std::vector<double> rms, acc, case_ms;
    int failed = 0;
    double total_ms = 0;
    for (const Case& c : cases) {
      std::vector<double> times;
      gmmreg::golden::RunResult r{};
      for (int k = 0; k < o.repeat; ++k) {
        r = gmmreg::golden::RunCase(c, method, "bench_golden", o.single_precision, o.gpu);
        times.push_back(r.elapsed_ms);
        total_ms += r.elapsed_ms;
      }
      const double ms = Median(times);
      case_ms.push_back(ms);
      if (!r.ok) {
        ++failed;
      } else {
        rms.push_back(r.score.rms);
        acc.push_back(r.score.id_accuracy);
      }
      if (csv)
        *csv << group << "," << c.name << "," << method << "," << (r.ok ? 1 : 0) << ","
             << r.score.rms << "," << r.score.id_accuracy << "," << ms << ",\n";
    }
    double mean_rms = 0, mean_acc = 0;
    for (double x : rms) mean_rms += x / rms.size();
    for (double x : acc) mean_acc += x / acc.size();
    std::fprintf(out, "| %s | %.2f | %.2f | %.1f%% | %.1f%% | %d | %.1f | %.2f |\n", method.c_str(),
                 mean_rms, rms.empty() ? 0 : *std::max_element(rms.begin(), rms.end()),
                 100 * mean_acc, acc.empty() ? 0 : 100 * *std::min_element(acc.begin(), acc.end()),
                 failed, Median(case_ms), total_ms / 1000);
    std::fflush(out);
  }
}

// Scaling: one row per method and size, since the point is how time grows.
void RunScaling(const Options& o, std::ofstream* csv) {
  const std::vector<Case> cases = gmmreg::golden::ScalingCases(o.data_dir);
  if (cases.empty()) {
    std::fprintf(stderr,
                 "bench_golden: no scaling cases; run scaling_data/make_scaling.py first\n");
    return;
  }
  std::fprintf(out,
               "\n### scaling (3D, 5x5x5 grid of control points; RMS in %% of scale; "
               "off-surface RMS counts only the error along the scene's surface normal)\n\n");
  std::fprintf(out,
               "| Method | Points | RMS | Off-surface RMS | Median time (s) |\n"
               "| --- | --- | --- | --- | --- |\n");
  for (const auto& method : o.methods) {
    for (const Case& c : cases) {
      const int n = c.model.rows();
      std::vector<double> times;
      gmmreg::golden::RunResult r{};
      for (int k = 0; k < o.repeat; ++k) {
        r = gmmreg::golden::RunCase(c, method, "bench_golden", o.single_precision, o.gpu);
        times.push_back(r.elapsed_ms);
      }
      const double ms = Median(times);
      char rms[32] = "failed", normal[32] = "-";
      if (r.ok) {
        std::snprintf(rms, sizeof rms, "%.2f", r.score.rms);
        std::snprintf(normal, sizeof normal, "%.2f", r.score.normal_rms);
      }
      std::fprintf(out, "| %s | %d | %s | %s | %.2f |\n", method.c_str(), n, rms, normal,
                   ms / 1000);
      std::fflush(out);
      if (csv)
        *csv << "scaling," << c.name << "," << method << "," << (r.ok ? 1 : 0) << "," << r.score.rms
             << "," << r.score.id_accuracy << "," << ms << "," << r.score.normal_rms << "\n";
    }
  }
}

void RunDragon(const Options& o, std::ofstream* csv) {
  namespace g = gmmreg::golden;
  const auto poses = g::LoadDragonPoses(o.data_dir);
  if (poses.size() != 15) {
    std::fprintf(stderr, "bench_golden: expected 15 dragon poses, found %zu\n", poses.size());
    return;
  }
  std::fprintf(out,
               "\n### dragon (rigid; 15 pairs per separation; "
               "success = rotation error < %.2f deg)\n\n",
               g::DragonSuccessDegrees());
  std::fprintf(out,
               "| Separation | Succeeded | Mean error of successes (deg) "
               "| Median RMS of successes (mm) | Median time (ms) | Total time (s) |\n");
  std::fprintf(out, "| --- | --- | --- | --- | --- | --- |\n");
  for (int sep : {24, 48, 72, 96}) {
    int successes = 0;
    double sum_err = 0, total_ms = 0;
    std::vector<double> rms, case_ms;
    for (const auto& kv : poses) {
      const int a = kv.first, b = (a + sep) % 360;
      std::vector<double> times;
      g::DragonResult r{};
      for (int k = 0; k < o.repeat; ++k) {
        r = g::RunDragonPair(o.data_dir, a, b, poses, "bench_golden", o.single_precision, o.gpu);
        times.push_back(r.elapsed_ms);
        total_ms += r.elapsed_ms;
      }
      case_ms.push_back(Median(times));
      const bool ok = r.ok && r.rotation_error < g::DragonSuccessDegrees();
      if (ok) {
        ++successes;
        sum_err += r.rotation_error;
        rms.push_back(r.rms);
      }
      if (csv)
        *csv << "dragon-" << sep << "," << a << " -> " << b << ",rigid," << (r.ok ? 1 : 0) << ","
             << r.rms << "," << r.rotation_error << "," << Median(times) << ",\n";
    }
    char mean_err[32] = "-", median_rms[32] = "-";
    if (successes) {
      std::snprintf(mean_err, sizeof mean_err, "%.2f", sum_err / successes);
      std::snprintf(median_rms, sizeof median_rms, "%.2f", Median(rms));
    }
    std::fprintf(out, "| %d° | %d/15 | %s | %s | %.1f | %.2f |\n", sep, successes, mean_err,
                 median_rms, Median(case_ms), total_ms / 1000);
    std::fflush(out);
  }
}

// One row per case: each neighbouring pair of scans both ways, then
// bun000 -> bun045 with 0-50% uniform outliers added to the model.
void RunBunny(const Options& o, std::ofstream* csv) {
  namespace g = gmmreg::golden;
  const auto poses = g::LoadBunnyPoses(o.data_dir);
  if (poses.size() != 6) {
    std::fprintf(stderr, "bench_golden: expected 6 bunny poses, found %zu\n", poses.size());
    return;
  }
  std::fprintf(out,
               "\n### bunny (rigid; success = rotation error < %.2f deg)\n\n"
               "| Case | True angle (deg) | Rotation error (deg) | RMS (mm) | Median time (ms) |\n"
               "| --- | --- | --- | --- | --- |\n",
               g::DragonSuccessDegrees());
  struct BunnyCase {
    std::string a, b;
    int outlier_percent;
  };
  std::vector<BunnyCase> cases;
  const std::vector<std::string> scans = g::BunnyScans();
  for (size_t i = 0; i < scans.size(); ++i) {
    const std::string &a = scans[i], &b = scans[(i + 1) % scans.size()];
    cases.push_back({a, b, 0});
    cases.push_back({b, a, 0});
  }
  for (int pct : {10, 20, 30, 40, 50}) cases.push_back({"bun000", "bun045", pct});
  for (const auto& c : cases) {
    std::vector<double> times;
    g::RigidPairResult r{};
    for (int k = 0; k < o.repeat; ++k) {
      r = g::RunBunnyPair(o.data_dir, c.a, c.b, poses, "bench_golden", c.outlier_percent,
                          o.single_precision, o.gpu);
      times.push_back(r.elapsed_ms);
    }
    const Mat4 T = poses.at(c.b) * gmmreg::golden::InversePose(poses.at(c.a));
    Mat3 R;
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j) R(i, j) = T(i, j);
    std::string name = c.a + " -> " + c.b;
    if (c.outlier_percent) name += " (" + std::to_string(c.outlier_percent) + "% outliers)";
    const bool ok = r.ok && r.rotation_error < g::DragonSuccessDegrees();
    std::fprintf(out, "| %s | %.1f | %.2f%s | %.2f | %.1f |\n", name.c_str(),
                 g::RotationAngleDegrees(R), r.rotation_error, ok ? "" : " (failed)", r.rms,
                 Median(times));
    std::fflush(out);
    if (csv)
      *csv << "bunny," << name << ",rigid," << (r.ok ? 1 : 0) << "," << r.rms << ","
           << r.rotation_error << "," << Median(times) << ",\n";
  }
}

// Frame i to frame i + 5 with the settings of docs/lounge_results.md, for
// i = 1..295 (lounge) or 1..2995 (lounge-all), and the statistics that
// document reports.
void RunLounge(const std::string& group, const Options& o, std::ofstream* csv) {
  namespace g = gmmreg::golden;
  const std::string dir = o.data_dir + "/lounge_data/all";
  const auto poses = g::LoadLoungePoses(dir);
  if (poses.size() != 3000) {
    std::fprintf(stderr,
                 "bench_golden: %s needs lounge_data/make_lounge.py --all (found %zu poses)\n",
                 group.c_str(), poses.size());
    return;
  }
  const int last = group == "lounge" ? 295 : 2995;
  std::vector<double> errors, reg_ms, wall_ms, turns;
  int failed = 0;
  for (int a = 1; a <= last; ++a) {
    const int b = a + 5;
    std::vector<double> times;
    g::RigidPairResult r{};
    for (int k = 0; k < o.repeat; ++k) {
      r = g::RunLoungePair(dir, a, b, poses, "bench_golden", o.single_precision, o.gpu);
      times.push_back(r.registration_ms);
    }
    const Mat4 T = gmmreg::golden::InversePose(poses.at(b)) * poses.at(a);
    Mat3 R;
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j) R(i, j) = T(i, j);
    turns.push_back(g::RotationAngleDegrees(R));
    if (!r.ok) {
      ++failed;
    } else {
      errors.push_back(r.rotation_error);
      reg_ms.push_back(Median(times));
      wall_ms.push_back(r.elapsed_ms);
    }
    if (csv)
      *csv << group << "," << a << " -> " << b << ",rigid," << (r.ok ? 1 : 0) << "," << r.rms << ","
           << r.rotation_error << "," << Median(times) << ",\n";
  }
  auto stats = [](const std::vector<double>& v, const char* name) {
    double sum = 0;
    for (double x : v) sum += x;
    std::fprintf(out, "| %s | %.2f | %.2f | %.2f | %.2f |\n", name, v.empty() ? 0 : sum / v.size(),
                 v.empty() ? 0 : *std::min_element(v.begin(), v.end()),
                 v.empty() ? 0 : *std::max_element(v.begin(), v.end()), Median(v));
  };
  std::fprintf(out,
               "\n### %s (rigid; frame i to i+5 for i = 1..%d; %d pairs failed to run)\n\n"
               "| Metric | Avg | Min | Max | Median |\n| --- | --- | --- | --- | --- |\n",
               group.c_str(), last, failed);
  stats(errors, "Rotation error (deg)");
  stats(reg_ms, "Registration time per pair (ms)");
  stats(wall_ms, "Wall time per pair, with file I/O (ms)");
  stats(turns, "True camera rotation (deg)");
  std::fflush(out);
}

}  // namespace

int main(int argc, char** argv) {
  Options o;
  if (!ParseArgs(argc, argv, &o)) return 2;
  std::ofstream csv_file;
  std::ofstream* csv = nullptr;
  if (!o.csv.empty()) {
    csv_file.open(o.csv);
    csv_file << "group,case,method,ok,rms,id_accuracy_or_rotation_error,time_ms,"
                "off_surface_rms\n";
    csv = &csv_file;
  }
  if (!o.verbose) {
    std::fflush(stdout);
    out = fdopen(dup(STDOUT_FILENO), "w");
    const int null_fd = open("/dev/null", O_WRONLY);
    if (out == nullptr || null_fd < 0) return 1;
    dup2(null_fd, STDOUT_FILENO);
    close(null_fd);
  }
  const char* threads = std::getenv("OMP_NUM_THREADS");
  std::fprintf(out, "## gmmreg golden benchmark\n\nOMP_NUM_THREADS=%s, repeat=%d\n",
               threads ? threads : "(unset)", o.repeat);
  for (const auto& group : o.groups) {
    if (group == "dragon")
      RunDragon(o, csv);
    else if (group == "bunny")
      RunBunny(o, csv);
    else if (group == "lounge" || group == "lounge-all")
      RunLounge(group, o, csv);
    else if (group == "scaling")
      RunScaling(o, csv);
    else
      RunCaseGroup(group, o, csv);
  }
  std::cout.flush();
  std::fflush(out);
  return 0;
}
