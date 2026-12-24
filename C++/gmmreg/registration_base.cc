#include "gmmreg/registration_base.h"

#include <chrono>

#include <assert.h>
#include <fstream>
#include <iostream>

#include "gmmreg/cuda/gauss_transform_cuda.h"
#include "gmmreg/utils/io_utils.h"
#include "gmmreg/utils/json_utils.h"
#include "gmmreg/utils/match_utils.h"
#include "gmmreg/utils/misc_utils.h"
#include "gmmreg/utils/normalization_utils.h"

namespace gmmreg {

namespace {

using Clock = std::chrono::steady_clock;

// Milliseconds since `start`.
double MillisecondsSince(Clock::time_point start) {
  return std::chrono::duration<double, std::milli>(Clock::now() - start)
      .count();
}

}  // namespace


int RegistrationBase::Run(const char* config_file) {
  if (Initialize(config_file) < 0) {
    std::cerr << "Error: cannot read the inputs named in " << config_file << std::endl;
    return -1;
  }
  vnl_vector<double> params;
  const Clock::time_point start = Clock::now();
  StartRegistration(params);
  elapsed_time_in_ms_ = MillisecondsSince(start);
  std::cout << "Registration took " << elapsed_time_in_ms_ << " milliseconds."
      << std::endl;
  SaveResults(config_file, params);
  SaveJsonOutput(config_file, params);
  return 0;
}

int RegistrationBase::Initialize(const char* config_file) {
  if (PrepareInput(config_file) < 0) {
    return -1;
  }
  SetInitParams(config_file);
  PrepareCommonOptions(config_file);
  PrepareOwnOptions(config_file);
  const Clock::time_point start = Clock::now();
  PrepareBasisKernel();
  initialization_time_in_ms_ = MillisecondsSince(start);
  std::cout << "Init took " << initialization_time_in_ms_ << " milliseconds."
      << std::endl;
  return 0;
}

int RegistrationBase::SetModelAndScene(const vnl_matrix<double>& model,
                           const vnl_matrix<double>& scene) {
  if (model.cols() != scene.cols()) return -1;
  model_ = model;
  scene_ = scene;
  m_ = model_.rows();
  d_ = model_.cols();
  s_ = scene_.rows();
  transformed_model_.set_size(m_, d_);
  return 0;
}

void RegistrationBase::BuildTrees() {
  scene_tree_.reset(new NanoflannTree<double>(scene_));
  scene_tree_->tree.buildIndex();
}

int RegistrationBase::Prepare(const RegistrationInput& input) {
  if (input.scales.empty() ||
      input.scales.size() != input.max_func_evals.size()) return -1;
  if (SetModelAndScene(input.model, input.scene) < 0) return -1;

  normalize_ = input.normalize ? 1 : 0;
  if (normalize_) {
    NormalizeModelAndScene();
  }
  BuildTrees();

  if (input.ctrl_pts.rows() > 0) {
    ctrl_pts_ = input.ctrl_pts;
    n_ = ctrl_pts_.rows();
    if (normalize_) {
      Normalize(ctrl_pts_, model_centroid_, model_scale_);
    }
  } else if (NeedsCtrlPts()) {
    // Default: model as ctrl_pts (already normalized above if normalize_).
    SetCtrlPts("");
  }

  level_ = static_cast<unsigned int>(input.scales.size());
  scales_.assign(input.scales.begin(), input.scales.end());
  max_func_evals_.assign(input.max_func_evals.begin(), input.max_func_evals.end());

  PrepareBasisKernel();
  return 0;
}

int RegistrationBase::RunRegistration() {
  vnl_vector<double> params;
  StartRegistration(params);
  if (normalize_) {
    DenormalizeAll();
  }
  return 0;
}

void RegistrationBase::ApplyInitParams(const RegistrationInput& /*input*/) {
  SetInitParams("");  // identity / zero default
}

int RegistrationBase::RunWithData(const RegistrationInput& input) {
  if (Prepare(input) < 0) return -1;
  ApplyInitParams(input);
  return RunRegistration();
}

int RegistrationBase::PrepareInput(const char* config_file) {
  const std::string model_file =
      gmmreg::GetConfigString(common_section_, "model", nullptr, config_file);
  vnl_matrix<double> model;
  if (LoadMatrixFromTxt(model_file.c_str(), model) < 0) {
    return -1;
  }

  const std::string scene_file =
      gmmreg::GetConfigString(common_section_, "scene", nullptr, config_file);
  vnl_matrix<double> scene;
  if (LoadMatrixFromTxt(scene_file.c_str(), scene) < 0) {
    return -1;
  }

  return SetModelAndScene(model, scene);
}

int RegistrationBase::SetCtrlPts(const char* filename) {
  if (strlen(filename) == 0) {
    std::cout << "The control point set is not specified, "
                 "the model points are used as control points." << std::endl;
    ctrl_pts_ = model_;
    n_ = ctrl_pts_.rows();
    return n_;
  } else {
    if (LoadMatrixFromTxt(filename, ctrl_pts_) < 0) {
      return -1;
    }
    assert(ctrl_pts_.cols() == d_);
    n_ = ctrl_pts_.rows();
    return n_;
  }
}

void RegistrationBase::DenormalizeAll() {
  if (normalize_) {
    Denormalize(transformed_model_, scene_centroid_, scene_scale_);
    Denormalize(model_, scene_centroid_, scene_scale_);
    Denormalize(scene_, scene_centroid_, scene_scale_);
  }
}

void RegistrationBase::SaveElapsedTime(const char* config_file) {
  vnl_vector<double> elapsed_time;
  elapsed_time.set_size(1);
  elapsed_time[0] = elapsed_time_in_ms_;
  const std::string elapsed_time_file =
      gmmreg::GetConfigString(this->common_section_, "elapsed_time_in_ms", nullptr, config_file);

  SaveVectorToAsciiFile(elapsed_time_file.c_str(), elapsed_time);
}

void RegistrationBase::SaveTransformed(const char* filename,
    const vnl_vector<double>& params, const char* config_file) {
  std::ofstream outfile(filename, std::ios_base::out);
  PerformTransform(params);
  DenormalizeAll();
  transformed_model_.print(outfile);

  char section_correspondence[256] = "CORRESPONDENCE";
  int num = gmmreg::GetConfigInt(section_correspondence,
                                 "num_of_thresholds", 0, config_file);
  if (num > 0) {
    char s_min[256], s_max[256], s_pairs[256];
    gmmreg::GetConfigString(section_correspondence,
        "min_threshold", NULL, s_min, 255, config_file);
    gmmreg::GetConfigString(section_correspondence,
        "max_threshold", NULL, s_max, 255, config_file);
    gmmreg::GetConfigString(section_correspondence,
        "matched_pairs", NULL, s_pairs, 255, config_file);
    std::ofstream pairs_out(s_pairs, std::ios_base::out);
    double min_threshold, max_threshold, interval;
    min_threshold = atof(s_min);
    max_threshold = atof(s_max);
    if (num == 1) {
      interval = 0.0f;
    } else {
      interval = (max_threshold - min_threshold) / (num - 1);
    }
    //vnl_matrix<double> working_M, working_S;
    vnl_matrix<double> dist;
    vnl_matrix<int> pairs;
    ComputeSquaredDistanceMatrix(transformed_model_, scene_, dist);
    for (int i = 0; i < num; ++i) {
      double threshold  = min_threshold + i * interval;
      // int n_match = find_working_pair(model, scene, transformed_model,
      //                                threshold, working_M, working_S);
      FindNearestPairs<double>(dist, pairs, threshold * threshold);
      //printf("%f : %d\n",threshold, n_match);
      pairs_out << "distance threshold : " << threshold << std::endl;
      pairs_out << "# of matched point pairs : " << pairs.cols() << std::endl;
      int j;
      for (j = 0; j < pairs.cols(); ++j) {
        pairs_out.width(6);
        pairs_out << std::left << pairs(0, j);
      }
      pairs_out << std::endl;
      for (j = 0; j < pairs.cols(); ++j) {
        pairs_out.width(6);
        pairs_out << std::left << pairs(1, j);
      }
      pairs_out << std::endl;
    }
  }
  std::cout << "Please find the transformed model set in "
            << filename << std::endl;
}

void RegistrationBase::PrepareCommonOptions(const char* config_file) {
  normalize_ = gmmreg::GetConfigInt(section_, "normalize", 1, config_file);
  if (normalize_) {
    NormalizeModelAndScene();
    Normalize(ctrl_pts_, model_centroid_, model_scale_);
  }
  BuildTrees();
}

void RegistrationBase::NormalizeModelAndScene() {
  Normalize(model_, model_centroid_, model_scale_);
  Normalize(scene_, scene_centroid_, scene_scale_);
  if (SharedScaleNormalization()) {
    // Rescale the model from its own RMS radius to the scene's.
    model_ *= model_scale_ / scene_scale_;
    model_scale_ = scene_scale_;
  }
}

void RegistrationBase::SaveJsonOutput(const char* config_file,
                          const vnl_vector<double>& params) {
  const std::string json_file =
      gmmreg::GetConfigString(common_section_, "output_json", nullptr, config_file);
  SaveOutputToJson(json_file.c_str(), params, transformed_model_,
                   elapsed_time_in_ms_, initialization_time_in_ms_);
}

void RegistrationBase::MultiScaleOptions(const char* config_file) {
  level_ = gmmreg::GetConfigInt(section_, "level", 1, config_file);
  single_precision_ =
      gmmreg::GetConfigInt(section_, "single_precision", 0, config_file);
  gpu_ = gmmreg::GetConfigInt(section_, "gpu", 0, config_file);
  if (gpu_ && !gmmreg::CudaGaussTransformAvailable()) {
    std::cerr << "gpu = " << gpu_ << " ignored: "
              << "this build has no CUDA path or no CUDA device is present; "
              << "using the CPU." << std::endl;
    gpu_ = 0;
  }
  char s_scale[256] = {0}, s_func_evals[256] = {0};
  char delims[] = " -,;";
  gmmreg::GetConfigString(section_, "sigma", NULL, s_scale, 255, config_file);
  utils::ParseTokens(s_scale, delims, scales_);
  if (scales_.size() < level_) {
    std::cerr << " Need more 'sigma' parameters. " << std::endl;
    exit(1);
  }
  gmmreg::GetConfigString(section_, "max_function_evals", NULL,
      s_func_evals, 255, config_file);
  utils::ParseTokens(s_func_evals, delims, max_func_evals_);
  if (max_func_evals_.size() < level_) {
    std::cerr << " Need more 'max_func_evals' parameters. " << std::endl;
    exit(1);
  }
}

}  // namespace gmmreg
