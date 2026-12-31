#include <iostream>

#ifdef WIN32
#include <windows.h>
#endif

#include "gmmreg/utils/config.h"
#include "gmmreg/utils/io_utils.h"
#include "gmmreg/utils/normalization_utils.h"
#include "gmmreg/utils/rbf_utils.h"

namespace gmmreg {

int ThinPlateSplineTransform(const char* config_file) {
  PointSet<double> model, scene, ctrl_pts, source, transformed_source;
  const std::string common_section = "FILES";

  const std::string model_file = gmmreg::GetConfigString(common_section, "model", "", config_file);
  if (LoadMatrixFromTxt(model_file.c_str(), model) < 0) {
    return -1;
  }
  int d = model.cols();

  const std::string scene_file = gmmreg::GetConfigString(common_section, "scene", "", config_file);
  if (LoadMatrixFromTxt(scene_file.c_str(), scene) < 0) {
    return -1;
  }

  const std::string ctrl_pts_file =
      gmmreg::GetConfigString(common_section, "ctrl_pts", "", config_file);
  if (LoadMatrixFromTxt(ctrl_pts_file.c_str(), ctrl_pts) < 0) {
    return -1;
  }
  int n = ctrl_pts.rows();

  const std::string source_file =
      gmmreg::GetConfigString(common_section, "source", "", config_file);
  if (LoadMatrixFromTxt(source_file.c_str(), source) < 0) {
    return -1;
  }

  PointSet<double> affine, tps;
  const std::string init_affine_file =
      gmmreg::GetConfigString(common_section, "init_affine", "", config_file);
  if (LoadMatrixFromTxt(init_affine_file.c_str(), affine) < 0) {
    return -1;
  }

  const std::string init_tps_file =
      gmmreg::GetConfigString(common_section, "init_tps", "", config_file);
  if (LoadMatrixFromTxt(init_tps_file.c_str(), tps) < 0) {
    return -1;
  }
  if (scene.cols() != d || ctrl_pts.cols() != d || source.cols() != d || affine.cols() != d ||
      tps.cols() != d || affine.rows() != d + 1 || n <= d + 1 || tps.rows() != n - d - 1) {
    std::cerr << "The dimensions of the point sets and the parameters do not match." << std::endl;
    return -1;
  }

  bool b_normalize = gmmreg::GetConfigInt("GMMREG_OPT", "normalize", 1, config_file);

  double model_scale, scene_scale, ctrl_scale;
  Vector<double> ctrl_centroid, model_centroid, scene_centroid;

  if (b_normalize) {
    Normalize(ctrl_pts, ctrl_centroid, ctrl_scale);
    Normalize(model, model_centroid, model_scale);
    Normalize(scene, scene_centroid, scene_scale);
    // perform normalization to source w.r.t to model space
    Denormalize(source, -model_centroid / model_scale, 1.0 / model_scale);
  }

  DenseMatrix<double> K, U;
  ComputeTPSKernel(source, ctrl_pts, U, K);
  const PointSet<double> weights = TpsNullSpace(ctrl_pts) * tps;
  transformed_source = source * affine.bottomRows(d);
  transformed_source.rowwise() += affine.row(0);
  transformed_source.noalias() += U * weights;
  if (b_normalize) {
    Denormalize(transformed_source, scene_centroid, scene_scale);
  }
  const std::string transformed_source_file =
      gmmreg::GetConfigString(common_section, "transformed_source", "", config_file);
  SaveMatrixToAsciiFile(transformed_source_file.c_str(), transformed_source);
  return 0;
}
}  // namespace gmmreg

int main(int argc, char* argv[]) {
  if (argc < 2) {
    std::cerr << "Usage: " << argv[0] << " config_file" << std::endl;
    return -1;
  }
  std::string config_error;
  if (!gmmreg::ValidateConfigFile(argv[1], &config_error)) {
    std::cerr << "Error: " << config_error << std::endl;
    return -1;
  }
  return gmmreg::ThinPlateSplineTransform(argv[1]);
}
