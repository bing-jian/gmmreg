#include <iostream>
#include <vector>

#include "gmmreg/utils/io_utils.h"
#include "gmmreg/utils/match_utils.h"

namespace gmmreg {

template <typename T>
void ExtractMatchingPairs(const PointSet<T>& model, const PointSet<T>& scene, const T& threshold,
                          PointSet<T>& extracted_model, PointSet<T>& extracted_scene) {
  PointSet<T> dist;
  PointSet<int> pairs;
  ComputeSquaredDistanceMatrix<T>(model, scene, dist);
  FindNearestPairs<T>(dist, pairs, threshold * threshold);
  std::cout << "distance threshold : " << threshold << std::endl;
  int n = pairs.cols();
  int d = model.cols();
  extracted_model.resize(n, d);
  extracted_scene.resize(n, d);
  std::cout << "# of matched point pairs : " << n << std::endl;
  for (int j = 0; j < n; ++j) {
    extracted_model.row(j) = model.row(pairs(0, j));
  }
  for (int j = 0; j < n; ++j) {
    extracted_scene.row(j) = scene.row(pairs(1, j));
  }
}

template <typename T>
int ExtractMatchingPairs(const char* model_file, const char* scene_file, const T& threshold,
                         const char* extracted_model_file, const char* extracted_scene_file) {
  PointSet<T> model, scene;
  if (LoadMatrixFromTxt(model_file, model) < 0 || LoadMatrixFromTxt(scene_file, scene) < 0) {
    return -1;
  }

  PointSet<T> extracted_model, extracted_scene;
  ExtractMatchingPairs<T>(model, scene, threshold, extracted_model, extracted_scene);

  SaveMatrixToAsciiFile(extracted_model_file, extracted_model);
  SaveMatrixToAsciiFile(extracted_scene_file, extracted_scene);
  return 0;
}

}  // namespace gmmreg

int main(int argc, char* argv[]) {
  if (argc < 6) {
    std::cerr << "Usage: " << argv[0]
              << " modelFile sceneFile threshold extracted_model extracted_scene" << std::endl;
    return -1;
  }
  return gmmreg::ExtractMatchingPairs<float>(argv[1], argv[2], atof(argv[3]), argv[4], argv[5]);
}
