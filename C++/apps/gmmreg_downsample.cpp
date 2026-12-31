#include <iostream>
#include <memory>

#include "gmmreg/utils/downsample_utils.h"
#include "gmmreg/utils/io_utils.h"
#include "gmmreg/utils/kdtree_gauss_transform.h"

using std::cerr;
using std::cout;
using std::endl;

int main(int argc, char* argv[]) {
  if (argc < 4) {
    cerr << "Usage: " << argv[0] << " InputPtsFile MinDistance OutputPtsFile" << endl;
    return -1;
  }
  gmmreg::PointSet<double> input_pts;
  if (gmmreg::LoadMatrixFromTxt(argv[1], input_pts) < 0) return -1;

  int n = input_pts.rows();
  int d = input_pts.cols();

  cout << n << " " << d << "-d points loaded from " << argv[1] << endl;

  std::unique_ptr<gmmreg::NanoflannTree<double>> tree;
  tree.reset(new gmmreg::NanoflannTree<double>(input_pts));
  tree->tree.buildIndex();
  gmmreg::PointSet<double> kept = gmmreg::CreateSparseNodes(*(tree.get()), atof(argv[2]));
  gmmreg::SaveMatrixToAsciiFile(argv[3], kept);
  cout << "Input downsampled to " << kept.rows() << " points and saved to " << argv[3] << endl;
  return 0;
}
