#include <Eigen/LU>
#include <cmath>
#include <iostream>
#include <vector>

#include "gmmreg/utils/io_utils.h"

using gmmreg::PointSet;
using gmmreg::Vector;
using std::cerr;
using std::cout;
using std::endl;

double EstimateScale(const PointSet<double>& pts) {
  int m = pts.rows();
  int d = pts.cols();
  double scale = PointSet<double>(pts.transpose() * pts / (m * 1.0)).determinant();
  for (int i = 0; i < d; ++i) {
    scale = std::sqrt(scale);
  }
  return scale;
}

/*
def BuildIterator(interval):
    d = len(interval)
    x = [(interval[0:i]).prod()  for i in range(0,d)]
    iter = [ComputeIndex(i,x) for i in range(interval.prod())]
    return iter
*/

void BuildIterator(const std::vector<int>& interval, PointSet<int>& iterator) {
  int d = interval.size();
  Vector<unsigned long> v;
  v.resize(d);
  v[0] = 1;
  for (int i = 1; i < d; ++i) {
    v[i] = v[i - 1] * interval[i - 1];
  }
  unsigned long volume = v[d - 1] * interval[d - 1];
  for (unsigned long i = 0; i < volume; ++i) {
    unsigned long pos = i;
    for (int j = d - 1; j >= 0; --j) {
      iterator(i, j) = pos / v[j];
      pos = pos % v[j];
    }
  }
}

/*
def sample_grid(min_pos, max_pos, interval):
    iter = create_iterator(interval)
    double_interval = [double(k)-1 for k in interval]
    grid = [min_pos+(numpy.array(i)/double_interval)*(max_pos-min_pos) for i in iter]
    return numpy.array(grid)
*/

void NdGrid(const Vector<double>& min_pos, const Vector<double>& max_pos,
            const std::vector<int>& interval, const PointSet<int>& iterator,
            PointSet<double>& matrix) {
  unsigned long volume = iterator.rows();
  int d = iterator.cols();
  for (unsigned long i = 0; i < volume; ++i) {
    for (int j = 0; j < d; ++j) {
      matrix(i, j) =
          min_pos[j] + (max_pos[j] - min_pos[j]) * iterator(i, j) * 1.0 / (interval[j] - 1);
    }
  }
}

int main(int argc, char* argv[]) {
  if (argc < 3) {
    cerr << "Usage: " << argv[0] << " InputPtsFile CtrlPtsFile" << endl;
    return -1;
  }
  PointSet<double> input_pts;
  if (gmmreg::LoadMatrixFromTxt(argv[1], input_pts) < 0) return -1;

  int n = input_pts.rows();
  int d = input_pts.cols();

  cout << n << " " << d << "-d points loaded from " << argv[1] << endl;
  cout << "estimated scale: " << EstimateScale(input_pts) << endl;
  const Vector<double> min_row = input_pts.colwise().minCoeff();
  const Vector<double> max_row = input_pts.colwise().maxCoeff();
  std::vector<int> interval;
  for (int i = 0; i < d; ++i) {
    int k;
    cout << "interval at dimension[" << i << "]: ";
    std::cin >> k;
    // assert k>0
    interval.push_back(k);
  }
  // int d = interval.size();  //assert
  unsigned long volume = 1;
  for (int i = 0; i < d; ++i) {
    volume *= interval[i];
  }
  PointSet<int> iterator(volume, d);
  BuildIterator(interval, iterator);
  PointSet<double> matrix(volume, d);
  NdGrid(min_row, max_row, interval, iterator, matrix);
  gmmreg::SaveMatrixToAsciiFile(argv[2], matrix);
  cout << volume << " Control points saved to " << argv[2] << endl;

  return 0;
}
