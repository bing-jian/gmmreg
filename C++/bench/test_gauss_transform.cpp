// This program can be used to evaluate/test Gauss transform implementation.

#include <chrono>
#include <fstream>
#include <iostream>
#include <memory>
#include <utility>

#include <vnl/vnl_matrix.h>

#include "gmmreg/utils/kdtree_gauss_transform.h"
#include "third_party/nanoflann.hpp"
#include "gmmreg/utils/gauss_transform.h"

namespace {

using Clock = std::chrono::steady_clock;

// Microseconds since `start`.
long long MicrosecondsSince(Clock::time_point start) {
  return std::chrono::duration_cast<std::chrono::microseconds>(Clock::now() -
                                                               start)
      .count();
}

}  // namespace

int main(int argc, char* argv[]) {
  if (argc < 4) {
    std::cerr << "Usage: " << argv[0] << " pts_1 pts_2 scale [gradient]" << std::endl;
    std::cerr << "  pts1, pts2, gradient(optional) -- ascii text files " << std::endl;
    std::cerr << "  scale -- numerical scalar value" << std::endl;
    std::cerr << "Example: " << argv[0] << " pts_1.txt pts_2.txt 1.0 gradient.txt"
         << std::endl;
    return -1;
  }
  vnl_matrix<double> A;
  std::ifstream file1(argv[1]);
  A.read_ascii(file1);
  int n1 = A.rows();
  int d1 = A.cols();
  std::cout << "Loaded point set A (" << n1 << " x " << d1 << ") from " << argv[1]
       << std::endl;

  vnl_matrix<double> B;
  std::ifstream file2(argv[2]);
  B.read_ascii(file2);
  int n2 = B.rows();
  int d2 = B.cols();
  std::cout << "Loaded point set B (" << n2 << " x " << d2 << ") from " << argv[2]
       << std::endl;

  vnl_matrix<double> gradient;
  gradient.set_size(n1, d1);
  gradient.fill(0);
  double scale = atof(argv[3]);
  double res = 0;

  {
    std::cout << "------------ " << std::endl;
    std::cout << "Evaluating Gauss Transform using a direct brute-force method ... "
         << std::endl;
    const Clock::time_point t1 = Clock::now();
    res = gmmreg::GaussTransform(A, B, scale, gradient);
    std::cout << "  result: " << res << std::endl;
    std::cout << "  time elapsed: " << MicrosecondsSince(t1) << " microseconds."
         << std::endl;

    if (argc > 4) {
      std::ofstream outfile(argv[4], std::ios_base::out);
      gradient.print(outfile);
    }
  }

  {
    std::cout << "------------ " << std::endl;
    std::cout << "Building k-d tree ... " << std::endl;
    const Clock::time_point t1 = Clock::now();
    std::unique_ptr<gmmreg::NanoflannTree<double>> tree;
    tree.reset(new gmmreg::NanoflannTree<double>(B));
    tree->tree.buildIndex();
    std::cout << "  time elapsed: " << MicrosecondsSince(t1) << " microseconds."
         << std::endl;

    std::cout << "------------ " << std::endl;
    std::cout << "Evaluating truncated Gauss Transform using k-d tree ... " << std::endl;
    const Clock::time_point t2 = Clock::now();
    res = gmmreg::FastGaussTransform(*(tree.get()), A, scale, gradient);
    std::cout << "  result: " << res << std::endl;
    std::cout << "  time elapsed: " << MicrosecondsSince(t2) << " microseconds."
         << std::endl;

    if (argc > 5) {
      std::ofstream outfile(argv[5], std::ios_base::out);
      gradient.print(outfile);
    }
  }

  return 0;
}
