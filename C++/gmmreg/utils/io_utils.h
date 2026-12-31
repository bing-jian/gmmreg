#ifndef GMMREG_UTILS_IO_UTILS_H_
#define GMMREG_UTILS_IO_UTILS_H_

#include <cstring>
#include <fstream>
#include <iostream>
#include <istream>
#include <sstream>
#include <string>
#include <vector>

#include "gmmreg/utils/eigen_types.h"

namespace gmmreg {

// Read entire contents of a file into a string.
inline std::string ReadAll(const char* filename) {
  std::ifstream f(filename);
  return {std::istreambuf_iterator<char>(f), {}};
}

// Reads whitespace-separated numbers into a matrix, up to the end of the
// stream. The first line that is not blank sets the number of columns.
// Returns false, leaving `matrix` unchanged, if there are no numbers, if
// something is not a number, or if the last row is incomplete.
template <typename T>
bool ReadMatrix(std::istream& in, PointSet<T>& matrix) {
  std::vector<T> values;
  const auto read_all = [&values](std::istream& s) {
    while (!(s >> std::ws).eof()) {
      T value;
      if (!(s >> value)) return false;
      values.push_back(value);
    }
    return true;
  };
  for (std::string line; values.empty() && std::getline(in, line);) {
    std::istringstream row(line);
    if (!read_all(row)) return false;
  }
  if (values.empty()) return false;
  const size_t cols = values.size();
  if (!read_all(in) || values.size() % cols != 0) return false;
  matrix = Eigen::Map<const PointSet<T>>(values.data(), values.size() / cols, cols);
  return true;
}

// Returns the number of rows, or -1 (leaving `matrix` unchanged) if the file
// cannot be read.
template <typename T>
int LoadMatrixFromTxt(const char* filename, PointSet<T>& matrix) {
  std::ifstream infile(filename, std::ios_base::in);
  if (!infile.is_open()) {
    std::cerr << "unable to open input file " << filename << std::endl;
    return -1;
  }
  if (!ReadMatrix(infile, matrix)) {
    std::cerr << "unable to parse input file " << filename << " as a matrix." << std::endl;
    return -1;
  }
  return matrix.rows();
}

// One row per line, with a space after each number. An empty file name writes
// nothing.
template <typename T>
void SaveMatrixToAsciiFile(const char* filename, const PointSet<T>& x) {
  if (strlen(filename) == 0) return;
  std::ofstream outfile(filename, std::ios_base::out);
  for (int i = 0; i < x.rows(); ++i) {
    for (int j = 0; j < x.cols(); ++j) outfile << x(i, j) << ' ';
    outfile << '\n';
  }
}

// All numbers on one line, separated by spaces, without a newline at the end.
template <typename T>
void SaveVectorToAsciiFile(const char* filename, const Vector<T>& x) {
  if (strlen(filename) == 0) return;
  std::ofstream outfile(filename, std::ios_base::out);
  for (int i = 0; i < x.size(); ++i) outfile << (i > 0 ? " " : "") << x[i];
}

}  // namespace gmmreg

#endif  // GMMREG_UTILS_IO_UTILS_H_
