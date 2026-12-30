#ifndef GMMREG_UTILS_IO_UTILS_H_
#define GMMREG_UTILS_IO_UTILS_H_

#include <vnl/vnl_matrix.h>
#include <vnl/vnl_vector.h>

#include <cstring>
#include <fstream>
#include <iostream>
#include <string>

#include "gmmreg/utils/vnl_eigen.h"

namespace gmmreg {

// Read entire contents of a file into a string.
inline std::string ReadAll(const char* filename) {
  std::ifstream f(filename);
  return {std::istreambuf_iterator<char>(f), {}};
}

template <typename T>
int LoadMatrixFromTxt(const char* filename, vnl_matrix<T>& matrix);

template <typename T>
void SaveMatrixToAsciiFile(const char* filename, const vnl_matrix<T>& x);

template <typename T>
void SaveVectorToAsciiFile(const char* filename, const vnl_vector<T>& x);

template <typename T>
int LoadMatrixFromTxt(const char* filename, vnl_matrix<T>& matrix) {
  std::ifstream infile(filename, std::ios_base::in);
  if (infile.is_open()) {
    if (matrix.read_ascii(infile)) {
      return matrix.rows();
    } else {
      std::cerr << "unable to parse input file " << filename << " as a matrix." << std::endl;
      return -1;
    }
  } else {
    std::cerr << "unable to open input file " << filename << std::endl;
    return -1;
  }
}

template <typename T>
void SaveMatrixToAsciiFile(const char* filename, const vnl_matrix<T>& x) {
  if (strlen(filename) > 0) {
    std::ofstream outfile(filename, std::ios_base::out);
    x.print(outfile);
  }
}

template <typename T>
void SaveVectorToAsciiFile(const char* filename, const vnl_vector<T>& x) {
  if (strlen(filename) > 0) {
    std::ofstream outfile(filename, std::ios_base::out);
    outfile << x;
  }
}

// The same for Eigen types, through vnl, which reads and writes the files.
template <typename T>
int LoadMatrixFromTxt(const char* filename, PointSet<T>& matrix) {
  vnl_matrix<T> m;
  const int rows = LoadMatrixFromTxt(filename, m);
  if (rows >= 0) matrix = AsEigen(m);
  return rows;
}

template <typename T>
void SaveMatrixToAsciiFile(const char* filename, const PointSet<T>& x) {
  vnl_matrix<T> m;
  CopyToVnl(x, m);
  SaveMatrixToAsciiFile(filename, m);
}

template <typename T>
void SaveVectorToAsciiFile(const char* filename, const Vector<T>& x) {
  SaveVectorToAsciiFile(filename, vnl_vector<T>(x.data(), x.size()));
}

}  // namespace gmmreg

#endif  // GMMREG_UTILS_IO_UTILS_H_
