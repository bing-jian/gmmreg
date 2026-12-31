#include "gmmreg/utils/io_utils.h"

#include <gtest/gtest.h>

#include <cstdio>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

namespace gmmreg {
namespace {

// RAII wrapper: removes the file on destruction so tests leave no temp files.
struct TempFile {
  const char* path;
  explicit TempFile(const char* p) : path(p) {}
  ~TempFile() { std::remove(path); }
};

// ── LoadMatrixFromTxt ─────────────────────────────────────────────────────────

TEST(LoadMatrixFromTxt, ValidFileParsedCorrectly) {
  const char* path = "/tmp/gmmreg_io_load_valid.txt";
  TempFile tf(path);
  {
    std::ofstream f(path);
    f << "1.0 2.0 3.0\n4.0 5.0 6.0\n";
  }
  PointSet<double> m;
  int rows = LoadMatrixFromTxt(path, m);
  EXPECT_EQ(rows, 2);
  ASSERT_EQ(m.rows(), 2);
  ASSERT_EQ(m.cols(), 3);
  EXPECT_NEAR(m(0, 0), 1.0, 1e-10);
  EXPECT_NEAR(m(0, 1), 2.0, 1e-10);
  EXPECT_NEAR(m(0, 2), 3.0, 1e-10);
  EXPECT_NEAR(m(1, 0), 4.0, 1e-10);
  EXPECT_NEAR(m(1, 1), 5.0, 1e-10);
  EXPECT_NEAR(m(1, 2), 6.0, 1e-10);
}

TEST(LoadMatrixFromTxt, SingleRowMatrix) {
  const char* path = "/tmp/gmmreg_io_load_single.txt";
  TempFile tf(path);
  {
    std::ofstream f(path);
    f << "7.5 8.5\n";
  }
  PointSet<double> m;
  EXPECT_EQ(LoadMatrixFromTxt(path, m), 1);
  ASSERT_EQ(m.rows(), 1);
  EXPECT_NEAR(m(0, 0), 7.5, 1e-10);
  EXPECT_NEAR(m(0, 1), 8.5, 1e-10);
}

TEST(LoadMatrixFromTxt, ScientificNotation) {
  const char* path = "/tmp/gmmreg_io_load_sci.txt";
  TempFile tf(path);
  {
    std::ofstream f(path);
    f << "2.816e-01 5.977e-01\n3.103e-01 6.149e-01\n";
  }
  PointSet<double> m;
  EXPECT_EQ(LoadMatrixFromTxt(path, m), 2);
  EXPECT_NEAR(m(0, 0), 2.816e-01, 1e-6);
  EXPECT_NEAR(m(1, 1), 6.149e-01, 1e-6);
}

TEST(LoadMatrixFromTxt, MissingFileReturnsMinusOne) {
  PointSet<double> m;
  EXPECT_EQ(LoadMatrixFromTxt("/tmp/gmmreg_nonexistent_xyz.txt", m), -1);
}

TEST(LoadMatrixFromTxt, EmptyFileReturnsMinusOne) {
  const char* path = "/tmp/gmmreg_io_load_empty.txt";
  TempFile tf(path);
  { std::ofstream f(path); }
  PointSet<double> m;
  EXPECT_EQ(LoadMatrixFromTxt(path, m), -1);
}

// ── SaveMatrixToAsciiFile ─────────────────────────────────────────────────────

TEST(SaveMatrixToAsciiFile, RoundTripPreservesValues) {
  const char* path = "/tmp/gmmreg_io_save_matrix.txt";
  TempFile tf(path);
  PointSet<double> orig(3, 2);
  orig(0, 0) = 1.1;
  orig(0, 1) = 2.2;
  orig(1, 0) = 3.3;
  orig(1, 1) = 4.4;
  orig(2, 0) = 5.5;
  orig(2, 1) = 6.6;
  SaveMatrixToAsciiFile(path, orig);

  PointSet<double> loaded;
  ASSERT_EQ(LoadMatrixFromTxt(path, loaded), 3);
  ASSERT_EQ(loaded.rows(), 3);
  ASSERT_EQ(loaded.cols(), 2);
  for (int i = 0; i < 3; ++i)
    for (int d = 0; d < 2; ++d)
      EXPECT_NEAR(loaded(i, d), orig(i, d), 1e-5) << "mismatch at (" << i << ", " << d << ")";
}

TEST(SaveMatrixToAsciiFile, EmptyFilenameIsNoOp) {
  PointSet<double> m(2, 2);
  m.setConstant(1.0);
  EXPECT_NO_THROW(SaveMatrixToAsciiFile("", m));
}

// ── SaveVectorToAsciiFile ─────────────────────────────────────────────────────

TEST(SaveVectorToAsciiFile, WritesReadableValues) {
  const char* path = "/tmp/gmmreg_io_save_vector.txt";
  TempFile tf(path);
  Vector<double> v(4);
  v[0] = 1.5;
  v[1] = -2.5;
  v[2] = 0.0;
  v[3] = 3.14;
  SaveVectorToAsciiFile(path, v);

  std::ifstream f(path);
  ASSERT_TRUE(f.is_open());
  double val;
  std::vector<double> read_back;
  while (f >> val) read_back.push_back(val);
  ASSERT_EQ(read_back.size(), 4u);
  EXPECT_NEAR(read_back[0], 1.5, 1e-10);
  EXPECT_NEAR(read_back[1], -2.5, 1e-10);
  EXPECT_NEAR(read_back[2], 0.0, 1e-10);
  EXPECT_NEAR(read_back[3], 3.14, 1e-5);
}

TEST(SaveVectorToAsciiFile, EmptyFilenameIsNoOp) {
  const Vector<double> v = Vector<double>::Ones(3);
  EXPECT_NO_THROW(SaveVectorToAsciiFile("", v));
}

// The exact text: other programs read these files.
TEST(SaveToAsciiFile, WritesTheDocumentedFormat) {
  const char* path = "/tmp/gmmreg_io_format.txt";
  TempFile tf(path);
  PointSet<double> m(3, 2);
  m << 1.1, -2.2, 3e-7, 4.123456789, 5, 6e9;
  SaveMatrixToAsciiFile(path, m);
  EXPECT_EQ(ReadAll(path), "1.1 -2.2 \n3e-07 4.12346 \n5 6e+09 \n");
  SaveVectorToAsciiFile(path, Vector<double>(m.col(1)));
  EXPECT_EQ(ReadAll(path), "-2.2 4.12346 6e+09");
}

// ── ReadMatrix ───────────────────────────────────────────────────────────────

// The matrix as "rows x cols: values", or "error".
std::string Read(const std::string& text) {
  std::istringstream in(text);
  PointSet<double> m(1, 1);
  m(0, 0) = -99;
  if (!ReadMatrix(in, m)) return m.size() == 1 && m(0, 0) == -99 ? "error" : "error, but changed";
  std::ostringstream out;
  out << m.rows() << "x" << m.cols() << ":";
  for (int i = 0; i < m.size(); ++i) out << " " << m.data()[i];
  return out.str();
}

TEST(ReadMatrix, AcceptsAnyWhitespace) {
  EXPECT_EQ(Read("1 2\n3 4\n"), "2x2: 1 2 3 4");
  EXPECT_EQ(Read("1 2\n3 4"), "2x2: 1 2 3 4");
  EXPECT_EQ(Read("\n \n\t1\t2 \r\n3 4\r\n\r\n"), "2x2: 1 2 3 4");
  EXPECT_EQ(Read("1\n2\n3"), "3x1: 1 2 3");
  EXPECT_EQ(Read("1 2"), "1x2: 1 2");
  // Only the first line sets the shape.
  EXPECT_EQ(Read("1 2\n3\n4 5 6\n"), "3x2: 1 2 3 4 5 6");
}

TEST(ReadMatrix, RejectsWhatIsNotAMatrix) {
  EXPECT_EQ(Read(""), "error");
  EXPECT_EQ(Read(" \n\n"), "error");
  EXPECT_EQ(Read("x y\n1 2\n"), "error");
  EXPECT_EQ(Read("1,2\n3,4\n"), "error");
  EXPECT_EQ(Read("1 2\n3 x\n"), "error");
  EXPECT_EQ(Read("1 2\n3 4\nend\n"), "error");
  EXPECT_EQ(Read("1 2\n3 4\n5\n"), "error");
}

// ── ReadAll ───────────────────────────────────────────────────────────────────

TEST(ReadAll, ReadsFileContents) {
  const char* path = "/tmp/gmmreg_io_readall.txt";
  TempFile tf(path);
  {
    std::ofstream f(path);
    f << "hello\nworld\n";
  }
  EXPECT_EQ(ReadAll(path), "hello\nworld\n");
}

TEST(ReadAll, MissingFileReturnsEmpty) {
  EXPECT_TRUE(ReadAll("/tmp/gmmreg_nonexistent_readall.txt").empty());
}

}  // namespace
}  // namespace gmmreg
