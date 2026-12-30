#include "gmmreg/utils/rotation_utils.h"

#include <gtest/gtest.h>

#include <vector>

namespace gmmreg {
namespace {

static PointSet<double> Mat33() { return PointSet<double>::Zero(3, 3); }

static Vector<double> Quat(double x, double y, double z, double r) {
  Vector<double> q(4);
  q[0] = x;
  q[1] = y;
  q[2] = z;
  q[3] = r;
  return q;
}

// ── Quaternion2Rotation (simple overload) ────────────────────────────────────

// q=[0,0,0,1] (identity rotation) → R = I
TEST(Quaternion2Rotation, IdentityQuaternion) {
  PointSet<double> R = Mat33();
  Quaternion2Rotation(Quat(0, 0, 0, 1), R);
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) EXPECT_NEAR(R(i, j), (i == j ? 1.0 : 0.0), 1e-10);
}

// q=[1,0,0,0] (180° around x) → diag(1, -1, -1)
TEST(Quaternion2Rotation, HalfTurnAroundX) {
  PointSet<double> R = Mat33();
  Quaternion2Rotation(Quat(1, 0, 0, 0), R);
  EXPECT_NEAR(R(0, 0), 1.0, 1e-10);
  EXPECT_NEAR(R(1, 1), -1.0, 1e-10);
  EXPECT_NEAR(R(2, 2), -1.0, 1e-10);
  EXPECT_NEAR(R(0, 1), 0.0, 1e-10);
  EXPECT_NEAR(R(1, 0), 0.0, 1e-10);
}

// R must be orthogonal: R * R^T = I
TEST(Quaternion2Rotation, Orthogonality) {
  PointSet<double> R = Mat33();
  Quaternion2Rotation(Quat(0.5, 0.5, 0.5, 0.5), R);
  PointSet<double> RRt = R * R.transpose();
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) EXPECT_NEAR(RRt(i, j), (i == j ? 1.0 : 0.0), 1e-10);
}

// Scaling q by a constant must not change R (normalised by ||q||^2)
TEST(Quaternion2Rotation, ScaleInvariance) {
  PointSet<double> R1 = Mat33(), R2 = Mat33();
  auto q = Quat(1, 2, 3, 4);
  Quaternion2Rotation(q, R1);
  Quaternion2Rotation(Vector<double>(q * 5.0), R2);
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) EXPECT_NEAR(R1(i, j), R2(i, j), 1e-10);
}

// ── Quaternion2Rotation with gradients ──────────────────────────────────────

// g1..g4 must match central finite differences of R w.r.t. q[0..3]. The
// optimizer does not keep q on the unit sphere, so check non-unit q too.
class QuaternionGradientTest : public testing::TestWithParam<double> {};

TEST_P(QuaternionGradientTest, MatchesFiniteDifferences) {
  auto q0 = Quat(1, 2, 3, 4);
  q0 = q0 * (GetParam() / q0.norm());
  PointSet<double> R = Mat33();
  PointSet<double> g1 = Mat33(), g2 = Mat33(), g3 = Mat33(), g4 = Mat33();
  Quaternion2Rotation(q0, R, g1, g2, g3, g4);

  const double eps = 1e-6;
  std::vector<PointSet<double>*> grads = {&g1, &g2, &g3, &g4};
  for (int k = 0; k < 4; ++k) {
    auto qp = q0, qm = q0;
    qp[k] += eps;
    qm[k] -= eps;
    PointSet<double> Rp = Mat33(), Rm = Mat33();
    Quaternion2Rotation(qp, Rp);
    Quaternion2Rotation(qm, Rm);
    PointSet<double> fd = (Rp - Rm) / (2.0 * eps);
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j)
        EXPECT_NEAR((*grads[k])(i, j), fd(i, j), 1e-5)
            << "g" << k + 1 << "(" << i << "," << j << ") mismatch";
  }
}

INSTANTIATE_TEST_SUITE_P(Norms, QuaternionGradientTest, testing::Values(1.0, 0.5, 0.8, 1.7));

}  // namespace
}  // namespace gmmreg
