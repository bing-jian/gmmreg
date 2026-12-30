#include "gmmreg/rigid_registration.h"

#include <iostream>

#include "gmmreg/utils/io_utils.h"
#include "gmmreg/utils/rotation_utils.h"

namespace gmmreg {

const float kPi = 3.1415926f;

// Splits the parameters, laid out as in RigidRegistration::SetInitParams.
void ConvertParamToRotationAndTranslation(const Vector<double>& param, const int d,
                                          PointSet<double>& rotation, Vector<double>& translation) {
  rotation.resize(d, d);
  if (d == 2) {
    translation = param.head(2);
    const double theta = param[2];
    rotation << cos(theta), -sin(theta), sin(theta), cos(theta);
  } else if (d == 3) {
    const Vector<double> q = param.head(4);
    Quaternion2Rotation<double>(q, rotation);
    translation = param.segment(4, 3);
  }
}

// Bounds the rotation part of the parameters. The translation is unbounded.
void SetRigidTransformBound(const int d, LbfgsbMinimizer* minimizer) {
  if (d == 2) {  // (dx, dy, theta)
    minimizer->SetBounds(2, -kPi, kPi);
  } else if (d == 3) {  // (q1, q2, q3, q4, dx, dy, dz)
    for (int i = 0; i < 4; ++i) minimizer->SetBounds(i, -1, 1);
  }
}

void RigidRegistration::StartRegistration(Vector<double>& params) {
  func_->SetBase(this);
  LbfgsbMinimizer minimizer(func_.get());
  SetRigidTransformBound(this->d_, &minimizer);
  for (unsigned int k = 0; k < this->level_; ++k) {
    // If enabled, single precision or the GPU (also single precision) at the
    // coarse levels, which cost the most (the cutoff ball covers much of the
    // shape); the last level refines in double on the CPU.
    func_->SetSinglePrecision(this->single_precision_ != 0 && k + 1 < this->level_);
    func_->SetGpu(this->gpu_ != 0 && k + 1 < this->level_);
    func_->SetScale(this->scales_[k]);
    SetParam(params);
    minimizer.set_max_function_evals(this->max_func_evals_[k]);
    minimizer.Minimize(&params);
    if (minimizer.failed()) {
      break;
    }
    double fxval = func_->f(params);
    std::cout << "Cost function minimized to " << fxval << std::endl
              << "# of iterations: " << minimizer.num_iterations() << ", "
              << "# of evaluations: " << minimizer.num_evaluations() << std::endl;
  }
}

void RigidRegistration::GetTransformMatrix(PointSet<double>* matrix) const {
  PointSet<double> R;
  Vector<double> t;
  ConvertParamToRotationAndTranslation(param_rigid_, d_, R, t);
  if (normalize_) {
    // The optimizer solved  (y - c_s)/s = R (x - c_m)/s + t  with one shared
    // scale s (see SharedScaleNormalization), so in original coordinates
    //   y = R x + (c_s + s t - R c_m).
    t = (scene_centroid_ + scene_scale() * t - R * model_centroid_).eval();
  }
  matrix->setIdentity(d_ + 1, d_ + 1);
  matrix->topLeftCorner(d_, d_) = R;
  matrix->col(d_).head(d_) = t;
}

void RigidRegistration::ApplyInitParams(const RegistrationInput& input) {
  if (input.init_rigid.size() > 0) {
    param_rigid_ = input.init_rigid;
  } else {
    SetInitRigid("");  // size + identity default based on d_
  }
}

int RigidRegistration::SetInitParams(const std::string& config_file) {
  const std::string init_rigid_file =
      gmmreg::GetConfigString(this->section_, "init_rigid", "", config_file);
  SetInitRigid(init_rigid_file.c_str());
  return 0;
}

int RigidRegistration::SetInitRigid(const char* filename) {
  if (this->d_ == 2) {
    param_rigid_.setZero(3);
  } else if (this->d_ == 3) {
    param_rigid_.setZero(7);
    param_rigid_[3] = 1;  // q = (0, 0, 0, 1) for eye(3)
  }
  if (strlen(filename) > 0) {
    std::ifstream infile(filename, std::ios_base::in);
    if (infile.is_open()) {
      for (double& value : param_rigid_) infile >> value;
    } else {
      std::cerr << "unable to open init_rigid file " << filename << std::endl;
    }
  }
  return 0;
}

void RigidRegistration::SetParam(Vector<double>& x0) { x0 = this->param_rigid_; }

void RigidRegistration::PerformTransform(const Vector<double>& x) {
  PointSet<double> rotation;
  Vector<double> translation;
  ConvertParamToRotationAndTranslation(x, d_, rotation, translation);
  transformed_model_.noalias() = model_ * rotation.transpose();
  transformed_model_.rowwise() += translation.transpose();
  this->param_rigid_ = x;
}

void RigidRegistration::SaveResults(const std::string& config_file, const Vector<double>& params) {
  SaveElapsedTime(config_file);

  const std::string transformed_file =
      gmmreg::GetConfigString(this->common_section_, "transformed_model", "", config_file);
  this->SaveTransformed(transformed_file.c_str(), params, config_file);

  const std::string final_rigid_file =
      gmmreg::GetConfigString(this->common_section_, "final_rigid", "", config_file);
  SaveVectorToAsciiFile(final_rigid_file.c_str(), this->param_rigid_);

  PointSet<double> matrix;
  GetTransformMatrix(&matrix);
  const std::string final_matrix_file =
      gmmreg::GetConfigString(this->common_section_, "final_rigid_matrix", "", config_file);
  SaveMatrixToAsciiFile(final_matrix_file.c_str(), matrix);
}

void RigidRegistration::PrepareOwnOptions(const std::string& config_file) {
  this->MultiScaleOptions(config_file);
}

}  // namespace gmmreg
