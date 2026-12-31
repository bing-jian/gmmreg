#include "gmmreg/rigid_registration.h"

#include <vnl/vnl_matrix.h>
#include <vnl/vnl_vector.h>

#include <iostream>

#include "gmmreg/utils/io_utils.h"
#include "gmmreg/utils/rotation_utils.h"

namespace gmmreg {

const float kPi = 3.1415926f;

void ConvertParamToRotationAndTranslation(const vnl_vector<double>& param, const int d,
                                          vnl_matrix<double>& rotation,
                                          vnl_matrix<double>& translation) {
  rotation.set_size(d, d);
  translation.set_size(1, d);
  if (d == 2) {
    translation[0][0] = param[0];
    translation[0][1] = param[1];
    double theta = param[2];
    rotation[0][0] = cos(theta);
    rotation[0][1] = -sin(theta);
    rotation[1][0] = sin(theta);
    rotation[1][1] = cos(theta);
  } else if (d == 3) {
    vnl_vector<double> q;
    q.set_size(4);
    for (int i = 0; i < 4; ++i) {
      q[i] = param[i];
    }
    Quaternion2Rotation<double>(q, rotation);
    translation[0][0] = param[4];
    translation[0][1] = param[5];
    translation[0][2] = param[6];
  }
}

void ConvertRigidParamToMatrix(const vnl_vector<double>& param, const int d,
                               vnl_matrix<double>* matrix) {
  vnl_matrix<double> translation;
  vnl_matrix<double> rotation;
  matrix->set_size(d + 1, d + 1);
  matrix->set_row(d, 0.0);
  (*matrix)[d][d] = 1.0;
  ConvertParamToRotationAndTranslation(param, d, rotation, translation);
  matrix->update(rotation, 0, 0);
  matrix->update(translation.transpose(), 0, d);
}

// Bounds the rotation part of the parameters. The translation is unbounded.
void SetRigidTransformBound(const int d, LbfgsbMinimizer* minimizer) {
  if (d == 2) {  // (dx, dy, theta)
    minimizer->SetBounds(2, -kPi, kPi);
  } else if (d == 3) {  // (q1, q2, q3, q4, dx, dy, dz)
    for (int i = 0; i < 4; ++i) minimizer->SetBounds(i, -1, 1);
  }
}

void RigidRegistration::StartRegistration(vnl_vector<double>& params) {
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

void RigidRegistration::GetTransformMatrix(vnl_matrix<double>* matrix) const {
  ConvertRigidParamToMatrix(param_rigid_, d_, matrix);
  if (!normalize_) return;
  // The optimizer solved  (y - c_s)/s = R (x - c_m)/s + t_n  with one shared
  // scale s (see SharedScaleNormalization), so in original coordinates
  //   y = R x + (c_s + s t_n - R c_m).
  const vnl_matrix<double> R = matrix->extract(d_, d_, 0, 0);
  vnl_vector<double> t_n(d_);
  for (int i = 0; i < d_; ++i) t_n[i] = (*matrix)(i, d_);
  const vnl_vector<double> t = scene_centroid_ + scene_scale() * t_n - R * model_centroid_;
  for (int i = 0; i < d_; ++i) (*matrix)(i, d_) = t[i];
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
    param_rigid_.set_size(3);
    param_rigid_.fill(0);
  } else if (this->d_ == 3) {
    param_rigid_.set_size(7);
    param_rigid_.fill(0);
    param_rigid_[3] = 1;  // q = (0, 0, 0, 1) for eye(3)
  }
  if (strlen(filename) > 0) {
    std::ifstream infile(filename, std::ios_base::in);
    if (infile.is_open()) {
      infile >> param_rigid_;
    } else {
      std::cerr << "unable to open init_rigid file " << filename << std::endl;
    }
  }
  return 0;
}

void RigidRegistration::SetParam(vnl_vector<double>& x0) { x0 = this->param_rigid_; }

void RigidRegistration::PerformTransform(const vnl_vector<double>& x) {
  vnl_matrix<double> translation;
  vnl_matrix<double> rotation;
  vnl_matrix<double> ones;
  ones.set_size(this->m_, 1);
  ones.fill(1);
  ConvertParamToRotationAndTranslation(x, this->d_, rotation, translation);
  this->transformed_model_ = this->model_ * rotation.transpose() + ones * translation;
  this->param_rigid_ = x;
}

void RigidRegistration::SaveResults(const std::string& config_file,
                                    const vnl_vector<double>& params) {
  SaveElapsedTime(config_file);

  const std::string transformed_file =
      gmmreg::GetConfigString(this->common_section_, "transformed_model", "", config_file);
  this->SaveTransformed(transformed_file.c_str(), params, config_file);

  const std::string final_rigid_file =
      gmmreg::GetConfigString(this->common_section_, "final_rigid", "", config_file);
  SaveVectorToAsciiFile(final_rigid_file.c_str(), this->param_rigid_);

  vnl_matrix<double> matrix;
  GetTransformMatrix(&matrix);
  const std::string final_matrix_file =
      gmmreg::GetConfigString(this->common_section_, "final_rigid_matrix", "", config_file);
  SaveMatrixToAsciiFile(final_matrix_file.c_str(), matrix);
}

void RigidRegistration::PrepareOwnOptions(const std::string& config_file) {
  this->MultiScaleOptions(config_file);
}

}  // namespace gmmreg
