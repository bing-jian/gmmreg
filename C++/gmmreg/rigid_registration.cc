#include "gmmreg/rigid_registration.h"

#include <iostream>

#include <vnl/algo/vnl_lbfgsb.h>
#include <vnl/vnl_matrix.h>
#include <vnl/vnl_vector.h>

#include "gmmreg/utils/io_utils.h"
#include "gmmreg/utils/rotation_utils.h"

namespace gmmreg {

const float kPi = 3.1415926f;

void ConvertParamToRotationAndTranslation(const vnl_vector<double>& param,
                                          const int d,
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

void SetRigidTransformBound(const int d, vnl_lbfgsb* minimizer) {
  // http://public.kitware.com/vxl/doc/release/core/vnl/html/vnl__lbfgsb_8h_source.html
  vnl_vector<long> nbd;
  vnl_vector<double> lower_bound, upper_bound;
  if (d == 2) {
    nbd.set_size(3);  // (delta_x, delta_y, delta_\theta)
    nbd[0] = 0;       // delta_x unconstrained
    nbd[1] = 0;       // delta_y unconstrained
    nbd[2] = 2;       // delta_\theta has both lower and upper bounds
    lower_bound.set_size(3);
    lower_bound.fill(0);
    lower_bound[2] = -1.0 * kPi;
    upper_bound.set_size(3);
    upper_bound.fill(0);
    upper_bound[2] = kPi;
  } else if (d == 3) {
    nbd.set_size(7);  // ((q1*i + q2*j + q3*k + q4), (dx, dy, dz))
    nbd.fill(0);
    for (int i = 0; i < 4; ++i) {
      nbd[i] = 2;  // quaternion part has both lower and upper bounds
    }
    lower_bound.set_size(7);
    lower_bound.fill(0);
    for (int i = 0; i < 4; ++i) {
      lower_bound[i] = -1;
    }
    upper_bound.set_size(7);
    upper_bound.fill(0);
    for (int i = 0; i < 4; ++i) {
      upper_bound[i] = 1;
    }
  }
  minimizer->set_bound_selection(nbd);
  minimizer->set_lower_bound(lower_bound);
  minimizer->set_upper_bound(upper_bound);
}

void RigidRegistration::StartRegistration(vnl_vector<double>& params) {
  vnl_lbfgsb minimizer(*func_);
  SetRigidTransformBound(this->d_, &minimizer);
  func_->SetBase(this);
  for (unsigned int k = 0; k < this->level_; ++k) {
    // If enabled, single precision or the GPU (also single precision) at the
    // coarse levels, which cost the most (the cutoff ball covers much of the
    // shape); the last level refines in double on the CPU.
    func_->SetSinglePrecision(this->single_precision_ != 0 &&
                             k + 1 < this->level_);
    func_->SetGpu(this->gpu_ != 0 && k + 1 < this->level_);
    func_->SetScale(this->scales_[k]);
    SetParam(params);
    minimizer.set_max_function_evals(this->max_func_evals_[k]);
    minimizer.set_f_tolerance(1e-7);
    minimizer.set_x_tolerance(1e-5);
    // For more options, see
    // https://public.kitware.com/vxl/doc/release/core/vnl/html/vnl__nonlinear__minimizer_8h_source.html
    minimizer.minimize(params);
    if (minimizer.get_failure_code() < 0) {
      break;
    }
    double fxval = func_->f(params);
    std::cout << "Cost function minimized to " << fxval << std::endl
              << "# of iterations: " << minimizer.get_num_iterations() << ", "
              << "# of evaluations: " << minimizer.get_num_evaluations()
              << std::endl;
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
  const vnl_vector<double> t =
      scene_centroid_ + scene_scale() * t_n - R * model_centroid_;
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

void RigidRegistration::SetParam(vnl_vector<double>& x0) {
  x0 = this->param_rigid_;
}

void RigidRegistration::PerformTransform(const vnl_vector<double>& x) {
  vnl_matrix<double> translation;
  vnl_matrix<double> rotation;
  vnl_matrix<double> ones;
  ones.set_size(this->m_, 1);
  ones.fill(1);
  ConvertParamToRotationAndTranslation(x, this->d_, rotation, translation);
  this->transformed_model_ =
      this->model_ * rotation.transpose() + ones * translation;
  this->param_rigid_ = x;
}

void RigidRegistration::SaveResults(const std::string& config_file,
                                    const vnl_vector<double>& params) {
  SaveElapsedTime(config_file);

  const std::string transformed_file =
      gmmreg::GetConfigString(this->common_section_, "transformed_model", "",
                              config_file);
  this->SaveTransformed(transformed_file.c_str(), params, config_file);

  const std::string final_rigid_file =
      gmmreg::GetConfigString(this->common_section_, "final_rigid", "",
                              config_file);
  SaveVectorToAsciiFile(final_rigid_file.c_str(), this->param_rigid_);

  vnl_matrix<double> matrix;
  GetTransformMatrix(&matrix);
  const std::string final_matrix_file =
      gmmreg::GetConfigString(this->common_section_, "final_rigid_matrix", "",
                              config_file);
  SaveMatrixToAsciiFile(final_matrix_file.c_str(), matrix);
}

void RigidRegistration::PrepareOwnOptions(const std::string& config_file) {
  this->MultiScaleOptions(config_file);
}

}  // namespace gmmreg
