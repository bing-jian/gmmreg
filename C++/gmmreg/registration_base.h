#ifndef GMMREG_REGISTRATION_BASE_H_
#define GMMREG_REGISTRATION_BASE_H_

#ifdef WIN32
#include <windows.h>
#endif

#include <cstring>
#include <memory>
#include <vector>
#include <vnl/vnl_vector.h>
#include <vnl/vnl_matrix.h>

#include "gmmreg/utils/config.h"

#include "gmmreg/utils/kdtree_gauss_transform.h"

namespace gmmreg {

// All data needed to run a registration without a config file.
// Unused init-param fields stay size-0 (unset); the concrete class uses its
// own field and falls back to identity / zero when nothing is supplied.
struct RegistrationInput {
  // Point sets (required).
  vnl_matrix<double> model;
  vnl_matrix<double> scene;

  // Control points (optional). Empty → use model as ctrl_pts.
  vnl_matrix<double> ctrl_pts;

  // Optimization options.
  bool normalize = true;
  std::vector<double> scales        = {1.0};
  std::vector<int>    max_func_evals = {100};

  // Init params: set the one field relevant to the registration method.
  // Leave empty (size 0) to start from identity / zero displacement.
  vnl_vector<double> init_rigid;   // RigidRegistration: [tx,ty,theta] or 7-D
  vnl_matrix<double> init_affine;  // TpsRegistration: (d+1) x d
  vnl_matrix<double> init_tps;     // TpsRegistration: (n-d-1) x d
  vnl_matrix<double> init_grbf;    // GrbfRegistration: n x d
  vnl_matrix<double> init_params;  // EmRegistration: n x d
};

class RegistrationBase {
 public:
  RegistrationBase() = default;

  // Reads the config, registers, and saves the results. Returns -1, without
  // registering, if the inputs named in the config cannot be read.
  int Run(const std::string& config_file);

  // Set model and scene directly (bypasses file I/O; useful for testing).
  // Returns 0 on success, -1 if model and scene have different column counts.
  int SetModelAndScene(const vnl_matrix<double>& model,
                       const vnl_matrix<double>& scene);

  // (Re)build kd-trees from the current model_ and scene_.
  // Call after SetModelAndScene or after any in-place data change.
  void BuildTrees();

  // Prepare data and optimization options without running registration.
  // Handles normalization, kd-trees, ctrl_pts, and basis kernel.
  // Returns 0 on success, -1 on bad arguments.
  int Prepare(const RegistrationInput& input);

  // Run registration using whatever init params are currently set.
  // Call Prepare() and a concrete-class SetInitParams() overload first.
  int RunRegistration();

  // Convenience: Prepare + ApplyInitParams + RunRegistration in one call.
  // Returns 0 on success, -1 on bad arguments.
  int RunWithData(const RegistrationInput& input);

  // Access the registered (and, if normalize=true, denormalized) model.
  const vnl_matrix<double>& GetTransformedModel() const {
    return transformed_model_;
  }

  virtual void PerformTransform(const vnl_vector<double>&) = 0;
  virtual double BendingEnergy() = 0;  // serving as a regularization term
  virtual void ComputeGradient(const double lambda,
      const vnl_matrix<double>& gradient, vnl_matrix<double>& grad_all) = 0;

  virtual ~RegistrationBase() = default;

 protected:
  /* m: # of points in model */
  /* s: # of points in scene */
  /* n: # of points in ctrl_pts */
  /* d: dimensionality, e.g. 2 for 2D points, 3 for 3D points */
  int m_, n_, s_, d_;

  // each row is a sample point
  vnl_matrix<double> model_, scene_, ctrl_pts_, transformed_model_;
  std::unique_ptr<NanoflannTree<double>> scene_tree_;

  double sigma_, lambda_;
  vnl_matrix<double> kernel_;
  int normalize_;
  vnl_vector<double> model_centroid_, scene_centroid_;
  std::string section_;
  std::string common_section_ = "FILES";

  unsigned int level_;
  // Nonzero: the hash grid may sum in single precision at every level but
  // the last ('single_precision' in the config; default 0).
  int single_precision_ = 0;
  // Nonzero: the Gauss transforms run on the GPU at every level but the last,
  // if this build has the CUDA path and a GPU is present ('gpu' in the
  // config; default 0). Reset to 0, with a warning, when they are not.
  int gpu_ = 0;
  std::vector<float> scales_;
  std::vector<int> max_func_evals_;

  // Load input data from files
  virtual int PrepareInput(const std::string& config_file);
  int SetCtrlPts(const char* filename);
  void SaveTransformed(const char* filename,
      const vnl_vector<double>&, const std::string& config_file);
  void MultiScaleOptions(const std::string& config_file);
  void DenormalizeAll();
  int Initialize(const std::string& config_file);

  // Normalizes model_ and scene_ in place (each centered on its own
  // centroid). Uses one shared scale (the scene's) when
  // SharedScaleNormalization() is true, otherwise each set's own RMS radius.
  void NormalizeModelAndScene();

  // True when model and scene must be normalized with the same scale. A rigid
  // transform cannot absorb a scale change, so with separate scales rigid
  // registration would fit a fixed-scale similarity instead.
  virtual bool SharedScaleNormalization() const { return false; }

  double model_scale() const { return model_scale_; }
  double scene_scale() const { return scene_scale_; }

  void SaveElapsedTime(const std::string& config_file);

  friend class RigidCostFunction;
  friend class TpsCostFunction;
  friend class GrbfCostFunction;

 private:
  double model_scale_, scene_scale_;
  double elapsed_time_in_ms_;
  double initialization_time_in_ms_;

  void PrepareCommonOptions(const std::string& config_file);
  void SaveJsonOutput(const std::string& config_file, const vnl_vector<double>& params);

  virtual void PrepareOwnOptions(const std::string& config_file) = 0;
  virtual void PrepareBasisKernel() = 0;
  virtual int SetInitParams(const std::string& config_file) = 0;
  virtual void SaveResults(const std::string& config_file,
      const vnl_vector<double>&) = 0;
  virtual void StartRegistration(vnl_vector<double>& params) = 0;

  // Apply init params from a RegistrationInput. Subclasses override to read
  // their specific field; the default falls back to file-based identity init.
  virtual void ApplyInitParams(const RegistrationInput& input);

  // Return false to skip ctrl_pts setup in Prepare() (e.g. RigidRegistration).
  virtual bool NeedsCtrlPts() const { return true; }
};

}  // namespace gmmreg

#endif  // GMMREG_REGISTRATION_BASE_H_
