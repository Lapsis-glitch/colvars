// -*- c++ -*-

// This file is part of the Collective Variables module (Colvars).
// The original version of Colvars and its updates are located at:
// https://github.com/Colvars/colvars
// Please update all Colvars source files before making any changes.
// If you wish to distribute your changes, please submit them to the
// Colvars repository at GitHub.

// Path-tube bias. See colvarbias_pathtube.h for an overview of the two
// modes (prescribed / adaptive); the adaptive mode relaxes the envelope
// toward the empirical PMF contour. Algorithm of record is the Python
// reference at
//   wtm_eabf/bias/pathtube.py
// and the spec at
//   notes/colvars_implementation_spec.md
//
// Revision (Aug 2026, JCP revision): lowerWall defaults to off; jacobianDim
// defaults to the embedding dimension of the z path colvar (with the metric
// convention, squared vs distance-like, taken from the component type); the
// harmonic fallback is z_max = (2 beta dF/d_perp)<dz> for a squared-distance
// z (see adapt_contour_bin); the floor defaults to the colvars' own reference
// path and zFloorAdaptive is refused; outputProfileFile reports per bin
// whether the wall came from the resolved contour or from the fallback.
//
// PHASE 1 (this file): class skeleton. All non-trivial methods are
// stubs returning success / empty streams. Subsequent phases fill in:
//   P2: init()  + profile loaders + path-file z_floor seed
//   P3: update() shared per-step machinery
//   P4: contour adaptation
//   P6: NEW features (jacobianDim, anchored, freezeTube, flatPmf*)
//   P7: traj + profile output
//   P8: state I/O

#include <algorithm>
#include <cctype>
#include <cmath>
#include <iomanip>
#include <istream>
#include <limits>
#include <memory>
#include <ostream>
#include <sstream>
#include <string>
#include <vector>

#include "colvar.h"
#include "colvar_arithmeticpath.h"
#include "colvarbias_pathtube.h"
#include "colvarcomp.h"
#include "colvarmodule.h"
#include "colvarparse.h"
#include "colvarproxy.h"
#include "colvars_memstream.h"
#include "colvarvalue.h"


namespace {

// Helper that exposes get_key_string_value publicly so we can pull the
// raw component block (aspathCV { ... }) out of a colvar's config text.
class pathtube_parse_helper : public colvarparse {
public:
  pathtube_parse_helper(colvarmodule *cvmodule_in)
    : colvarparse(cvmodule_in) {}
  using colvarparse::get_key_string_value;
};


std::string trim_left_copy(std::string const &line)
{
  size_t const pos = line.find_first_not_of(" \t\r\n");
  if (pos == std::string::npos) return std::string();
  return line.substr(pos);
}


bool line_starts_with_keyword(std::string const &line, char const *keyword)
{
  std::string const trimmed = trim_left_copy(line);
  std::string const key(keyword);
  if (trimmed.size() < key.size()) return false;
  if (trimmed.compare(0, key.size(), key) != 0) return false;
  return (trimmed.size() == key.size()) ||
         std::isspace(static_cast<unsigned char>(trimmed[key.size()]));
}


// Inject pathFile into the raw component config (replacing any existing).
std::string replace_path_file_keyword(std::string const &component_conf,
                                      std::string const &path_file)
{
  // Empty path_file: keep the component's own pathFile (used when the
  // pathtube probes the z colvar to learn its dimensionality / metric, and
  // when the floor defaults to the colvar's own reference path).
  if (path_file.empty()) return component_conf;
  std::istringstream is(component_conf);
  std::ostringstream os;
  std::string line;
  while (std::getline(is, line)) {
    if (line_starts_with_keyword(line, "pathFile")) continue;
    os << line << "\n";
  }
  os << "pathFile " << path_file << "\n";
  return os.str();
}


// Abstract evaluator interface. Concrete subclasses below handle the
// aspath/azpath (arithmetic) and gspath/gzpath (geometric) families.
class pathtube_path_evaluator {
public:
  virtual ~pathtube_path_evaluator() {}
  virtual int init_component(std::string const &component_conf,
                             std::string const &path_file) = 0;
  virtual int evaluate_reference_frames(std::vector<cvm::real> &values,
                                        colvarmodule *cvmodule) = 0;
  /// Number of CVs the path is built on = embedding dimension D_eff
  /// (perpendicular dimensionality d_perp = D_eff - 1).
  virtual size_t num_path_cvs() const = 0;
  /// True if the orthogonal coordinate is locally a squared displacement
  /// (arithmetic path variables), false if it is distance-like (geometric).
  virtual bool squared_metric() const = 0;
};


struct pathtube_arithmetic_base
  : public ArithmeticPathCV::ArithmeticPathBase<cvm::real> {
  cvm::real get_lambda() const { return lambda; }
};


template <typename path_type>
class pathtube_arithmetic_path_evaluator : public path_type,
                                           public pathtube_path_evaluator {
public:
  int init_component(std::string const &component_conf,
                     std::string const &path_file)
  {
    std::string const conf = replace_path_file_keyword(component_conf, path_file);
    int error_code = path_type::init(conf);
    if (error_code != COLVARS_OK) return error_code;
    lambda_value = -1.0;
    this->get_keyval(conf, "lambda", lambda_value, lambda_value);
    weights.assign(this->cv.size(), 1.0);
    this->get_keyval(conf, "weights", weights, weights);
    return COLVARS_OK;
  }

  size_t num_path_cvs() const override { return this->cv.size(); }
  bool squared_metric() const override { return true; }

  int evaluate_reference_frames(std::vector<cvm::real> &values,
                                colvarmodule *cvmodule_in) override
  {
    if (this->ref_cv.size() < 2) {
      return cvm::error_static("Error: pathtube path-based z_floor "
                               "initialization requires at least 2 "
                               "path images.\n", COLVARS_INPUT_ERROR);
    }
    values.clear();
    values.reserve(this->ref_cv.size());
    for (size_t i = 0; i < this->ref_cv.size(); ++i) {
      values.push_back(evaluate_frame(this->ref_cv[i], cvmodule_in));
    }
    return COLVARS_OK;
  }

private:
  cvm::real lambda_value = -1.0;
  std::vector<cvm::real> weights;

  cvm::real evaluate_frame(std::vector<colvarvalue> const &frame_values,
                           colvarmodule *cvmodule_in)
  {
    pathtube_arithmetic_base path;
    path.initialize(this->cv.size(), this->total_reference_frames,
                    lambda_value, weights, cvmodule_in);
    if (path.get_lambda() < 0.0) {
      std::vector<cvm::real> rmsd_between_refs(
        this->total_reference_frames - 1, 0.0);
      this->computeDistanceBetweenReferenceFrames(rmsd_between_refs);
      path.reComputeLambda(rmsd_between_refs);
    }

    std::vector<std::vector<colvarvalue>> frame_element_distances(
      this->total_reference_frames,
      std::vector<colvarvalue>(this->cv.size(),
                               colvarvalue(colvarvalue::Type::type_notset)));

    for (size_t i_frame = 0; i_frame < this->ref_cv.size(); ++i_frame) {
      for (size_t i_cv = 0; i_cv < this->cv.size(); ++i_cv) {
        colvarvalue const ref_cv_value(this->ref_cv[i_frame][i_cv]);
        colvarvalue const current_cv_value(frame_values[i_cv]);
        if (current_cv_value.type() == colvarvalue::type_scalar) {
          frame_element_distances[i_frame][i_cv] =
            0.5 * this->cv[i_cv]->dist2_lgrad(
              this->cv[i_cv]->sup_coeff *
                (cvm::pow(current_cv_value.real_value, this->cv[i_cv]->sup_np)),
              ref_cv_value.real_value);
        } else {
          frame_element_distances[i_frame][i_cv] =
            0.5 * this->cv[i_cv]->dist2_lgrad(
              this->cv[i_cv]->sup_coeff * current_cv_value,
              ref_cv_value);
        }
      }
    }

    cvm::real value = 0.0;
    this->path_value(path, frame_element_distances, value);
    return value;
  }

  static void path_value(pathtube_arithmetic_base &path,
                         std::vector<std::vector<colvarvalue>> const &frame_element_distances,
                         cvm::real &value);
};


template <>
void pathtube_arithmetic_path_evaluator<colvar::aspathCV>::path_value(
  pathtube_arithmetic_base &path,
  std::vector<std::vector<colvarvalue>> const &frame_element_distances,
  cvm::real &value)
{
  path.computeValue(frame_element_distances, &value, NULL);
}


template <>
void pathtube_arithmetic_path_evaluator<colvar::azpathCV>::path_value(
  pathtube_arithmetic_base &path,
  std::vector<std::vector<colvarvalue>> const &frame_element_distances,
  cvm::real &value)
{
  path.computeValue(frame_element_distances, NULL, &value);
}


template <typename path_type, bool return_s>
class pathtube_geometric_path_evaluator : public path_type,
                                          public pathtube_path_evaluator {
public:
  int init_component(std::string const &component_conf,
                     std::string const &path_file)
  {
    return path_type::init(replace_path_file_keyword(component_conf, path_file));
  }

  size_t num_path_cvs() const override { return this->cv.size(); }
  bool squared_metric() const override { return false; }

  int evaluate_reference_frames(std::vector<cvm::real> &values,
                                colvarmodule * /* cvmodule_in */) override
  {
    if (this->ref_cv.size() < 2) {
      return cvm::error_static("Error: pathtube path-based z_floor "
                               "initialization requires at least 2 "
                               "path images.\n", COLVARS_INPUT_ERROR);
    }
    values.clear();
    values.reserve(this->ref_cv.size());
    for (size_t i = 0; i < this->ref_cv.size(); ++i) {
      values.push_back(evaluate_frame(this->ref_cv[i]));
    }
    return COLVARS_OK;
  }

private:
  void compute_distances(std::vector<colvarvalue> const &frame_values,
                         std::vector<cvm::real> &result) const
  {
    for (size_t i_frame = 0; i_frame < this->ref_cv.size(); ++i_frame) {
      cvm::real rmsd_i = 0.0;
      for (size_t i_cv = 0; i_cv < this->cv.size(); ++i_cv) {
        colvarvalue const ref_cv_value(this->ref_cv[i_frame][i_cv]);
        colvarvalue const current_cv_value(frame_values[i_cv]);
        if (current_cv_value.type() == colvarvalue::type_scalar) {
          rmsd_i += this->cv[i_cv]->dist2(
            this->cv[i_cv]->sup_coeff *
              (cvm::pow(current_cv_value.real_value, this->cv[i_cv]->sup_np)),
            ref_cv_value.real_value);
        } else {
          rmsd_i += this->cv[i_cv]->dist2(
            this->cv[i_cv]->sup_coeff * current_cv_value,
            ref_cv_value);
        }
      }
      rmsd_i /= cvm::real(this->cv.size());
      result[i_frame] = cvm::sqrt(rmsd_i);
    }
  }

  cvm::real evaluate_frame(std::vector<colvarvalue> const &frame_values)
  {
    compute_distances(frame_values, this->frame_distances);
    this->determineClosestFrames();

    for (size_t i_cv = 0; i_cv < this->cv.size(); ++i_cv) {
      colvarvalue const f1_ref_cv_i_value(this->ref_cv[this->min_frame_index_1][i_cv]);
      colvarvalue const f2_ref_cv_i_value(this->ref_cv[this->min_frame_index_2][i_cv]);
      colvarvalue const current_cv_value(frame_values[i_cv]);
      if (current_cv_value.type() == colvarvalue::type_scalar) {
        this->v1[i_cv] = f1_ref_cv_i_value.real_value -
                         this->cv[i_cv]->sup_coeff *
                           (cvm::pow(current_cv_value.real_value,
                                     this->cv[i_cv]->sup_np));
        this->v2[i_cv] = this->cv[i_cv]->sup_coeff *
                           (cvm::pow(current_cv_value.real_value,
                                     this->cv[i_cv]->sup_np)) -
                         f2_ref_cv_i_value.real_value;
      } else {
        this->v1[i_cv] = f1_ref_cv_i_value -
                         this->cv[i_cv]->sup_coeff * current_cv_value;
        this->v2[i_cv] = this->cv[i_cv]->sup_coeff * current_cv_value -
                         f2_ref_cv_i_value;
      }
      this->cv[i_cv]->wrap(this->v1[i_cv]);
      this->cv[i_cv]->wrap(this->v2[i_cv]);
      if (!return_s) {
        this->v4[i_cv] = f1_ref_cv_i_value - f2_ref_cv_i_value;
        this->cv[i_cv]->wrap(this->v4[i_cv]);
      }
    }

    if (this->min_frame_index_3 < 0 || this->min_frame_index_3 > this->M) {
      for (size_t i_cv = 0; i_cv < this->cv.size(); ++i_cv) {
        this->v3[i_cv] = this->ref_cv[this->min_frame_index_1][i_cv] -
                         this->ref_cv[this->min_frame_index_2][i_cv];
        this->cv[i_cv]->wrap(this->v3[i_cv]);
      }
    } else {
      for (size_t i_cv = 0; i_cv < this->cv.size(); ++i_cv) {
        this->v3[i_cv] = this->ref_cv[this->min_frame_index_3][i_cv] -
                         this->ref_cv[this->min_frame_index_1][i_cv];
        this->cv[i_cv]->wrap(this->v3[i_cv]);
      }
    }

    this->v1v1 = cvm::real();
    this->v2v2 = cvm::real();
    this->v3v3 = cvm::real();
    this->v1v3 = cvm::real();
    if (!return_s) {
      this->v1v4 = cvm::real();
      this->v4v4 = cvm::real();
    }
    for (size_t i_elem = 0; i_elem < this->v1.size(); ++i_elem) {
      this->v1v1 += this->v1[i_elem] * this->v1[i_elem];
      this->v2v2 += this->v2[i_elem] * this->v2[i_elem];
      this->v3v3 += this->v3[i_elem] * this->v3[i_elem];
      this->v1v3 += this->v1[i_elem] * this->v3[i_elem];
      if (!return_s) {
        this->v1v4 += this->v1[i_elem] * this->v4[i_elem];
        this->v4v4 += this->v4[i_elem] * this->v4[i_elem];
      }
    }

    this->f = (cvm::sqrt(this->v1v3 * this->v1v3 -
                         this->v3v3 * (this->v1v1 - this->v2v2)) -
               this->v1v3) / this->v3v3;
    if (return_s) {
      return this->m / this->M +
             static_cast<double>(this->sign) *
               ((this->f - 1.0) / (2.0 * this->M));
    }

    this->dx = 0.5 * (this->f - 1.0);
    this->zz = this->v1v1 + 2.0 * this->dx * this->v1v4 +
               this->dx * this->dx * this->v4v4;
    if (this->use_z_square) {
      return this->zz;
    }
    return cvm::sqrt(cvm::fabs(this->zz));
  }
};


// Factory: probe the colvar's config for any of the supported path
// component keywords and return an appropriately-typed evaluator. The
// returned evaluator is already initialized with the path images.
std::unique_ptr<pathtube_path_evaluator>
make_path_evaluator(colvar *cv, std::string const &path_file,
                    colvarmodule *cvmodule_in)
{
  pathtube_parse_helper parser(cvmodule_in);
  std::string component_conf;
  std::unique_ptr<pathtube_path_evaluator> evaluator;

  if (parser.get_key_string_value(cv->get_config(), "azpathCV", component_conf)) {
    evaluator.reset(new pathtube_arithmetic_path_evaluator<colvar::azpathCV>());
  } else if (parser.get_key_string_value(cv->get_config(), "aspathCV", component_conf)) {
    evaluator.reset(new pathtube_arithmetic_path_evaluator<colvar::aspathCV>());
  } else if (parser.get_key_string_value(cv->get_config(), "gzpathCV", component_conf)) {
    evaluator.reset(new pathtube_geometric_path_evaluator<colvar::gzpathCV, false>());
  } else if (parser.get_key_string_value(cv->get_config(), "gspathCV", component_conf)) {
    evaluator.reset(new pathtube_geometric_path_evaluator<colvar::gspathCV, true>());
  } else {
    return std::unique_ptr<pathtube_path_evaluator>();
  }

  if (evaluator->init_component(component_conf, path_file) != COLVARS_OK) {
    return std::unique_ptr<pathtube_path_evaluator>();
  }
  return evaluator;
}

} // anonymous namespace


colvarbias_pathtube::colvarbias_pathtube(colvarmodule *cvmodule_in,
                                         char const *key)
  : colvarbias(cvmodule_in, key)
{
  // The tube is a geometric restraint on the physical (z, s): like
  // harmonicWalls it evaluates the actual colvar values and applies its forces
  // to the atoms, bypassing any extended-Lagrangian coordinate attached to s
  // (or z). Otherwise, with an eABF-style extended s, the wall geometry would
  // follow the fictitious variable and the s-component of the wall force
  // (-dU/ds, nonzero wherever the envelope has slope) would push the
  // fictitious particle instead of the system, leaving the physical system
  // in a non-conservative force field and biasing F(s).
  // Keyword bypassExtendedLagrangian (default on) can turn this off.
  provide(f_cvb_bypass_ext_lagrangian);
  set_enabled(f_cvb_bypass_ext_lagrangian);
}


colvarbias_pathtube::~colvarbias_pathtube() = default;


// ---------------- init ----------------

int colvarbias_pathtube::init(std::string const &conf)
{
  int error_code = colvarbias::init(conf);
  if (error_code != COLVARS_OK) return error_code;

  enable(f_cvb_apply_force);
  enable(f_cvb_scalar_variables);
  enable(f_cvb_history_dependent);

  // Two scalar colvars: z, then s.
  if (num_variables() != 2) {
    return cvmodule->error("Error: pathtube bias \"" + name +
                           "\" requires exactly two colvars (z then s); got " +
                           cvm::to_str(num_variables()) + ".\n",
                           COLVARS_INPUT_ERROR);
  }
  for (size_t i = 0; i < num_variables(); i++) {
    if (colvars[i]->value().type() != colvarvalue::type_scalar) {
      return cvmodule->error("Error: pathtube bias \"" + name +
                             "\" requires scalar colvars; \"" + colvars[i]->name +
                             "\" is not scalar.\n", COLVARS_INPUT_ERROR);
    }
  }

  // ---- Mode + adapt method ----
  std::string mode_str = "adaptive";
  get_keyval(conf, "mode", mode_str, mode_str);
  if (mode_str == "prescribed")    mode = MODE_PRESCRIBED;
  else if (mode_str == "adaptive") mode = MODE_ADAPTIVE;
  else {
    return cvmodule->error("Error: pathtube \"mode\" must be prescribed or "
                           "adaptive; got \"" + mode_str + "\".\n",
                           COLVARS_INPUT_ERROR);
  }

  get_keyval(conf, "zMaxAsymmetric", z_max_asymmetric, z_max_asymmetric);

  // ---- s-grid + wall ----
  get_keyval(conf, "forceConstant", force_k,       force_k);
  get_keyval(conf, "nBins",         n_bins,        n_bins);
  get_keyval(conf, "binSmoothing",  bin_smoothing, bin_smoothing);

  std::vector<cvm::real> s_range_in;
  if (!get_keyval(conf, "sRange", s_range_in, std::vector<cvm::real>())) {
    return cvmodule->error("Error: pathtube requires keyword sRange "
                           "(two reals: s_min s_max).\n", COLVARS_INPUT_ERROR);
  }
  if (s_range_in.size() != 2) {
    return cvmodule->error("Error: pathtube sRange must contain exactly two "
                           "reals (s_min s_max).\n", COLVARS_INPUT_ERROR);
  }
  s_min = s_range_in[0];
  s_max = s_range_in[1];

  // ---- Envelope ----
  get_keyval(conf, "zMaxInitial", z_max_initial, z_max_initial);
  get_keyval(conf, "zMaxMin",     z_max_min,     z_max_min);
  get_keyval(conf, "zMaxMax",     z_max_max,     z_max_max);
  get_keyval(conf, "zMaxProfileFile", z_max_profile_file, std::string(""));
  get_keyval(conf, "outputZMaxProfileFile",
             output_z_max_profile_file, std::string(""));

  // dF default = 1 kT at target temperature.
  cvm::real const T_target  = cvmodule->proxy->target_temperature();
  cvm::real const kT_target = cvmodule->proxy->boltzmann() * T_target;
  cvm::real const dF_default = 1.0 * kT_target;
  get_keyval(conf, "zMaxFreeEnergyTarget", z_max_dF_target, dF_default);

  // ---- Adaptation ----
  get_keyval(conf, "adaptStride",     adapt_stride,      adapt_stride);
  get_keyval(conf, "adaptStartSteps", adapt_start_steps, adapt_start_steps);
  get_keyval(conf, "adaptRelaxTime",  adapt_relax_time,  adapt_relax_time);

  // ---- Histogram ----
  get_keyval(conf, "nZHistBins", n_z_hist_bins, n_z_hist_bins);
  get_keyval(conf, "zHistAutoRange", z_hist_auto_range, z_hist_auto_range);

  // ---- Sample gating ----
  get_keyval(conf, "minSamples",  n_min,  n_min);
  get_keyval(conf, "fullSamples", n_full, n_full);

  // ---- z_floor ----
  get_keyval(conf, "zFloorAdaptive",   z_floor_adaptive,   z_floor_adaptive);
  get_keyval(conf, "zFloorInitial",    z_floor_initial,    z_floor_initial);
  get_keyval(conf, "zFloorRelaxTime",  z_floor_relax_time, adapt_relax_time);
  get_keyval(conf, "zFloorProfileFile", z_floor_profile_file, std::string(""));
  get_keyval(conf, "zFloorPathFile",    z_floor_path_file,    std::string(""));
  get_keyval(conf, "outputZFloorProfileFile",
             output_z_floor_profile_file, std::string(""));

  if (z_floor_adaptive) {
    return cvmodule->error("Error: pathtube zFloorAdaptive is not supported: "
                           "the floor z_floor(s) must follow the reference "
                           "path (zFloorPathFile, or the z colvar's own path "
                           "by default) or be prescribed (zFloorProfileFile). "
                           "The harmonic fallback and the Jacobian correction "
                           "assume an on-path floor.\n",
                           COLVARS_INPUT_ERROR);
  }
  z_floor_active = !z_floor_profile_file.empty()
                || !z_floor_path_file.empty()
                || (z_floor_initial != 0.0);

  // ---- NEW (spec §6) ----
  get_keyval(conf, "anchored",            anchored,             anchored);
  get_keyval(conf, "anchoredBand",        anchored_band,        anchored_band);
  get_keyval(conf, "anchorMinFraction",   anchor_min_fraction,  anchor_min_fraction);
  get_keyval(conf, "freezeTube",          frozen,               frozen);
  get_keyval(conf, "adiabaticEnvelope",   adiabatic_envelope,   adiabatic_envelope);
  get_keyval(conf, "lowerWall",           lower_wall,           lower_wall);
  get_keyval(conf, "wallReweight",        wall_reweight,        wall_reweight);
  jacobian_dim_given =
    get_keyval(conf, "jacobianDim",       jacobian_dim,         jacobian_dim);
  get_keyval(conf, "flatPmfWidenAfter",   flat_pmf_widen_after, flat_pmf_widen_after);
  get_keyval(conf, "flatPmfWidenFactor",  flat_pmf_widen_factor, flat_pmf_widen_factor);
  get_keyval(conf, "flatPmfMaxWidens",    flat_pmf_max_widens,  flat_pmf_max_widens);

  // ---- Output ----
  get_keyval(conf, "outputEnvelope",    output_envelope,     output_envelope);
  get_keyval(conf, "outputProfileFreq", output_profile_freq, output_profile_freq);
  // Bias output scheduling is owned by colvarbias::output_freq. Without
  // propagating this pathtube-specific keyword, profiles are written at the
  // generic restart frequency instead of outputProfileFreq.
  if (output_profile_freq > 0) {
    output_freq = output_profile_freq;
  }
  get_keyval(conf, "outputProfileFile", output_profile_file,
             std::string(name + ".profile"));
  get_keyval(conf, "output2DPmfFile",   output_2d_pmf_file, std::string(""));
  get_keyval(conf, "outputHistory",     output_history,    output_history);
  get_keyval(conf, "outputEvaluation",  output_evaluation, output_evaluation);
  get_keyval(conf, "historyFreq",       history_freq,      history_freq);
  if (output_evaluation && !output_history) {
    cvmodule->log("Pathtube bias \"" + name + "\": outputEvaluation implies "
                  "outputHistory; enabling history output.\n");
    output_history = true;
  }
  if (history_freq == 0) history_freq = output_profile_freq;
  output_history_file = name + ".history";
  output_eval_file    = name + ".eval";

  // ---- Validation ----
  if (n_bins < 2)
    return cvmodule->error("Error: pathtube nBins must be >= 2.\n",
                           COLVARS_INPUT_ERROR);
  if (!(s_min < s_max))
    return cvmodule->error("Error: pathtube sRange must satisfy "
                           "s_min < s_max.\n", COLVARS_INPUT_ERROR);
  if (bin_smoothing < 0.5)
    return cvmodule->error("Error: pathtube binSmoothing must be >= 0.5.\n",
                           COLVARS_INPUT_ERROR);
  if (!(z_max_min > 0.0 && z_max_min <= z_max_initial &&
        z_max_initial <= z_max_max))
    return cvmodule->error("Error: pathtube requires 0 < zMaxMin <= "
                           "zMaxInitial <= zMaxMax.\n", COLVARS_INPUT_ERROR);
  if (force_k < 0.0)
    return cvmodule->error("Error: pathtube forceConstant must be >= 0.\n",
                           COLVARS_INPUT_ERROR);
  if (mode == MODE_PRESCRIBED && z_max_profile_file.empty())
    return cvmodule->error("Error: pathtube mode=prescribed requires "
                           "zMaxProfileFile.\n", COLVARS_INPUT_ERROR);
  if (mode == MODE_ADAPTIVE) {
    if (z_max_dF_target <= 0.0)
      return cvmodule->error("Error: pathtube zMaxFreeEnergyTarget must be > 0.\n",
                             COLVARS_INPUT_ERROR);
    if (!(n_min < n_full))
      return cvmodule->error("Error: pathtube requires minSamples < fullSamples.\n",
                             COLVARS_INPUT_ERROR);
    if (adapt_stride < 1)
      return cvmodule->error("Error: pathtube adaptStride must be >= 1.\n",
                             COLVARS_INPUT_ERROR);
    if (adapt_relax_time < 1.0)
      return cvmodule->error("Error: pathtube adaptRelaxTime must be >= 1.\n",
                             COLVARS_INPUT_ERROR);
    if (n_z_hist_bins < 4)
      return cvmodule->error("Error: pathtube nZHistBins must be >= 4.\n",
                             COLVARS_INPUT_ERROR);
  }
  if (z_floor_active) {
    if (!z_floor_profile_file.empty() && !z_floor_path_file.empty())
      return cvmodule->error("Error: pathtube cannot use both "
                             "zFloorProfileFile and zFloorPathFile.\n",
                             COLVARS_INPUT_ERROR);
    if (z_floor_relax_time < 1.0)
      return cvmodule->error("Error: pathtube zFloorRelaxTime must be >= 1.\n",
                             COLVARS_INPUT_ERROR);
  }
  if (jacobian_dim < 0)
    return cvmodule->error("Error: pathtube jacobianDim must be >= 0.\n",
                           COLVARS_INPUT_ERROR);
  if (flat_pmf_widen_after <= 0 ||
      flat_pmf_widen_factor < 1.0 ||
      flat_pmf_max_widens < 0)
    return cvmodule->error("Error: pathtube flatPmf* parameters invalid "
                           "(flatPmfWidenAfter > 0, flatPmfWidenFactor >= 1, "
                           "flatPmfMaxWidens >= 0).\n", COLVARS_INPUT_ERROR);

  // ---- Probe the z colvar: is it a CV-based path component? ----
  // If so we learn (i) the embedding dimension D_eff = number of CVs the
  // path is built on, used as the default jacobianDim, (ii) the metric
  // convention of z (squared for a*pathCV, distance-like for g*pathCV), and
  // (iii) that the floor can be evaluated on the colvar's own reference path.
  bool z_is_path_cv = false;
  {
    std::unique_ptr<pathtube_path_evaluator> z_probe =
      make_path_evaluator(colvars[0], std::string(""), cvmodule);
    if (z_probe) {
      z_is_path_cv = true;
      jacobian_squared_metric = z_probe->squared_metric();
      size_t const d_eff = z_probe->num_path_cvs();
      if (!jacobian_dim_given) {
        jacobian_dim = static_cast<int>(d_eff);
        cvmodule->log("Pathtube bias \"" + name + "\": jacobianDim not given; "
                      "using the embedding dimension of the path colvar \"" +
                      colvars[0]->name + "\", D_eff = " + cvm::to_str(d_eff) +
                      " (d_perp = " + cvm::to_str(d_eff - 1) + ", " +
                      (jacobian_squared_metric ? "squared-distance"
                                               : "distance-like") +
                      " metric).\n");
      } else if (jacobian_dim > 0 &&
                 static_cast<size_t>(jacobian_dim) != d_eff) {
        cvmodule->log("Warning: pathtube bias \"" + name + "\": jacobianDim = " +
                      cvm::to_str(jacobian_dim) + " differs from the embedding "
                      "dimension of the path colvar (" + cvm::to_str(d_eff) +
                      "); using the given value.\n");
      }
    } else if (!jacobian_dim_given && mode == MODE_ADAPTIVE) {
      cvmodule->log("Warning: pathtube bias \"" + name + "\": jacobianDim not "
                    "given and the z colvar is not a CV-based path component; "
                    "the contour will be placed on the uncorrected histogram "
                    "free energy (jacobianDim = 0). Set jacobianDim to the "
                    "effective embedding dimension of the path to apply the "
                    "volume-element correction.\n");
    }
  }

  // ---- Derived ----
  bin_spacing       = (s_max - s_min) / static_cast<cvm::real>(n_bins);
  sigma             = bin_smoothing * bin_spacing;
  // Coefficient of the -kT ln(|dz|/dz_ref) term removed from the raw
  // histogram free energy (see jacobian_shift): for z ~ eps^2 the density
  // of states in z is z^{(d_perp-2)/2}, giving (3 - D_eff)/2; for z ~ eps it
  // is z^{d_perp-1}, giving (2 - D_eff).
  jacobian_factor   = jacobian_squared_metric
    ? (3.0 - static_cast<cvm::real>(jacobian_dim)) / 2.0
    : (2.0 - static_cast<cvm::real>(jacobian_dim));
  kT_phys           = kT_target;

  // ---- Allocate per-bin arrays ----
  z_max_plus.assign(n_bins, z_max_initial);
  hist_refilling.assign(n_bins, 0);
  z_max_minus.assign(n_bins, z_max_initial);
  z_max_plus_ref.assign(n_bins, z_max_initial);
  z_max_minus_ref.assign(n_bins, z_max_initial);
  z_floor_bin.assign(n_bins,     z_floor_active ? z_floor_initial : 0.0);
  z_floor_ref_bin.assign(n_bins, z_floor_active ? z_floor_initial : 0.0);
  n_samp.assign(n_bins, 0.0);

  // Per-bin dz-histogram geometry. Default (zHistAutoRange off): every bin
  // uses the legacy uniform [-1.5*zMaxMax, +1.5*zMaxMax] window, so behavior
  // is byte-identical to before. With zHistAutoRange on the bins re-range to
  // follow their own dz data (see update_z_hist_range), decoupled from zMaxMax.
  {
    cvm::real const legacy_half  = 1.5 * z_max_max;
    cvm::real const legacy_width = (2.0 * legacy_half) /
                                   static_cast<cvm::real>(n_z_hist_bins);
    z_hist_lo.assign(n_bins, -legacy_half);
    z_hist_bin_width.assign(n_bins, legacy_width);
  }

  if (mode == MODE_ADAPTIVE) {
    z_hist.assign(n_bins, std::vector<cvm::real>(n_z_hist_bins, 0.0));
    dz_sum_long.assign(n_bins, 0.0);
    dz_sq_long.assign(n_bins, 0.0);
    dz_weight_long.assign(n_bins, 0.0);
  }
  dz_sq_window.assign(n_bins, 0.0);
  dz_weight_window.assign(n_bins, 0.0);
  wall_hits_window  = 0;
  total_hits_window = 0;

  // NEW (spec §6): flat-PMF tracking + post-convergence avg envelope.
  contour_fail_streak.assign(n_bins, 0);
  contour_resolved.assign(n_bins, 0);
  flat_pmf_widen_counter.assign(n_bins, 0);
  z_max_plus_avg.assign(n_bins, z_max_initial);
  z_max_minus_avg.assign(n_bins, z_max_initial);
  z_max_avg_weight.assign(n_bins, 0.0);

  z_max_snapshots.clear();
  history_header_written = false;
  eval_header_written    = false;

  // ---- Load profiles ----
  if (!z_max_profile_file.empty()) {
    if (z_max_asymmetric) {
      error_code |= load_three_col_profile(z_max_profile_file,
                                           "zMaxProfileFile",
                                           z_max_plus_ref, z_max_minus_ref);
    } else {
      error_code |= load_two_col_profile(z_max_profile_file,
                                         "zMaxProfileFile",
                                         z_max_plus_ref, true);
      z_max_minus_ref = z_max_plus_ref;
    }
    if (error_code != COLVARS_OK) return error_code;
    z_max_plus  = z_max_plus_ref;
    z_max_minus = z_max_minus_ref;
    z_max_plus_avg  = z_max_plus_ref;
    z_max_minus_avg = z_max_minus_ref;
  }
  if (z_floor_active && !z_floor_profile_file.empty()) {
    error_code |= load_two_col_profile(z_floor_profile_file,
                                       "zFloorProfileFile",
                                       z_floor_ref_bin, false);
    if (error_code != COLVARS_OK) return error_code;
    z_floor_bin = z_floor_ref_bin;
  } else if (!z_floor_path_file.empty()) {
    error_code |= init_z_floor_from_path_file(z_floor_path_file);
    if (error_code != COLVARS_OK) return error_code;
  } else if (z_is_path_cv && z_floor_initial == 0.0) {
    // Default: the floor follows the reference path of the colvars themselves.
    z_floor_active = true;
    error_code |= init_z_floor_from_path_file(std::string(""));
    if (error_code != COLVARS_OK) return error_code;
    cvmodule->log("Pathtube bias \"" + name + "\": zFloorPathFile not given; "
                  "z_floor(s) evaluated on the reference path of the path "
                  "colvars themselves.\n");
  }

  // Mode prescribed => mark all bins fully sampled so the ramp is 1.
  if (mode == MODE_PRESCRIBED) {
    std::fill(n_samp.begin(), n_samp.end(), n_full);
  }

  cvmodule->log("Pathtube bias \"" + name + "\" initialized: mode=" + mode_str +
                (z_max_asymmetric ? " (asymmetric)" : " (symmetric)") +
                ", nBins=" + cvm::to_str(n_bins) +
                ", s in [" + cvm::to_str(s_min) + ", " + cvm::to_str(s_max) +
                "], dF_target=" + cvm::to_str(z_max_dF_target) + ".\n");
  if (!lower_wall) {
    cvmodule->log("  pathtube \"" + name + "\": lowerWall OFF — lower wall "
                  "disabled, z free below the floor; only the upper wall "
                  "acts and adapts.\n");
  }
  if (!is_enabled(f_cvb_bypass_ext_lagrangian)) {
    cvmodule->log("  pathtube \"" + name + "\": bypassExtendedLagrangian OFF — the tube "
                  "acts on the extended coordinates (legacy behavior).\n");
  }
  if (!wall_reweight) {
    cvmodule->log("  pathtube \"" + name + "\": wallReweight OFF — the contour is read "
                  "from the wall-biased histogram (legacy behavior).\n");
  }
  if (frozen || anchored || adiabatic_envelope || jacobian_dim > 0) {
    cvmodule->log("  pathtube NEW flags:" +
                  std::string(frozen ? " freezeTube" : "") +
                  std::string(anchored ? " anchored" : "") +
                  std::string(adiabatic_envelope ? " adiabaticEnvelope" : "") +
                  (jacobian_dim > 0
                    ? " jacobianDim=" + cvm::to_str(jacobian_dim)
                    : std::string()) +
                  ".\n");
  }

  return error_code;
}


// ---------------- update ----------------

int colvarbias_pathtube::update()
{
  // 1. Pull (z, s_raw) and clip s.
  bool const bypass = is_enabled(f_cvb_bypass_ext_lagrangian);
  cvm::real const z     = (bypass ? colvars[0]->actual_value()
                                  : colvars[0]->value()).real_value;
  cvm::real const s_raw = (bypass ? colvars[1]->actual_value()
                                  : colvars[1]->value()).real_value;
  cvm::real const s     = std::max(s_min, std::min(s_max, s_raw));
  bool const s_in_range = (s_raw >= s_min) && (s_raw <= s_max);

  // 2. Active s-bins via Gaussian kernel (cutoff at 4*sigma).
  cvm::real const cutoff = 4.0 * sigma;
  std::vector<size_t>    ja;
  std::vector<cvm::real> u, du;
  ja.reserve(n_bins);
  u.reserve(n_bins);
  du.reserve(n_bins);
  cvm::real const inv_sigma2 = (sigma > 0.0) ? (1.0 / (sigma * sigma)) : 0.0;
  for (size_t j = 0; j < n_bins; j++) {
    cvm::real const ds = s - bin_center(j);
    if (std::fabs(ds) >= cutoff) continue;
    cvm::real const uj  = std::exp(-0.5 * ds * ds * inv_sigma2);
    cvm::real const duj = -ds * inv_sigma2 * uj;
    ja.push_back(j);
    u.push_back(uj);
    du.push_back(duj);
  }
  // Python parity: if no bin is within cutoff, widen to all bins.
  if (ja.empty()) {
    ja.clear(); u.clear(); du.clear();
    for (size_t j = 0; j < n_bins; j++) {
      cvm::real const ds = s - bin_center(j);
      cvm::real const uj  = std::exp(-0.5 * ds * ds * inv_sigma2);
      cvm::real const duj = -ds * inv_sigma2 * uj;
      ja.push_back(j);
      u.push_back(uj);
      du.push_back(duj);
    }
  }
  cvm::real Z = 0.0, dZ_ds = 0.0;
  for (size_t a = 0; a < ja.size(); a++) {
    Z     += u[a];
    dZ_ds += du[a];
  }
  if (!(Z > 0.0)) {
    // Numerically impossible (Gaussian > 0 always); guard for safety.
    return cvmodule->error("Error: pathtube \"" + name + "\" — kernel "
                           "normalization Z = 0; check sigma / sRange.\n",
                           COLVARS_ERROR);
  }
  std::vector<cvm::real> W(ja.size()), dW(ja.size());
  cvm::real const inv_Z  = 1.0 / Z;
  cvm::real const inv_Z2 = inv_Z * inv_Z;
  for (size_t a = 0; a < ja.size(); a++) {
    W[a]  = u[a] * inv_Z;
    dW[a] = (du[a] * Z - u[a] * dZ_ds) * inv_Z2;
  }

  // 3. Ramped envelope per active bin; smoothed values + s-derivatives.
  std::vector<cvm::real> r(ja.size());
  cvm::real Zp_s = 0.0, Zp_p = 0.0;
  cvm::real Zm_s = 0.0, Zm_p = 0.0;
  cvm::real Zf_s = 0.0, Zf_p = 0.0;
  for (size_t a = 0; a < ja.size(); a++) {
    size_t const j = ja[a];
    r[a] = ramp(n_samp[j]);
    cvm::real const zp_eff = z_max_plus_ref[j]
                            + r[a] * (z_max_plus[j]  - z_max_plus_ref[j]);
    cvm::real const zm_eff = z_max_minus_ref[j]
                            + r[a] * (z_max_minus[j] - z_max_minus_ref[j]);
    cvm::real const zf_eff = z_floor_ref_bin[j]
                            + r[a] * (z_floor_bin[j] - z_floor_ref_bin[j]);
    Zp_s += W[a]  * zp_eff;
    Zp_p += dW[a] * zp_eff;
    Zm_s += W[a]  * zm_eff;
    Zm_p += dW[a] * zm_eff;
    Zf_s += W[a]  * zf_eff;
    Zf_p += dW[a] * zf_eff;
  }
  if (Zp_s < z_max_min) Zp_s = z_max_min;
  if (Zm_s < z_max_min) Zm_s = z_max_min;

  // 4. Wall force.
  cvm::real const dz = z - Zf_s;
  // adiabaticEnvelope: drop the d z_max/d s term so the (possibly adaptive)
  // envelope's s-gradient exerts no spurious force on the progress colvar s.
  cvm::real const Zp_p_eff = adiabatic_envelope ? 0.0 : Zp_p;
  cvm::real const Zm_p_eff = adiabatic_envelope ? 0.0 : Zm_p;
  cvm::real U = 0.0;
  cvm::real Fz = 0.0, Fs = 0.0;
  bool wall_active_now = false;
  if (dz > Zp_s) {
    cvm::real const ex = dz - Zp_s;
    U  = 0.5 * force_k * ex * ex;
    Fz = -force_k * ex;
    if (s_in_range) Fs = +force_k * ex * (Zf_p + Zp_p_eff);
    wall_active_now = true;
  } else if (lower_wall && dz < -Zm_s) {
    cvm::real const ex = -dz - Zm_s;       // positive
    U  = 0.5 * force_k * ex * ex;
    Fz = +force_k * ex;
    if (s_in_range) Fs = +force_k * ex * (Zm_p_eff - Zf_p);
    wall_active_now = true;
  }

  // 5. Emit forces + energy.
  bias_energy                 = U;
  colvar_forces[0].real_value = Fz;
  colvar_forces[1].real_value = Fs;

  // 6. Histogram + dz moments + n_samp + window accumulators.
  // The sampled conditional density is rho_wall(dz|s) = rho_0 exp(-beta U);
  // undo the wall's own bias so the contour is read from rho_0 (see
  // wall_reweight). n_samp keeps the raw kernel weight (bin occupancy).
  cvm::real const wall_rw = (wall_reweight && kT_phys > 0.0 && U > 0.0)
    ? std::exp(std::min(U / kT_phys, cvm::real(12.0)))
    : 1.0;
  if (mode == MODE_ADAPTIVE && can_accumulate_data()) {
    for (size_t a = 0; a < ja.size(); a++) {
      size_t const j = ja[a];
      cvm::real const Wj = W[a] * wall_rw;
      // Each s-bin has its own dz-histogram window, so the bin index must
      // be computed per-j inside the loop (not once for the whole stencil).
      long const k_dz = z_bin_of(dz, j);
      if (k_dz >= 0) {
        z_hist[j][static_cast<size_t>(k_dz)] += Wj;
      }
      dz_sum_long[j]       += Wj * dz;
      dz_sq_long[j]        += Wj * dz * dz;
      dz_weight_long[j]    += Wj;
      dz_sq_window[j]      += Wj * dz * dz;
      dz_weight_window[j]  += Wj;
      n_samp[j]            += W[a];
    }
    total_hits_window += 1;
    if (wall_active_now) wall_hits_window += 1;

    // 7. Post-convergence z_max_*_avg smoothing (output-only).
    for (size_t a = 0; a < ja.size(); a++) {
      size_t const j = ja[a];
      if (n_samp[j] >= n_full) {
        cvm::real const w_old = z_max_avg_weight[j];
        cvm::real const Wj    = W[a];
        cvm::real const w_new = w_old + Wj;
        z_max_plus_avg[j]  = (z_max_plus_avg[j]  * w_old + Wj * z_max_plus[j])  / w_new;
        z_max_minus_avg[j] = (z_max_minus_avg[j] * w_old + Wj * z_max_minus[j]) / w_new;
        z_max_avg_weight[j] = w_new;
      }
    }
  }

  // 8. Cache for traj output (done unconditionally so freezeTube
  //    still produces meaningful traj rows).
  last_z_max_plus  = Zp_s;
  last_z_max_minus = Zm_s;
  last_z_floor     = Zf_s;
  last_dz          = dz;
  last_wall_active = wall_active_now;

  // 9. Adapt branches. freezeTube suppresses envelope mutation but does not
  // suppress trajectory/history diagnostics.
  cvm::step_number const step = cvmodule->step_absolute();
  bool const adapt_window_open =
       (mode == MODE_ADAPTIVE)
    && !frozen
    && (step > 0)
    && (step >= adapt_start_steps)
    && ((adapt_stride > 0) ? (step % adapt_stride == 0) : false);

  // Re-size each s-bin's dz-histogram window to follow its own data
  // (zHistAutoRange). Runs before the contour estimator reads the
  // histogram, so it always sees well-resolved bins independent of zMaxMax.
  if (z_hist_auto_range && adapt_window_open) {
    for (size_t j = 0; j < n_bins; j++) {
      if (dz_weight_long[j] >= n_min) {
        update_z_hist_range(j);
      }
    }
  }

  if (adapt_window_open) {
    for (size_t j = 0; j < n_bins; j++) {
      if (dz_weight_long[j] >= n_min) {
        adapt_contour_bin(j);
      }
    }
  }

  if (adapt_window_open && z_floor_adaptive) {
    for (size_t j = 0; j < n_bins; j++) {
      if (dz_weight_long[j] >= n_min) {
        update_z_floor_bin(j);
      }
    }
  }

  // 10. Optional convergence diagnostics.
  int error_code = COLVARS_OK;
  if (output_history && history_freq > 0 && step > 0 &&
      (step % history_freq == 0)) {
    std::vector<cvm::real> snap;
    error_code |= emit_history_row(&snap);
    if (output_evaluation) {
      z_max_snapshots.push_back(std::move(snap));
      error_code |= emit_eval_row();
    }
  }

  return error_code;
}


// ---------------- output ----------------

int colvarbias_pathtube::write_output_files()
{
  int err = COLVARS_OK;
  if (output_envelope &&
      (output_profile_freq > 0
       || !output_z_max_profile_file.empty()
       || !output_z_floor_profile_file.empty()
       || !output_profile_file.empty())) {
    err |= write_profile_file();
  }
  if (!output_2d_pmf_file.empty()) {
    err |= write_2d_pmf_file();
  }
  return err;
}


std::ostream &colvarbias_pathtube::write_traj_label(std::ostream &os)
{
  size_t const w = cvmodule->cv_width;
  if (w >= 8) {
    os << " "  << cvmodule->wrap_string("z_max+_" + name, w);
    os << " "  << cvmodule->wrap_string("z_max-_" + name, w);
    os << " "  << cvmodule->wrap_string("z_floor_" + name, w);
    os << " "  << cvmodule->wrap_string("dz_"     + name, w);
    os << " "  << cvmodule->wrap_string("wall_"   + name, w);
  } else {
    os << " "  << std::setw(w) << ("zmp_" + name);
    os << " "  << std::setw(w) << ("zmm_" + name);
    os << " "  << std::setw(w) << ("zfl_" + name);
    os << " "  << std::setw(w) << ("dz_"  + name);
    os << " "  << std::setw(w) << ("wl_"  + name);
  }
  return os;
}


std::ostream &colvarbias_pathtube::write_traj(std::ostream &os)
{
  size_t const w = cvmodule->cv_width;
  size_t const p = cvmodule->cv_prec;
  os << " " << std::setprecision(p) << std::setw(w) << last_z_max_plus
     << " " << std::setprecision(p) << std::setw(w) << last_z_max_minus
     << " " << std::setprecision(p) << std::setw(w) << last_z_floor
     << " " << std::setprecision(p) << std::setw(w) << last_dz
     << " " << std::setprecision(p) << std::setw(w)
            << (last_wall_active ? 1.0 : 0.0);
  return os;
}


// ---------------- state I/O ----------------

std::string const colvarbias_pathtube::get_state_params() const
{
  std::ostringstream os;
  os << colvarbias::get_state_params();
  os << "    mode " << ((mode == MODE_PRESCRIBED) ? "prescribed" : "adaptive") << "\n";
  os << "    zMaxAsymmetric " << (z_max_asymmetric ? "yes" : "no") << "\n";
  os << "    nBins " << n_bins << "\n";
  os << "    sRange " << std::setprecision(17) << s_min << " "
                      << std::setprecision(17) << s_max << "\n";
  // NEW (spec §6) — flagged so a state from a flag-enabled run can't
  // be silently loaded into a flag-disabled run.
  os << "    anchored "          << (anchored ? "yes" : "no") << "\n";
  os << "    anchoredBand "      << (anchored_band ? "yes" : "no") << "\n";
  os << "    anchorMinFraction " << anchor_min_fraction << "\n";
  os << "    freezeTube "        << (frozen   ? "yes" : "no") << "\n";
  os << "    jacobianDim "       << jacobian_dim          << "\n";
  os << "    flatPmfWidenAfter " << flat_pmf_widen_after  << "\n";
  os << "    stateFormatVersion 2\n";
  os << "    flatPmfWidenFactor " << std::setprecision(17)
                                  << flat_pmf_widen_factor << "\n";
  os << "    flatPmfMaxWidens " << flat_pmf_max_widens   << "\n";
  return os.str();
}


int colvarbias_pathtube::set_state_params(std::string const &conf)
{
  int error_code = colvarbias::set_state_params(conf);

  // ---- Mode consistency ----
  std::string mode_in;
  bool const have_mode = colvarparse::get_keyval(conf, "mode", mode_in,
                                                 std::string(""),
                                                 colvarparse::parse_silent);
  if (have_mode) {
    if (mode_in != "prescribed" && mode_in != "adaptive") {
      return cvmodule->error("Error: pathtube state has unknown mode=\"" +
                             mode_in + "\".\n", COLVARS_INPUT_ERROR);
    }
    mode_t const state_mode = (mode_in == "prescribed") ? MODE_PRESCRIBED
                                                        : MODE_ADAPTIVE;
    if (state_mode != mode) {
      return cvmodule->error("Error: pathtube state mode=\"" + mode_in +
                             "\" mismatches current mode=\"" +
                             std::string(mode == MODE_PRESCRIBED ? "prescribed"
                                                                 : "adaptive") +
                             "\".\n", COLVARS_INPUT_ERROR);
    }
  }

  // ---- Asymmetric flag ----
  bool z_asym_in = z_max_asymmetric;
  bool const have_asym = colvarparse::get_keyval(conf, "zMaxAsymmetric",
                                                  z_asym_in,
                                                  z_max_asymmetric,
                                                  colvarparse::parse_silent);
  if (have_asym && (z_asym_in != z_max_asymmetric)) {
    return cvmodule->error("Error: pathtube state zMaxAsymmetric=" +
                           cvm::to_str(z_asym_in) +
                           " mismatches current=" +
                           cvm::to_str(z_max_asymmetric) + ".\n",
                           COLVARS_INPUT_ERROR);
  }

  // ---- nBins ----
  size_t bins_in = n_bins;
  colvarparse::get_keyval(conf, "nBins", bins_in, n_bins,
                          colvarparse::parse_silent);
  if (bins_in != n_bins)
    return cvmodule->error("Error: pathtube state nBins=" +
                           cvm::to_str(bins_in) + " mismatches current=" +
                           cvm::to_str(n_bins) + ".\n", COLVARS_INPUT_ERROR);

  // ---- sRange ----
  std::vector<cvm::real> range_in;
  colvarparse::get_keyval(conf, "sRange", range_in,
                          std::vector<cvm::real>(),
                          colvarparse::parse_silent);
  if (range_in.size() == 2) {
    cvm::real const tol = 1.0e-9 * (std::fabs(s_max - s_min) + 1.0);
    if (std::fabs(range_in[0] - s_min) > tol ||
        std::fabs(range_in[1] - s_max) > tol)
      return cvmodule->error("Error: pathtube state sRange [" +
                             cvm::to_str(range_in[0]) + ", " +
                             cvm::to_str(range_in[1]) +
                             "] mismatches current [" + cvm::to_str(s_min) +
                             ", " + cvm::to_str(s_max) + "].\n",
                             COLVARS_INPUT_ERROR);
  }

  // ---- NEW flags (warn on mismatch; do NOT auto-override so the user
  //      sees a clear error rather than a silently changed bias) ----
  bool anchored_in = anchored;
  if (colvarparse::get_keyval(conf, "anchored", anchored_in, anchored,
                              colvarparse::parse_silent)
      && anchored_in != anchored) {
    return cvmodule->error("Error: pathtube state anchored=" +
                           cvm::to_str(anchored_in) +
                           " mismatches current=" + cvm::to_str(anchored) +
                           ".\n", COLVARS_INPUT_ERROR);
  }
  int jacobian_in = jacobian_dim;
  if (colvarparse::get_keyval(conf, "jacobianDim", jacobian_in, jacobian_dim,
                              colvarparse::parse_silent)
      && jacobian_in != jacobian_dim) {
    return cvmodule->error("Error: pathtube state jacobianDim=" +
                           cvm::to_str(jacobian_in) +
                           " mismatches current=" +
                           cvm::to_str(jacobian_dim) + ".\n",
                           COLVARS_INPUT_ERROR);
  }

  // Version 1 state stores the auto-ranged histogram geometry; version 2
  // also stores convergence-evaluation snapshots. Legacy state is accepted,
  // but its histogram must be rebuilt on the current geometry after the
  // running moments have been read (see below).
  state_format_version = 0;
  colvarparse::get_keyval(conf, "stateFormatVersion", state_format_version,
                          0, colvarparse::parse_silent);
  if (state_format_version < 0 || state_format_version > 2) {
    return cvmodule->error("Error: unsupported pathtube stateFormatVersion=" +
                           cvm::to_str(state_format_version) + ".\n",
                           COLVARS_INPUT_ERROR);
  }

  // freezeTube, flatPmf* are read but not enforced — they can change
  // across restarts without invalidating prior accumulated state.

  return error_code;
}


template <typename OST>
OST &colvarbias_pathtube::write_state_data_template_(OST &os)
{
  // ---- Block 1: envelope (current + reference) + sample count ----
  write_state_data_key(os, "pathtube_envelope");
  for (size_t j = 0; j < n_bins; j++) {
    os << z_max_plus[j]      << " " << z_max_minus[j]     << " "
       << z_max_plus_ref[j]  << " " << z_max_minus_ref[j] << " "
       << z_floor_bin[j]     << " " << z_floor_ref_bin[j] << " "
       << n_samp[j]          << "\n";
  }

  // ---- Block 2: dz histogram + running moments + window moments ----
  write_state_data_key(os, "pathtube_zhist");
  if (mode == MODE_ADAPTIVE) {
    os << n_z_hist_bins << " " << wall_hits_window << " "
       << total_hits_window << "\n";
    // Counts are meaningful only together with the bin geometry. This is
    // per-s-bin when zHistAutoRange is enabled.
    for (size_t j = 0; j < n_bins; j++)
      os << z_hist_lo[j] << " " << z_hist_bin_width[j] << "\n";
    for (size_t j = 0; j < n_bins; j++) {
      for (size_t k = 0; k < n_z_hist_bins; k++) {
        os << z_hist[j][k] << ((k + 1 == n_z_hist_bins) ? "\n" : " ");
      }
    }
    for (size_t j = 0; j < n_bins; j++) {
      os << dz_sum_long[j]      << " " << dz_sq_long[j]     << " "
         << dz_weight_long[j]   << " " << dz_sq_window[j]   << " "
         << dz_weight_window[j] << "\n";
    }
  } else {
    os << "0 " << wall_hits_window << " " << total_hits_window << "\n";
    // No per-bin moments in prescribed mode (none allocated).
    for (size_t j = 0; j < n_bins; j++) {
      os << dz_sq_window[j]   << " " << dz_weight_window[j] << "\n";
    }
  }

  // ---- Block 3 (NEW spec §6): widen counters + post-conv avgs ----
  write_state_data_key(os, "pathtube_avg");
  for (size_t j = 0; j < n_bins; j++) {
    os << static_cast<long>(contour_fail_streak[j])    << " "
       << static_cast<long>(flat_pmf_widen_counter[j]) << " "
       << z_max_plus_avg[j]                            << " "
       << z_max_minus_avg[j]                           << " "
       << z_max_avg_weight[j]                          << "\n";
  }
  os << z_max_snapshots.size() << "\n";
  for (auto const &snapshot : z_max_snapshots) {
    for (size_t j = 0; j < n_bins; j++)
      os << snapshot[j] << ((j + 1 == n_bins) ? "\n" : " ");
  }

  return os;
}


// Memstream specialization — same blocks, native vector serialization.
template <>
cvm::memory_stream &
colvarbias_pathtube::write_state_data_template_<cvm::memory_stream>(
  cvm::memory_stream &os)
{
  write_state_data_key(os, "pathtube_envelope");
  os << z_max_plus << z_max_minus
     << z_max_plus_ref << z_max_minus_ref
     << z_floor_bin << z_floor_ref_bin
     << n_samp;

  write_state_data_key(os, "pathtube_zhist");
  if (mode == MODE_ADAPTIVE) {
    os << static_cast<size_t>(n_z_hist_bins)
       << wall_hits_window << total_hits_window;
    os << z_hist_lo << z_hist_bin_width;
    for (size_t j = 0; j < n_bins; j++) os << z_hist[j];
    os << dz_sum_long << dz_sq_long << dz_weight_long
       << dz_sq_window << dz_weight_window;
  } else {
    os << static_cast<size_t>(0)
       << wall_hits_window << total_hits_window;
    os << dz_sq_window << dz_weight_window;
  }

  write_state_data_key(os, "pathtube_avg");
  os << contour_fail_streak << flat_pmf_widen_counter
     << z_max_plus_avg << z_max_minus_avg << z_max_avg_weight;
  os << z_max_snapshots.size();
  for (auto const &snapshot : z_max_snapshots) os << snapshot;
  return os;
}


template <typename IST>
IST &colvarbias_pathtube::read_state_data_template_(IST &is)
{
  // ---- Block 1: envelope ----
  if (!read_state_data_key(is, "pathtube_envelope")) return is;
  for (size_t j = 0; j < n_bins; j++) {
    if (!(is >> z_max_plus[j] >> z_max_minus[j]
             >> z_max_plus_ref[j] >> z_max_minus_ref[j]
             >> z_floor_bin[j] >> z_floor_ref_bin[j]
             >> n_samp[j])) {
      cvmodule->error("Error: pathtube failed to read envelope state for "
                      "bin " + cvm::to_str(j) + ".\n", COLVARS_INPUT_ERROR);
      return is;
    }
  }

  // ---- Block 2: histogram + moments ----
  if (!read_state_data_key(is, "pathtube_zhist")) return is;
  size_t nzhist_in   = 0;
  size_t wall_hits_in = 0, total_hits_in = 0;
  if (!(is >> nzhist_in >> wall_hits_in >> total_hits_in)) return is;
  wall_hits_window  = wall_hits_in;
  total_hits_window = total_hits_in;
  if (nzhist_in == 0) {
    // State written in prescribed mode: only window moments follow.
    for (size_t j = 0; j < n_bins; j++) {
      if (!(is >> dz_sq_window[j] >> dz_weight_window[j])) return is;
    }
  } else {
    if (nzhist_in != n_z_hist_bins) {
      cvmodule->error("Error: pathtube state nZHistBins=" +
                      cvm::to_str(nzhist_in) + " mismatches current=" +
                      cvm::to_str(n_z_hist_bins) + ".\n", COLVARS_INPUT_ERROR);
      return is;
    }
    if (mode == MODE_ADAPTIVE) {
      if (state_format_version >= 1) {
        for (size_t j = 0; j < n_bins; j++) {
          if (!(is >> z_hist_lo[j] >> z_hist_bin_width[j]) ||
              !(z_hist_bin_width[j] > 0.0) ||
              !std::isfinite(z_hist_lo[j]) ||
              !std::isfinite(z_hist_bin_width[j])) {
            cvmodule->error("Error: pathtube failed to read valid histogram "
                            "geometry for bin " + cvm::to_str(j) + ".\n",
                            COLVARS_INPUT_ERROR);
            return is;
          }
        }
      }
      for (size_t j = 0; j < n_bins; j++) {
        for (size_t k = 0; k < n_z_hist_bins; k++) {
          if (!(is >> z_hist[j][k])) {
            cvmodule->error("Error: pathtube failed to read histogram for "
                            "bin " + cvm::to_str(j) + ".\n",
                            COLVARS_INPUT_ERROR);
            return is;
          }
        }
      }
      for (size_t j = 0; j < n_bins; j++) {
        if (!(is >> dz_sum_long[j] >> dz_sq_long[j] >> dz_weight_long[j]
                 >> dz_sq_window[j] >> dz_weight_window[j])) {
          cvmodule->error("Error: pathtube failed to read running moments "
                          "for bin " + cvm::to_str(j) + ".\n",
                          COLVARS_INPUT_ERROR);
          return is;
        }
      }
      if (state_format_version == 0 && z_hist_auto_range) {
        cvmodule->log("Warning: pathtube bias \"" + name +
                      "\" loaded a legacy state without auto-range histogram "
                      "geometry; rebuilding each histogram window from its "
                      "running moments and discarding incompatible binned "
                      "counts.\n");
        for (size_t j = 0; j < n_bins; j++) {
          if (dz_weight_long[j] > 0.0) {
            z_hist_bin_width[j] = 0.0;
            update_z_hist_range(j);
          } else {
            std::fill(z_hist[j].begin(), z_hist[j].end(), 0.0);
          }
        }
      }
    } else {
      // State was adaptive but current is prescribed: skip histogram &
      // long moments harmlessly.
      cvm::real tmp;
      for (size_t j = 0; j < n_bins; j++)
        for (size_t k = 0; k < n_z_hist_bins; k++) is >> tmp;
      cvm::real a, b, c, d, e;
      for (size_t j = 0; j < n_bins; j++) is >> a >> b >> c >> d >> e;
    }
  }

  // ---- Block 3 (NEW): widen counters + avgs ----
  if (!read_state_data_key(is, "pathtube_avg")) return is;
  for (size_t j = 0; j < n_bins; j++) {
    long streak_in = 0, widen_in = 0;
    if (!(is >> streak_in >> widen_in
             >> z_max_plus_avg[j] >> z_max_minus_avg[j]
             >> z_max_avg_weight[j])) {
      cvmodule->error("Error: pathtube failed to read avg-block state for "
                      "bin " + cvm::to_str(j) + ".\n", COLVARS_INPUT_ERROR);
      return is;
    }
    contour_fail_streak[j]    = static_cast<int32_t>(streak_in);
    flat_pmf_widen_counter[j] = static_cast<int32_t>(widen_in);
  }
  if (state_format_version >= 2) {
    size_t n_snapshots = 0;
    if (!(is >> n_snapshots) || n_snapshots > 1000000) {
      cvmodule->error("Error: pathtube invalid evaluation snapshot count.\n",
                      COLVARS_INPUT_ERROR);
      return is;
    }
    z_max_snapshots.assign(n_snapshots, std::vector<cvm::real>(n_bins, 0.0));
    for (size_t k = 0; k < n_snapshots; k++) {
      for (size_t j = 0; j < n_bins; j++) {
        if (!(is >> z_max_snapshots[k][j])) {
          cvmodule->error("Error: pathtube failed to read evaluation snapshot.\n",
                          COLVARS_INPUT_ERROR);
          return is;
        }
      }
    }
  }
  return is;
}


template <>
cvm::memory_stream &
colvarbias_pathtube::read_state_data_template_<cvm::memory_stream>(
  cvm::memory_stream &is)
{
  if (!read_state_data_key(is, "pathtube_envelope")) return is;
  is >> z_max_plus >> z_max_minus
     >> z_max_plus_ref >> z_max_minus_ref
     >> z_floor_bin >> z_floor_ref_bin
     >> n_samp;
  if (z_max_plus.size() != n_bins) {
    cvmodule->error("Error: pathtube envelope size mismatch.\n",
                    COLVARS_INPUT_ERROR);
    return is;
  }

  if (!read_state_data_key(is, "pathtube_zhist")) return is;
  size_t nzhist_in = 0;
  is >> nzhist_in >> wall_hits_window >> total_hits_window;
  if (nzhist_in == 0) {
    is >> dz_sq_window >> dz_weight_window;
  } else {
    if (nzhist_in != n_z_hist_bins) {
      cvmodule->error("Error: pathtube state nZHistBins mismatch.\n",
                      COLVARS_INPUT_ERROR);
      return is;
    }
    if (mode == MODE_ADAPTIVE) {
      if (state_format_version >= 1) {
        is >> z_hist_lo >> z_hist_bin_width;
        if (z_hist_lo.size() != n_bins || z_hist_bin_width.size() != n_bins) {
          cvmodule->error("Error: pathtube histogram geometry size mismatch.\n",
                          COLVARS_INPUT_ERROR);
          return is;
        }
      }
      for (size_t j = 0; j < n_bins; j++) is >> z_hist[j];
      is >> dz_sum_long >> dz_sq_long >> dz_weight_long
         >> dz_sq_window >> dz_weight_window;
      if (state_format_version == 0 && z_hist_auto_range) {
        for (size_t j = 0; j < n_bins; j++) {
          if (dz_weight_long[j] > 0.0) {
            z_hist_bin_width[j] = 0.0;
            update_z_hist_range(j);
          } else {
            std::fill(z_hist[j].begin(), z_hist[j].end(), 0.0);
          }
        }
      }
    } else {
      std::vector<cvm::real> tmp;
      for (size_t j = 0; j < n_bins; j++) is >> tmp;
      is >> tmp >> tmp >> tmp >> tmp >> tmp;
    }
  }

  if (!read_state_data_key(is, "pathtube_avg")) return is;
  is >> contour_fail_streak >> flat_pmf_widen_counter
     >> z_max_plus_avg >> z_max_minus_avg >> z_max_avg_weight;
  if (state_format_version >= 2) {
    size_t n_snapshots = 0;
    is >> n_snapshots;
    if (n_snapshots > 1000000) {
      cvmodule->error("Error: pathtube invalid evaluation snapshot count.\n",
                      COLVARS_INPUT_ERROR);
      return is;
    }
    z_max_snapshots.assign(n_snapshots, std::vector<cvm::real>());
    for (size_t k = 0; k < n_snapshots; k++) {
      is >> z_max_snapshots[k];
      if (z_max_snapshots[k].size() != n_bins) {
        cvmodule->error("Error: pathtube evaluation snapshot size mismatch.\n",
                        COLVARS_INPUT_ERROR);
        return is;
      }
    }
  }
  return is;
}


std::ostream &colvarbias_pathtube::write_state_data(std::ostream &os)
{
  os.setf(std::ios::scientific, std::ios::floatfield);
  os.precision(17);
  return write_state_data_template_<std::ostream>(os);
}


cvm::memory_stream &colvarbias_pathtube::write_state_data(cvm::memory_stream &os)
{
  return write_state_data_template_<cvm::memory_stream>(os);
}


std::istream &colvarbias_pathtube::read_state_data(std::istream &is)
{
  return read_state_data_template_<std::istream>(is);
}


cvm::memory_stream &colvarbias_pathtube::read_state_data(cvm::memory_stream &is)
{
  return read_state_data_template_<cvm::memory_stream>(is);
}


// ---------------- algorithm helpers (stubs) ----------------

cvm::real colvarbias_pathtube::ramp(cvm::real Nj) const
{
  if (Nj < n_min)  return 0.0;
  if (Nj < n_full) return (Nj - n_min) / (n_full - n_min);
  return 1.0;
}


cvm::real colvarbias_pathtube::jacobian_shift(size_t j, cvm::real dz_val) const
{
  if (jacobian_dim <= 0 || jacobian_factor == 0.0) return 0.0;
  if (j >= z_hist.size())                          return 0.0;

  std::vector<cvm::real> const &H = z_hist[j];
  if (H.empty()) return 0.0;
  size_t k_peak = 0;
  cvm::real H_peak = H[0];
  for (size_t k = 1; k < H.size(); k++) {
    if (H[k] > H_peak) { H_peak = H[k]; k_peak = k; }
  }
  cvm::real const peak_center = z_bin_center(k_peak, j);
  cvm::real const bin_w       = z_hist_bin_width[j];
  cvm::real const half_w      = 0.5 * bin_w;
  cvm::real const jac_dz_ref  = 0.25 * bin_w;
  cvm::real dz_ref;
  if (anchored || std::fabs(peak_center) < half_w) {
    // Anchored: F_hat is referenced to the dz=0 bin (the path point), so
    // the Jacobian term must be referenced there too. Referencing it to a
    // far-off histogram peak makes -factor*kT*ln(dz/dz_ref) O(1 kcal/mol)
    // positive at small dz and the walk from the anchor hits dF_target one
    // bin out (observed: 24% of NANMA columns collapsed to ~20 deg^2).
    dz_ref = jac_dz_ref;
  } else {
    dz_ref = std::max(std::fabs(peak_center), jac_dz_ref);
  }
  cvm::real const dz_abs = std::max(std::fabs(dz_val), jac_dz_ref);
  return jacobian_factor * kT_phys * std::log(dz_abs / dz_ref);
}


bool colvarbias_pathtube::find_contour_side(std::vector<cvm::real> const &H,
                                            cvm::real beta,
                                            int side,
                                            size_t j,
                                            cvm::real &z_contour) const
{
  z_contour = 0.0;
  if (H.empty()) return false;
  cvm::real H_max = H[0];
  size_t    k_argmax = 0;
  for (size_t k = 1; k < H.size(); k++) {
    if (H[k] > H_max) { H_max = H[k]; k_argmax = k; }
  }
  if (!(H_max > 0.0)) return false;
  cvm::real const H_floor = 1.0e-6 * H_max;
  cvm::real const kT      = (beta > 0.0) ? (1.0 / beta) : kT_phys;

  // Anchor bin = the bin holding dz = 0 (the path point). The auto-range
  // window is symmetric about 0, so dz = 0 sits EXACTLY on a bin edge and
  // floor((0 - lo)/w) is a floating-point tie that can land in the [-w, 0]
  // bin. For a radial dz (>= 0, d_perp >= 2) that bin is never populated:
  // the reference then falls to H_floor, the band's lower threshold fires
  // on the first step and the wall collapses to zMaxMin (26 Aug 2026:
  // ~10% of 3-D/4-D toy columns). Break the tie toward the bin whose
  // lower edge is >= 0; for a dz strictly inside a bin the epsilon is
  // irrelevant.
  long k_anchor = -1;
  if (anchored && j < z_hist_bin_width.size() && z_hist_bin_width[j] > 0.0) {
    cvm::real const x = (0.0 - z_hist_lo[j]) / z_hist_bin_width[j];
    long const k = static_cast<long>(std::floor(x + 1.0e-6));
    if (k >= 0 && k < static_cast<long>(H.size())) k_anchor = k;
  }
  bool have_anchor = (anchored && k_anchor >= 0);
  // Sparse-anchor guard: an anchor bin far below the peak (empty bin, or a
  // Jacobian-suppressed on-path bin early in the run) cannot serve as the
  // reference level; use the legacy peak reference for this update.
  if (have_anchor &&
      H[static_cast<size_t>(k_anchor)] < anchor_min_fraction * H_max) {
    have_anchor = false;
  }

  // Reference height for F_hat.
  cvm::real H_ref;
  if (have_anchor) {
    // Reference = the anchor bin itself (the path point). Do NOT average
    // with neighbours: the inward neighbour is often nearly empty (dz < 0
    // is rarely visited in some columns) and pulls the reference down,
    // which lowers F_hat everywhere and makes the band's lower threshold
    // fire spuriously (25 Aug 2026: 57 collapsed bins from that).
    H_ref = std::max(H[static_cast<size_t>(k_anchor)], H_floor);
  } else {
    H_ref = H_max;
  }
  // Jacobian term referenced at the anchor centre so that F_hat(anchor) = 0
  // exactly: with dz_ref = bin/4 the shift at the anchor centre (dz = bin/2)
  // is factor*kT*ln 2, which for d_perp = 3 lowered the reference level and
  // made the walls 12-40% too tight (26 Aug 2026, 4-D toy). Unanchored:
  // jacobian_shift is already zero at the peak.
  // The anchor bin's COUNT is a bin integral, not a point value. For a
  // density ~ dz^{-f} (f = jacobian_factor; f = +1/2 for d_perp = 1 in the
  // squared metric, where the density diverges at the path) the integral
  // over the populated part [0, a] of the anchor bin equals the point value
  // at dz_eff = [w (1-f) a^{f-1}]^{1/f} (a = upper edge of the anchor bin),
  // NOT at the bin centre: for f = 1/2, a = w this is w/4 (the centre would
  // make F_hat(anchor) too low by kT/2 ln 2 and every d_perp = 1 wall hit
  // dF* about 0.35 kT too early -- 27 Aug 2026: 2-D toys captured 0.76
  // instead of erf(1) = 0.84 at dF* = 1 kT, independent of bin width); for
  // f = -1/2 (d_perp = 3) it is 0.444 w, close to the centre. Reference
  // the Jacobian term there so that F_hat(anchor) is the true path level.
  cvm::real jac_anchor = 0.0;
  if (have_anchor && jacobian_dim > 0 && jacobian_factor != 0.0 &&
      j < z_hist_bin_width.size()) {
    cvm::real const w = z_hist_bin_width[j];
    cvm::real const f = jacobian_factor;
    cvm::real const a = z_hist_lo[j] +
      (static_cast<cvm::real>(k_anchor) + 1.0) * w;
    cvm::real dz_eff = z_bin_center(static_cast<size_t>(k_anchor), j);
    if (f < 1.0 && a > 0.0 && w > 0.0) {
      dz_eff = std::pow(w * (1.0 - f) * std::pow(a, f - 1.0), 1.0 / f);
    }
    jac_anchor = jacobian_shift(j, dz_eff);
  }

  long const k_start = have_anchor ? k_anchor : static_cast<long>(k_argmax);
  int const  step    = (side > 0) ? +1 : -1;
  long const N       = static_cast<long>(H.size());

  // Inline F_hat(k) per Python: kT * ln(H_ref / H[k]) - jacobian_shift(j, dz(k)).
  auto F_hat_at = [&](long k) -> cvm::real {
    cvm::real const Hk = std::max(H[static_cast<size_t>(k)], H_floor);
    cvm::real const F_raw = -kT * std::log(Hk / H_ref);
    if (j == static_cast<size_t>(-1) || jacobian_dim <= 0) return F_raw;
    return F_raw - (jacobian_shift(j, z_bin_center(static_cast<size_t>(k), j))
                    - jac_anchor);
  };

  cvm::real F_prev = 0.0;
  long k_prev = k_start;
  long k      = k_start + step;
  while (k >= 0 && k < N) {
    cvm::real const Fk = F_hat_at(k);
    // Contour = where F has RISEN dF above the reference. When anchored the
    // reference is the tube center (dz=0), so this is "Fz above the center,"
    // and walking outward we take the OUTER rise past any off-center valley
    // (F dipping below the center is inside the tube, not a wall). When not
    // anchored the reference is the histogram peak. Same condition either way.
    // Anchored band: leave the tube when F_hat departs from the path level
    // by dF_target in EITHER direction (paper: contour |F_hat(dz)-F_hat(0)| =
    // dF*). Legacy / unanchored: outer rise only.
    bool const hit = (have_anchor && anchored_band)
                       ? (std::fabs(Fk) >= z_max_dF_target)
                       : (Fk >= z_max_dF_target);
    if (hit) {
      cvm::real const target = (have_anchor && anchored_band && Fk < 0.0)
                                 ? -z_max_dF_target : z_max_dF_target;
      cvm::real const denom = Fk - F_prev;
      cvm::real t = (std::fabs(denom) > 0.0)
                     ? (target - F_prev) / denom
                     : 0.5;
      if (t < 0.0) t = 0.0;
      if (t > 1.0) t = 1.0;
      cvm::real const k_cross = static_cast<cvm::real>(k_prev)
                              + t * static_cast<cvm::real>(step);
      z_contour = z_hist_lo[j] + (k_cross + 0.5) * z_hist_bin_width[j];
      return true;
    }
    F_prev = Fk;
    k_prev = k;
    k += step;
  }
  return false;
}


void colvarbias_pathtube::update_z_hist_range(size_t j)
{
  // Re-size s-bin j's dz-histogram window to follow its own dz data:
  // [mean_dz - K*sigma, mean_dz + K*sigma]. The exact running moments are
  // kept (they survive a re-range and feed the Gaussian fallback); only the
  // binned histogram is reset, since old counts live in the old bins and a
  // counts histogram cannot be re-binned losslessly. Hysteresis keeps this
  // from thrashing: it re-ranges only on a significant width drift, so in
  // steady state the bins hold still. zMaxMax plays no part here.
  cvm::real const W = dz_weight_long[j];
  if (W <= 0.0) return;
  cvm::real const mean = dz_sum_long[j] / W;
  cvm::real const var  = std::max(cvm::real(0.0),
                                  dz_sq_long[j] / W - mean * mean);
  cvm::real const sd   = std::sqrt(var);

  // Half-width of the window in units of the sampled sd. Wide enough to
  // contain the expected contour of a locally harmonic well: for a
  // squared-distance z with d_perp = 1 the contour lies at
  // sqrt(2)*beta*dF*sigma from the floor, so raise K accordingly at large
  // dF targets (K = 6 covers beta*dF <~ 3).
  cvm::real K = 6.0;
  if (kT_phys > 0.0 && jacobian_dim >= 2 && jacobian_squared_metric) {
    K = std::max(K, std::sqrt(2.0) * (z_max_dF_target / kT_phys) + 2.0);
  }
  cvm::real lo, hi;
  if (anchored) {
    // Contour is referenced to the tube center (dz=0): center the window on 0
    // and make it wide enough to span the data on whichever side it sits, so
    // both the center and the outer Fz rise are well resolved.
    cvm::real const H = std::max(std::fabs(mean), cvm::real(0.0)) + K * sd;
    lo = -H;
    hi = +H;
  } else {
    // Not anchored: follow the data (the system's mode), wherever it sits.
    lo = mean - K * sd;
    hi = mean + K * sd;
  }

  // Floor on the window width so it is never degenerate (e.g. before sigma
  // has any spread). Tie it to the wall's smallest meaningful scale.
  cvm::real const min_half = std::max(z_max_min, cvm::real(1.0e-6));
  if (hi - lo < 2.0 * min_half) {
    cvm::real const c = 0.5 * (lo + hi);
    lo = c - min_half;
    hi = c + min_half;
  }

  cvm::real const new_width = (hi - lo) / static_cast<cvm::real>(n_z_hist_bins);
  cvm::real const cur_width = z_hist_bin_width[j];
  if (cur_width > 0.0) {
    cvm::real const ratio = new_width / cur_width;
    if (ratio > 0.67 && ratio < 1.5) return;   // close enough: keep current bins
  }

  // Re-bin by overlap instead of discarding the counts: each old bin's
  // weight is spread over the new bins in proportion to the interval
  // overlap. Weight is conserved (except for any part of the old window
  // that falls outside the new one, which z_bin_of would drop anyway);
  // the blur is at most half an old bin, below the contour's own noise,
  // and the histogram stays continuous in time. Previously the histogram
  // was zeroed here, which left the contour estimator running on a
  // near-empty column (single-bin wall collapse, 25 Aug 2026 diagnosis).
  std::vector<cvm::real> rebinned(z_hist[j].size(), 0.0);
  if (cur_width > 0.0) {
    cvm::real const lo_old = z_hist_lo[j];
    for (size_t k = 0; k < z_hist[j].size(); k++) {
      cvm::real const hk = z_hist[j][k];
      if (!(hk > 0.0)) continue;
      cvm::real const a = lo_old + static_cast<cvm::real>(k) * cur_width;
      cvm::real const b = a + cur_width;
      long const k0 = std::max(0L, static_cast<long>(std::floor((a - lo) / new_width)));
      long const k1 = std::min(static_cast<long>(rebinned.size()) - 1,
                               static_cast<long>(std::floor((b - lo) / new_width)));
      for (long m = k0; m <= k1; m++) {
        cvm::real const na = lo + static_cast<cvm::real>(m) * new_width;
        cvm::real const ov = std::min(b, na + new_width) - std::max(a, na);
        if (ov > 0.0) rebinned[static_cast<size_t>(m)] += hk * ov / cur_width;
      }
    }
  }
  z_hist_lo[j]           = lo;
  z_hist_bin_width[j]    = new_width;
  z_hist[j].swap(rebinned);
  contour_fail_streak[j] = 0;
}


void colvarbias_pathtube::adapt_contour_bin(size_t j)
{
  // Refill gate. zHistAutoRange zeroes the binned histogram when it
  // re-ranges a column (the running moments survive, so dz_weight_long
  // still passes minSamples). A contour read from a near-empty histogram
  // stops at the first empty bin beyond the peak (H_floor ~ 8 kcal/mol)
  // and collapses the target to ~one bin; the wall then relaxes to it.
  // Hold the wall of a column that was zeroed by a re-range until its
  // histogram has refilled to minSamples; columns that are empty for any
  // other reason keep the designed fallback/widen behaviour.
  if (j < hist_refilling.size() && hist_refilling[j]) {
    cvm::real h_sum = 0.0;
    for (size_t k = 0; k < z_hist[j].size(); k++) h_sum += z_hist[j][k];
    if (h_sum < n_min) return;
    hist_refilling[j] = 0;
  }

  cvm::real const lam     = std::min(cvm::real(1.0),
                                     static_cast<cvm::real>(adapt_stride)
                                      / adapt_relax_time);
  cvm::real const W_long  = dz_weight_long[j];
  cvm::real mean_dz = 0.0;
  cvm::real var_dz  = 0.0;
  if (W_long > 0.0) {
    mean_dz = dz_sum_long[j] / W_long;
    var_dz  = std::max(cvm::real(0.0),
                       dz_sq_long[j] / W_long - mean_dz * mean_dz);
  }
  cvm::real const sigma_dz  = std::sqrt(var_dz);
  cvm::real const msq_dz    = (W_long > 0.0) ? (dz_sq_long[j] / W_long) : 0.0;
  cvm::real const beta_dF   = (kT_phys > 0.0) ? (z_max_dF_target / kT_phys) : 0.0;

  // Harmonic fallback for the upper wall, used only while the histogram does
  // not resolve the contour. For a locally harmonic well of perpendicular
  // dimensionality d_perp = D_eff - 1 with dz measured from the on-path floor:
  //  * squared-distance z (a*pathCV, z ~ eps^2): beta*kappa*eps^2 is chi^2 with
  //    d_perp d.o.f., so <dz> = c d_perp/(beta kappa) while the contour sits at
  //    dz = 2 c dF/kappa  =>  z_max = (2 beta dF / d_perp) <dz>
  //                                = sigma_dz * beta dF * sqrt(2/d_perp);
  //  * distance-like z (g*pathCV, z ~ eps): <dz^2> = d_perp/(beta kappa) and
  //    the contour sits at eps_max = sqrt(2 dF/kappa)
  //                                => z_max = sqrt(2 beta dF <dz^2> / d_perp).
  // Both are linear/sqrt in beta*dF, unlike the Gaussian expression
  // sigma*sqrt(2 beta dF), which is only appropriate for a coordinate that is
  // itself Gaussian; that legacy form is kept when the dimensionality is
  // unknown (jacobianDim = 0) and for the (rarely used) lower wall.
  cvm::real const gauss_half = (kT_phys > 0.0)
    ? sigma_dz * std::sqrt(2.0 * beta_dF)
    : sigma_dz;
  cvm::real fallback_plus = mean_dz + gauss_half;
  if (jacobian_dim >= 2 && kT_phys > 0.0) {
    cvm::real const d_perp = static_cast<cvm::real>(jacobian_dim - 1);
    if (jacobian_squared_metric) {
      fallback_plus = (mean_dz > 0.0)
        ? (2.0 * beta_dF / d_perp) * mean_dz
        : sigma_dz * beta_dF * std::sqrt(2.0 / d_perp);
    } else {
      fallback_plus = std::sqrt(2.0 * beta_dF * msq_dz / d_perp);
    }
  }

  cvm::real const beta = (kT_phys > 0.0) ? (1.0 / kT_phys) : 0.0;
  cvm::real z_plus_raw  = 0.0;
  cvm::real z_minus_raw = 0.0;
  bool const have_plus  = find_contour_side(z_hist[j], beta, +1, j, z_plus_raw);
  bool const have_minus = find_contour_side(z_hist[j], beta, -1, j, z_minus_raw);

  bool const flat_side = (!have_plus) && (!have_minus);
  cvm::real const z_plus  = have_plus  ? z_plus_raw  : fallback_plus;
  cvm::real const z_minus = have_minus ? z_minus_raw : (mean_dz - gauss_half);
  // Bookkeeping for the profile output: was the upper wall of this bin set
  // from the resolved histogram contour (1) or from the fallback (0)?
  if (j < contour_resolved.size()) contour_resolved[j] = have_plus ? 1 : 0;

  cvm::real tgt_plus  = std::max(z_max_min, std::min(z_max_max,  z_plus));
  cvm::real tgt_minus = std::max(z_max_min, std::min(z_max_max, -z_minus));
  if (!z_max_asymmetric) {
    cvm::real const tgt = 0.5 * (tgt_plus + tgt_minus);
    tgt_plus  = tgt;
    tgt_minus = tgt;
  }
  z_max_plus[j]  += lam * (tgt_plus  - z_max_plus[j]);
  if (lower_wall) z_max_minus[j] += lam * (tgt_minus - z_max_minus[j]);

  // NEW (spec §6.4): flat-PMF widen detector.
  if (flat_side) {
    contour_fail_streak[j] += 1;
    if (contour_fail_streak[j] >= flat_pmf_widen_after &&
        flat_pmf_widen_counter[j] < flat_pmf_max_widens) {
      z_max_plus[j]  = std::min(z_max_max, z_max_plus[j]  * flat_pmf_widen_factor);
      if (lower_wall)
        z_max_minus[j] = std::min(z_max_max, z_max_minus[j] * flat_pmf_widen_factor);
      flat_pmf_widen_counter[j] += 1;
      contour_fail_streak[j] = 0;
    }
  } else {
    contour_fail_streak[j] = 0;
  }
}


void colvarbias_pathtube::update_z_floor_bin(size_t j)
{
  cvm::real const W = dz_weight_long[j];
  if (!(W > 0.0)) return;
  cvm::real const lam = std::min(cvm::real(1.0),
                                 static_cast<cvm::real>(adapt_stride)
                                  / z_floor_relax_time);
  cvm::real const mean_dz = dz_sum_long[j] / W;
  z_floor_bin[j] += lam * mean_dz;

  // Past samples were measured against the *old* floor; clear them so
  // the next contour adaptation and the next z_floor step both see
  // only post-floor-change data.
  dz_sum_long[j]    = 0.0;
  dz_sq_long[j]     = 0.0;
  dz_weight_long[j] = 0.0;
  std::fill(z_hist[j].begin(), z_hist[j].end(), 0.0);
  // n_samp[j] is NOT reset — it tracks bin occupancy, not histogram fill.
}


int colvarbias_pathtube::write_profile_file()
{
  if (output_profile_file.empty()) return COLVARS_OK;

  std::ostream &os = cvmodule->proxy->output_stream(output_profile_file,
                                                    "pathtube profile file");
  if (!os) {
    return cvmodule->error("Error: pathtube cannot open outputProfileFile \"" +
                           output_profile_file + "\".\n", COLVARS_FILE_ERROR);
  }
  os.setf(std::ios::scientific, std::ios::floatfield);
  os << "# step "    << cvmodule->step_absolute() << "\n";
  os << "# columns:  i  s_center  Nsamp  z_max_plus  z_max_minus  z_floor"
        "  z_max_plus_avg  z_max_minus_avg  contour_resolved\n";
  for (size_t j = 0; j < n_bins; j++) {
    os << j << " "
       << std::setprecision(8)  << bin_center(j)        << " "
       << std::setprecision(8)  << n_samp[j]            << " "
       << std::setprecision(17) << z_max_plus[j]        << " "
       << std::setprecision(17) << z_max_minus[j]       << " "
       << std::setprecision(17) << z_floor_bin[j]       << " "
       << std::setprecision(17) << z_max_plus_avg[j]    << " "
       << std::setprecision(17) << z_max_minus_avg[j]   << " "
       << (contour_resolved.size() > j ? contour_resolved[j] : 0) << "\n";
  }
  cvmodule->proxy->flush_output_stream(output_profile_file);
  cvmodule->proxy->close_output_stream(output_profile_file);

  // Reusable z_max profile (loadable later via zMaxProfileFile in
  // mode=prescribed). Format matches load_three_col_profile when
  // asymmetric, load_two_col_profile when symmetric.
  if (!output_z_max_profile_file.empty()) {
    std::ostream &os2 = cvmodule->proxy->output_stream(
      output_z_max_profile_file, "pathtube zMax dump");
    if (!os2)
      return cvmodule->error("Error: pathtube cannot open "
                             "outputZMaxProfileFile \"" +
                             output_z_max_profile_file + "\".\n",
                             COLVARS_FILE_ERROR);
    os2.setf(std::ios::scientific, std::ios::floatfield);
    os2 << "# Reusable z_max profile written by pathtube bias \""
        << name << "\" at step " << cvmodule->step_absolute() << "\n";
    if (z_max_asymmetric) {
      os2 << "# s  z_max_plus(s)  z_max_minus(s)\n";
      for (size_t j = 0; j < n_bins; j++) {
        os2 << std::setprecision(8)  << bin_center(j)  << " "
            << std::setprecision(17) << z_max_plus[j]  << " "
            << std::setprecision(17) << z_max_minus[j] << "\n";
      }
    } else {
      os2 << "# s  z_max(s)\n";
      for (size_t j = 0; j < n_bins; j++) {
        os2 << std::setprecision(8)  << bin_center(j) << " "
            << std::setprecision(17) << z_max_plus[j] << "\n";
      }
    }
    cvmodule->proxy->flush_output_stream(output_z_max_profile_file);
    cvmodule->proxy->close_output_stream(output_z_max_profile_file);
  }

  // Reusable z_floor profile (loadable via zFloorProfileFile).
  if (z_floor_active && !output_z_floor_profile_file.empty()) {
    std::ostream &os3 = cvmodule->proxy->output_stream(
      output_z_floor_profile_file, "pathtube zFloor dump");
    if (!os3)
      return cvmodule->error("Error: pathtube cannot open "
                             "outputZFloorProfileFile \"" +
                             output_z_floor_profile_file + "\".\n",
                             COLVARS_FILE_ERROR);
    os3.setf(std::ios::scientific, std::ios::floatfield);
    os3 << "# Reusable z_floor profile written by pathtube bias \""
        << name << "\" at step " << cvmodule->step_absolute() << "\n";
    os3 << "# s  z_floor(s)\n";
    for (size_t j = 0; j < n_bins; j++) {
      os3 << std::setprecision(8)  << bin_center(j) << " "
          << std::setprecision(17) << z_floor_bin[j] << "\n";
    }
    cvmodule->proxy->flush_output_stream(output_z_floor_profile_file);
    cvmodule->proxy->close_output_stream(output_z_floor_profile_file);
  }
  return COLVARS_OK;
}


int colvarbias_pathtube::write_2d_pmf_file()
{
  if (output_2d_pmf_file.empty()) return COLVARS_OK;
  // Only meaningful in adaptive mode, where the per-bin dz-histogram exists.
  if (mode != MODE_ADAPTIVE || z_hist.empty()) return COLVARS_OK;

  std::ostream &os = cvmodule->proxy->output_stream(output_2d_pmf_file,
                                                    "pathtube 2D PMF file");
  if (!os) {
    return cvmodule->error("Error: pathtube cannot open output2DPmfFile \"" +
                           output_2d_pmf_file + "\".\n", COLVARS_FILE_ERROR);
  }
  os.setf(std::ios::scientific, std::ios::floatfield);
  os << "# pathtube 2D map written by bias \"" << name << "\" at step "
     << cvmodule->step_absolute() << "\n";
  os << "# This is the CONDITIONAL free energy F(z|s) (each s-column referenced\n"
        "# to its own most-probable z). The JOINT surface is\n"
        "#     F(s,z) = F(z|s) + CZAR F(s)\n"
        "# add the WTM-eABF CZAR F(s) downstream. F_cond is blank where a bin\n"
        "# was never sampled. Blank line separates s-columns (gnuplot pm3d).\n";
  os << "# s  z  dz  weight  F_cond[kcal/mol]\n";

  for (size_t j = 0; j < n_bins; j++) {
    cvm::real const s_c = bin_center(j);
    std::vector<cvm::real> const &H = z_hist[j];
    cvm::real H_peak = 0.0;
    for (size_t k = 0; k < H.size(); k++) if (H[k] > H_peak) H_peak = H[k];

    for (size_t k = 0; k < n_z_hist_bins; k++) {
      cvm::real const dz = z_bin_center(k, j);
      cvm::real const z  = z_floor_bin[j] + dz;
      cvm::real const w  = H[k];
      os << std::setprecision(8)  << s_c << " "
         << std::setprecision(8)  << z   << " "
         << std::setprecision(8)  << dz  << " "
         << std::setprecision(10) << w   << " ";
      if (H_peak > 0.0 && w > 0.0) {
        cvm::real const f = -kT_phys * std::log(w / H_peak) - jacobian_shift(j, dz);
        os << std::setprecision(10) << f << "\n";
      } else {
        os << "nan\n";   // unsampled bin
      }
    }
    os << "\n";   // blank line between s-columns
  }
  cvmodule->proxy->flush_output_stream(output_2d_pmf_file);
  cvmodule->proxy->close_output_stream(output_2d_pmf_file);
  return COLVARS_OK;
}


int colvarbias_pathtube::load_two_col_profile(std::string const &fname,
                                              std::string const &label,
                                              std::vector<cvm::real> &per_bin,
                                              bool require_positive)
{
  std::istream &is = cvmodule->proxy->input_stream(fname, "pathtube " + label);
  if (!is) {
    return cvmodule->error("Error: pathtube cannot open " + label + " \"" +
                           fname + "\".\n", COLVARS_FILE_ERROR);
  }

  std::vector<cvm::real> ks, vs;
  std::string line;
  while (std::getline(is, line)) {
    auto const hash = line.find('#');
    if (hash != std::string::npos) line.erase(hash);
    std::istringstream ls(line);
    cvm::real sv = 0.0, vv = 0.0;
    if (!(ls >> sv >> vv)) continue;
    ks.push_back(sv);
    vs.push_back(vv);
  }
  cvmodule->proxy->close_input_stream(fname);

  if (ks.size() < 2) {
    return cvmodule->error("Error: pathtube " + label + " \"" + fname +
                           "\" must contain at least 2 rows.\n",
                           COLVARS_INPUT_ERROR);
  }
  for (size_t i = 1; i < ks.size(); i++) {
    if (!(ks[i] > ks[i-1])) {
      return cvmodule->error("Error: pathtube " + label + " \"" + fname +
                             "\" must have strictly increasing s values.\n",
                             COLVARS_INPUT_ERROR);
    }
    if (require_positive && (!(vs[i] > 0.0) || !(vs[i-1] > 0.0))) {
      return cvmodule->error("Error: pathtube " + label + " \"" + fname +
                             "\" must have positive values.\n",
                             COLVARS_INPUT_ERROR);
    }
  }

  for (size_t j = 0; j < n_bins; j++) {
    cvm::real const sc = bin_center(j);
    if (sc <= ks.front())      per_bin[j] = vs.front();
    else if (sc >= ks.back())  per_bin[j] = vs.back();
    else {
      auto it = std::upper_bound(ks.begin(), ks.end(), sc);
      size_t hi = static_cast<size_t>(it - ks.begin());
      size_t lo = hi - 1;
      cvm::real const t = (sc - ks[lo]) / (ks[hi] - ks[lo]);
      per_bin[j] = (1.0 - t) * vs[lo] + t * vs[hi];
    }
  }

  cvmodule->log("Pathtube bias \"" + name + "\" loaded " + label + " from \"" +
                fname + "\" (" + cvm::to_str(ks.size()) + " rows).\n");
  return COLVARS_OK;
}


int colvarbias_pathtube::load_three_col_profile(std::string const &fname,
                                                std::string const &label,
                                                std::vector<cvm::real> &per_bin_plus,
                                                std::vector<cvm::real> &per_bin_minus)
{
  std::istream &is = cvmodule->proxy->input_stream(fname, "pathtube " + label);
  if (!is) {
    return cvmodule->error("Error: pathtube cannot open " + label + " \"" +
                           fname + "\".\n", COLVARS_FILE_ERROR);
  }

  std::vector<cvm::real> ks, vp, vm;
  std::string line;
  while (std::getline(is, line)) {
    auto const hash = line.find('#');
    if (hash != std::string::npos) line.erase(hash);
    std::istringstream ls(line);
    cvm::real sv = 0.0, vpv = 0.0, vmv = 0.0;
    if (!(ls >> sv >> vpv >> vmv)) continue;
    ks.push_back(sv);
    vp.push_back(vpv);
    vm.push_back(vmv);
  }
  cvmodule->proxy->close_input_stream(fname);

  if (ks.size() < 2) {
    return cvmodule->error("Error: pathtube " + label + " \"" + fname +
                           "\" (asymmetric, 3 cols) must contain at least 2 "
                           "rows.\n", COLVARS_INPUT_ERROR);
  }
  if (!(vp[0] > 0.0) || !(vm[0] > 0.0)) {
    return cvmodule->error("Error: pathtube " + label + " \"" + fname +
                           "\" must have positive z_max values on both sides.\n",
                           COLVARS_INPUT_ERROR);
  }
  for (size_t i = 1; i < ks.size(); i++) {
    if (!(ks[i] > ks[i-1]))
      return cvmodule->error("Error: pathtube " + label + " \"" + fname +
                             "\" must have strictly increasing s values.\n",
                             COLVARS_INPUT_ERROR);
    if (!(vp[i] > 0.0) || !(vm[i] > 0.0))
      return cvmodule->error("Error: pathtube " + label + " \"" + fname +
                             "\" must have positive z_max values on both "
                             "sides.\n", COLVARS_INPUT_ERROR);
  }

  for (size_t j = 0; j < n_bins; j++) {
    cvm::real const sc = bin_center(j);
    if (sc <= ks.front()) {
      per_bin_plus[j]  = vp.front();
      per_bin_minus[j] = vm.front();
    } else if (sc >= ks.back()) {
      per_bin_plus[j]  = vp.back();
      per_bin_minus[j] = vm.back();
    } else {
      auto it = std::upper_bound(ks.begin(), ks.end(), sc);
      size_t hi = static_cast<size_t>(it - ks.begin());
      size_t lo = hi - 1;
      cvm::real const t = (sc - ks[lo]) / (ks[hi] - ks[lo]);
      per_bin_plus[j]  = (1.0 - t) * vp[lo] + t * vp[hi];
      per_bin_minus[j] = (1.0 - t) * vm[lo] + t * vm[hi];
    }
  }

  cvmodule->log("Pathtube bias \"" + name + "\" loaded " + label +
                " (asymmetric) from \"" + fname + "\" (" +
                cvm::to_str(ks.size()) + " rows).\n");
  return COLVARS_OK;
}


int colvarbias_pathtube::init_z_floor_from_path_file(std::string const &fname)
{
  // Build a path evaluator for each of (z, s). Both colvars must use one
  // of aspathCV / azpathCV / gspathCV / gzpathCV so we can replay the
  // reference path frames through their own value-computation logic.
  // An empty fname means "the colvars' own reference path".
  std::string const path_label = fname.empty()
    ? std::string("(the path colvars' own reference path)")
    : ("\"" + fname + "\"");
  std::unique_ptr<pathtube_path_evaluator> z_eval =
    make_path_evaluator(colvars[0], fname, cvmodule);
  if (!z_eval) {
    return cvmodule->error("Error: pathtube zFloorPathFile requires the "
                           "first colvar (z) to be defined by aspathCV, "
                           "azpathCV, gspathCV, or gzpathCV.\n",
                           COLVARS_INPUT_ERROR);
  }
  std::unique_ptr<pathtube_path_evaluator> s_eval =
    make_path_evaluator(colvars[1], fname, cvmodule);
  if (!s_eval) {
    return cvmodule->error("Error: pathtube zFloorPathFile requires the "
                           "second colvar (s) to be defined by aspathCV, "
                           "azpathCV, gspathCV, or gzpathCV.\n",
                           COLVARS_INPUT_ERROR);
  }

  std::vector<cvm::real> z_values, s_values;
  int error_code = z_eval->evaluate_reference_frames(z_values, cvmodule);
  if (error_code != COLVARS_OK) return error_code;
  error_code = s_eval->evaluate_reference_frames(s_values, cvmodule);
  if (error_code != COLVARS_OK) return error_code;

  if (z_values.size() != s_values.size()) {
    return cvmodule->error("Error: pathtube z_floor path " + path_label +
                           " produced different numbers of z and s "
                           "samples.\n", COLVARS_INPUT_ERROR);
  }
  if (s_values.size() < 2) {
    return cvmodule->error("Error: pathtube z_floor path " + path_label +
                           " must yield at least 2 path samples.\n",
                           COLVARS_INPUT_ERROR);
  }

  std::vector<size_t> order(s_values.size(), 0);
  for (size_t i = 0; i < order.size(); ++i) order[i] = i;
  std::sort(order.begin(), order.end(),
            [&](size_t lhs, size_t rhs) { return s_values[lhs] < s_values[rhs]; });

  std::vector<cvm::real> s_sorted, z_sorted;
  s_sorted.reserve(order.size());
  z_sorted.reserve(order.size());
  for (size_t idx : order) {
    if (!s_sorted.empty() && !(s_values[idx] > s_sorted.back())) {
      return cvmodule->error("Error: pathtube z_floor path " + path_label +
                             " produced non-increasing s values.\n",
                             COLVARS_INPUT_ERROR);
    }
    s_sorted.push_back(s_values[idx]);
    z_sorted.push_back(z_values[idx]);
  }

  for (size_t j = 0; j < n_bins; ++j) {
    cvm::real const sc = bin_center(j);
    if (sc <= s_sorted.front()) {
      z_floor_ref_bin[j] = z_sorted.front();
    } else if (sc >= s_sorted.back()) {
      z_floor_ref_bin[j] = z_sorted.back();
    } else {
      auto it = std::upper_bound(s_sorted.begin(), s_sorted.end(), sc);
      size_t hi = static_cast<size_t>(it - s_sorted.begin());
      size_t lo = hi - 1;
      cvm::real const t = (sc - s_sorted[lo]) / (s_sorted[hi] - s_sorted[lo]);
      z_floor_ref_bin[j] = (1.0 - t) * z_sorted[lo] + t * z_sorted[hi];
    }
  }
  z_floor_bin = z_floor_ref_bin;

  cvmodule->log("Pathtube bias \"" + name + "\" initialized z_floor from "
                "the reference path " + path_label + " (" +
                cvm::to_str(s_sorted.size()) + " samples).\n");
  return COLVARS_OK;
}


int colvarbias_pathtube::emit_history_row(std::vector<cvm::real> *snap)
{
  if (snap != nullptr) *snap = z_max_plus;

  cvm::real sum_zp = 0.0, sum_zp2 = 0.0;
  cvm::real min_n = (n_bins > 0) ? n_samp[0] : 0.0;
  size_t n_locked = 0, n_wall_rail = 0;
  cvm::real const tol_lo = z_max_min + 0.05 * (z_max_max - z_max_min);
  cvm::real const tol_hi = z_max_max - 0.05 * (z_max_max - z_max_min);
  for (size_t j = 0; j < n_bins; j++) {
    min_n = std::min(min_n, n_samp[j]);
    if (n_samp[j] < n_full) n_locked++;
    sum_zp  += z_max_plus[j];
    sum_zp2 += z_max_plus[j] * z_max_plus[j];
    if (z_max_plus[j] <= tol_lo || z_max_plus[j] >= tol_hi) n_wall_rail++;
  }
  cvm::real const mean_zp = (n_bins > 0) ? sum_zp / n_bins : 0.0;
  cvm::real const var_zp  = (n_bins > 0)
    ? std::max(cvm::real(0.0), sum_zp2 / n_bins - mean_zp * mean_zp)
    : 0.0;

  cvm::real zsq_acc = 0.0;
  size_t zsq_n = 0;
  for (size_t j = 0; j < n_bins; j++) {
    if (dz_weight_window[j] > 0.0) {
      zsq_acc += dz_sq_window[j] / dz_weight_window[j];
      zsq_n++;
    }
  }
  cvm::real const mean_dzsq = (zsq_n > 0) ? zsq_acc / zsq_n : 0.0;
  cvm::real const wall_active_frac = (total_hits_window > 0)
    ? static_cast<cvm::real>(wall_hits_window) /
      static_cast<cvm::real>(total_hits_window)
    : 0.0;

  std::ostream &os = cvmodule->proxy->output_stream(output_history_file,
                                                    "pathtube history file");
  if (!os) {
    return cvmodule->error("Error: pathtube cannot open history file \"" +
                           output_history_file + "\".\n", COLVARS_FILE_ERROR);
  }
  if (!history_header_written) {
    os << "# step  mean_zMaxPlus  std_zMaxPlus  min_Nsamp  frac_locked  "
          "frac_at_rail  mean_dzsq  wall_active\n";
    history_header_written = true;
  }
  os.setf(std::ios::scientific, std::ios::floatfield);
  os << cvmodule->step_absolute() << " "
     << std::setprecision(8) << mean_zp << " "
     << std::setprecision(8) << std::sqrt(var_zp) << " "
     << std::setprecision(8) << min_n << " "
     << std::setprecision(6) << static_cast<cvm::real>(n_locked) / n_bins << " "
     << std::setprecision(6) << static_cast<cvm::real>(n_wall_rail) / n_bins << " "
     << std::setprecision(8) << mean_dzsq << " "
     << std::setprecision(6) << wall_active_frac << "\n";
  cvmodule->proxy->flush_output_stream(output_history_file);

  std::fill(dz_sq_window.begin(), dz_sq_window.end(), 0.0);
  std::fill(dz_weight_window.begin(), dz_weight_window.end(), 0.0);
  wall_hits_window = 0;
  total_hits_window = 0;
  return COLVARS_OK;
}


int colvarbias_pathtube::emit_eval_row()
{
  size_t const K = z_max_snapshots.size();
  std::ostream &os = cvmodule->proxy->output_stream(output_eval_file,
                                                    "pathtube eval file");
  if (!os) {
    return cvmodule->error("Error: pathtube cannot open evaluation file \"" +
                           output_eval_file + "\".\n", COLVARS_FILE_ERROR);
  }
  if (!eval_header_written) {
    os << "# step  n_snap  delta_inst  delta_quarter  two_half_RMSE  "
          "two_half_R2  max_tau_int  eff_n_snap  converged\n";
    eval_header_written = true;
  }
  os.setf(std::ios::scientific, std::ios::floatfield);

  auto window_mean = [&](size_t a, size_t b) {
    std::vector<cvm::real> m(n_bins, 0.0);
    if (b <= a) return m;
    for (size_t k = a; k < b; k++)
      for (size_t j = 0; j < n_bins; j++) m[j] += z_max_snapshots[k][j];
    cvm::real const inv = 1.0 / static_cast<cvm::real>(b - a);
    for (size_t j = 0; j < n_bins; j++) m[j] *= inv;
    return m;
  };
  auto rms_rel = [&](std::vector<cvm::real> const &a,
                     std::vector<cvm::real> const &b) {
    cvm::real ssq = 0.0, mean = 0.0;
    for (size_t j = 0; j < n_bins; j++) {
      cvm::real const d = a[j] - b[j];
      ssq += d * d;
      mean += 0.5 * (a[j] + b[j]);
    }
    cvm::real const denom = (n_bins > 0) ? std::fabs(mean / n_bins) : 1.0;
    return std::sqrt(ssq / std::max<size_t>(1, n_bins)) /
           std::max<cvm::real>(denom, 1.0e-30);
  };

  cvm::real delta_inst = 0.0, delta_quarter = 0.0;
  cvm::real two_half_RMSE = 0.0, two_half_R2 = 0.0, max_tau_int = 1.0;
  if (K >= 2) delta_inst = rms_rel(z_max_snapshots[K-1], z_max_snapshots[K-2]);
  if (K >= 4) {
    std::vector<cvm::real> const h1 = window_mean(0, K/2);
    std::vector<cvm::real> const h2 = window_mean(K/2, K);
    two_half_RMSE = rms_rel(h1, h2);
    cvm::real ss_res = 0.0, ss_tot = 0.0, mean2 = 0.0;
    for (size_t j = 0; j < n_bins; j++) mean2 += h2[j];
    mean2 /= std::max<size_t>(1, n_bins);
    for (size_t j = 0; j < n_bins; j++) {
      ss_res += (h1[j] - h2[j]) * (h1[j] - h2[j]);
      ss_tot += (h2[j] - mean2) * (h2[j] - mean2);
    }
    two_half_R2 = (ss_tot > 0.0) ? 1.0 - ss_res / ss_tot : 0.0;
    std::vector<cvm::real> const q3 = window_mean(K/2, 3*K/4);
    std::vector<cvm::real> const q4 = window_mean(3*K/4, K);
    delta_quarter = rms_rel(q3, q4);
  }
  if (K >= 8) {
    for (size_t j = 0; j < n_bins; j++) {
      cvm::real mean_j = 0.0;
      for (size_t k = 0; k < K; k++) mean_j += z_max_snapshots[k][j];
      mean_j /= K;
      cvm::real var_j = 0.0;
      for (size_t k = 0; k < K; k++) {
        cvm::real const d = z_max_snapshots[k][j] - mean_j;
        var_j += d * d;
      }
      var_j /= K;
      if (var_j <= 0.0) continue;
      cvm::real tau = 1.0;
      for (size_t lag = 1; lag < K/2; lag++) {
        cvm::real c = 0.0;
        for (size_t k = 0; k + lag < K; k++) {
          c += (z_max_snapshots[k][j] - mean_j) *
               (z_max_snapshots[k+lag][j] - mean_j);
        }
        c /= (K - lag) * var_j;
        if (c < 0.0) break;
        tau += 2.0 * c;
      }
      max_tau_int = std::max(max_tau_int, tau);
    }
  }

  // max_tau_int is measured in envelope-snapshot intervals, so its effective
  // sample count must use the number of snapshots, not the raw per-bin MD
  // visitation count (the two quantities have different units).
  cvm::real const eff_n = static_cast<cvm::real>(K) /
    (2.0 * std::max<cvm::real>(1.0, max_tau_int));

  size_t n_locked = 0, n_rail = 0;
  cvm::real const tol_lo = z_max_min + 0.05 * (z_max_max - z_max_min);
  cvm::real const tol_hi = z_max_max - 0.05 * (z_max_max - z_max_min);
  for (size_t j = 0; j < n_bins; j++) {
    if (n_samp[j] < n_full) n_locked++;
    if (z_max_plus[j] <= tol_lo || z_max_plus[j] >= tol_hi) n_rail++;
  }
  int const converged = (n_locked == 0 && n_rail == 0 && K >= 4 &&
                         two_half_RMSE < 0.05 && delta_quarter < 0.05) ? 1 : 0;

  os << cvmodule->step_absolute() << " " << K << " "
     << std::setprecision(6) << delta_inst << " "
     << std::setprecision(6) << delta_quarter << " "
     << std::setprecision(6) << two_half_RMSE << " "
     << std::setprecision(6) << two_half_R2 << " "
     << std::setprecision(6) << max_tau_int << " "
     << std::setprecision(8) << eff_n << " "
     << converged << "\n";
  cvmodule->proxy->flush_output_stream(output_eval_file);
  return COLVARS_OK;
}
