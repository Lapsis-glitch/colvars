// -*- c++ -*-

// This file is part of the Collective Variables module (Colvars).
// The original version of Colvars and its updates are located at:
// https://github.com/Colvars/colvars
// Please update all Colvars source files before making any changes.
// If you wish to distribute your changes, please submit them to the
// Colvars repository at GitHub.

#ifndef COLVARBIAS_PATHTUBE_H
#define COLVARBIAS_PATHTUBE_H

#include <cstdint>
#include <string>
#include <vector>

#include "colvarbias.h"


/// \brief Path-tube bias confining a path-distance colvar `z` to a
/// (possibly s-dependent, possibly asymmetric) flat-bottom envelope
/// around a path parameterized by a progress colvar `s`.
///
/// The bias acts on exactly two scalar colvars, in the order (z, s).
/// The wall is flat-bottom in the variable `dz = z - z_floor(s)`:
///   U(z, s) = (1/2) k (dz - z_max_plus(s))^2     if dz >  z_max_plus(s)
///           = (1/2) k (dz + z_max_minus(s))^2    if dz < -z_max_minus(s)
///           = 0                                  otherwise
/// `z_max_plus`, `z_max_minus`, and `z_floor` are discretized on an
/// `nBins` grid over `s` and Gaussian-smoothed in s with kernel width
/// `sigma = binSmoothing * bin_spacing`.
///
/// Two top-level modes (`mode`):
///   - prescribed: envelope loaded from `zMaxProfileFile` (2-col
///                 symmetric or 3-col asymmetric) and held immutable;
///                 no histogram, no DoF.
///   - adaptive  : envelope evolves so it tracks the local PMF contour
///                 F(dz | s) - F(0 | s) = dF_target.
///
/// Two adaptation methods (`adaptMethod`, adaptive mode only):
///   - contour: every `adaptStride` steps, relax `z_max_+/-[j]` toward
///              the empirical contour read from a per-bin 1D dz
///              histogram, with relaxation rate `adaptStride /
///              adaptRelaxTime`. Gaussian-fallback when the histogram
///              has no crossing inside its range.
///   - xl     : BAOAB Langevin on `z_max_+/-[j]` with `xlMass`,
///              `xlFriction`, `xlTemp`; force = wall back-action +
///              `xlFEStrength * (dF_target - F_hat)`.
///
/// `z_floor[j]` may be loaded from a 2-col `zFloorProfileFile`,
/// computed from a `zFloorPathFile` (requires aspath/azpath-flavored
/// colvars), or relaxed adaptively toward the weighted mean of dz when
/// `zFloorAdaptive yes`.
///
/// Spec keywords beyond the historical Z_width set:
///   - `anchored`         : anchor F_hat reference at the dz=0 bin
///                          instead of argmax(H); two-sided crossing.
///   - `freezeTube`       : short-circuit all adaptation; envelope
///                          stays at its initialized values forever.
///   - `jacobianDim`      : subtract `(3 - N)/2 * kT * ln(|dz|/dz_ref)`
///                          from F_hat to compensate for the volume-
///                          element Jacobian of an N-dim CV-space
///                          azpath. Default 0 (no shift).
///   - `flatPmfWidenAfter`, `flatPmfWidenFactor`, `flatPmfMaxWidens`:
///                          inflate the per-bin envelope when contour
///                          finder repeatedly fails (flat F_hat(dz)).
///
/// Order of `colvars` keyword is load-bearing: `colvars z s`.
class colvarbias_pathtube : public colvarbias {
public:

  colvarbias_pathtube(colvarmodule *cvmodule_in, char const *key);
  ~colvarbias_pathtube() override;

  int init(std::string const &conf) override;
  int update() override;

  int write_output_files() override;
  std::ostream &write_traj_label(std::ostream &os) override;
  std::ostream &write_traj(std::ostream &os) override;

  std::string const get_state_params() const override;
  int set_state_params(std::string const &conf) override;
  std::ostream &write_state_data(std::ostream &os) override;
  cvm::memory_stream &write_state_data(cvm::memory_stream &os) override;
  std::istream &read_state_data(std::istream &is) override;
  cvm::memory_stream &read_state_data(cvm::memory_stream &is) override;

protected:

  enum mode_t { MODE_PRESCRIBED, MODE_ADAPTIVE };
  enum adapt_method_t { ADAPT_CONTOUR, ADAPT_XL };

  // ===== Configuration (set in init, immutable thereafter) =====

  // ---- Mode + method ----
  mode_t          mode             = MODE_ADAPTIVE;
  adapt_method_t  adapt_method     = ADAPT_CONTOUR;
  bool            z_max_asymmetric = true;

  // ---- s-grid + wall ----
  cvm::real force_k       = 1000.0;
  size_t    n_bins        = 30;
  cvm::real s_min         = 0.0;
  cvm::real s_max         = 1.0;
  cvm::real bin_smoothing = 1.0;
  cvm::real bin_spacing   = 0.0;   ///< Derived in init.
  cvm::real sigma         = 0.0;   ///< Derived in init.

  // ---- Envelope config ----
  cvm::real   z_max_initial   = 0.15;
  cvm::real   z_max_min       = 0.001;
  cvm::real   z_max_max       = 0.4;
  cvm::real   z_max_dF_target = 0.6;
  std::string z_max_profile_file;
  std::string output_z_max_profile_file;

  // ---- Adaptation timing ----
  size_t            adapt_stride      = 200;
  cvm::step_number  adapt_start_steps = 0;
  cvm::real         adapt_relax_time  = 2000.0;  ///< In simulation steps.

  // ---- Histogram ----
  size_t    n_z_hist_bins     = 60;
  /// Per-s-bin dz-histogram geometry. The histogram for s-bin j spans
  /// [z_hist_lo[j], z_hist_lo[j] + n_z_hist_bins*z_hist_bin_width[j]].
  /// Default (zHistAutoRange off) initializes every bin to the legacy
  /// uniform [-1.5*zMaxMax, +1.5*zMaxMax] so behavior is unchanged.
  /// With zHistAutoRange on, each bin re-ranges to follow its own dz data
  /// ([mean_dz +/- 6 sigma_dz]), fully decoupled from zMaxMax.
  bool                   z_hist_auto_range = false;
  std::vector<cvm::real> z_hist_lo;
  std::vector<cvm::real> z_hist_bin_width;

  // ---- Sample gating ----
  cvm::real n_min  = 100.0;
  cvm::real n_full = 1000.0;

  // ---- XL ----
  cvm::real xl_mass        = 5.0;
  cvm::real xl_friction    = 50.0;
  cvm::real xl_temp        = 0.0;   ///< If 0 in init, set to target_temperature().
  cvm::real xl_fe_strength = 0.6;

  // ---- z_floor ----
  bool        z_floor_active     = false;  ///< true if any z_floor-related keyword set or adaptive.
  bool        z_floor_adaptive   = true;
  cvm::real   z_floor_initial    = 0.0;
  cvm::real   z_floor_relax_time = 5000.0;
  std::string z_floor_profile_file;
  std::string z_floor_path_file;
  std::string output_z_floor_profile_file;

  // ---- NEW: spec §6 flags ----
  bool      anchored             = false;
  bool      frozen               = false;
  /// If false, the lower (dz < -z_max_minus) wall is disabled entirely and z is
  /// left free below the floor; only the upper wall acts/adapts. Correct for
  /// one-sided perpendicular coordinates (azpathCV/aspathCV), where z is
  /// unbounded below and the floor is ~its most-negative reachable value.
  bool      lower_wall           = true;
  int       jacobian_dim         = 0;
  int       flat_pmf_widen_after = 5;
  cvm::real flat_pmf_widen_factor = 1.5;
  int       flat_pmf_max_widens  = 3;

  // ---- Derived from jacobian_dim (set in init) ----
  cvm::real jacobian_factor = 0.0;   ///< = (3 - jacobian_dim) / 2.
  /// Per-bin jacobian dz reference (= 0.25 * z_hist_bin_width[j]) is now
  /// computed locally where needed, since the bin width is per-s-bin.

  // ---- Cached at init ----
  cvm::real kT_phys = 0.0;   ///< boltzmann * target_temperature; refreshed in update.
  cvm::real xl_kT   = 0.0;   ///< boltzmann * xl_temp.

  // ---- Output ----
  bool        output_envelope       = true;
  size_t      output_profile_freq   = 0;
  std::string output_profile_file;
  /// 2D map of the per-bin dz-histogram over (s, z): raw weighted counts plus
  /// the conditional free energy F(z|s). Written at output_profile_freq.
  std::string output_2d_pmf_file;
  bool        output_history        = false;
  bool        output_evaluation     = false;
  size_t      history_freq          = 0;
  std::string output_history_file;
  std::string output_eval_file;

  // ===== Per-bin state (mutates each step / adapt stride) =====

  // ---- Envelope (current + initial/prescribed reference) ----
  std::vector<cvm::real> z_max_plus;
  std::vector<cvm::real> z_max_minus;
  std::vector<cvm::real> z_max_plus_ref;
  std::vector<cvm::real> z_max_minus_ref;

  // ---- z_floor (current + reference) ----
  std::vector<cvm::real> z_floor_bin;
  std::vector<cvm::real> z_floor_ref_bin;

  // ---- Sample count (soft, kernel-weighted) ----
  std::vector<cvm::real> n_samp;

  // ---- XL Langevin DoFs ----
  std::vector<cvm::real> z_max_plus_vel;
  std::vector<cvm::real> z_max_minus_vel;
  std::vector<cvm::real> z_max_plus_force_prev;
  std::vector<cvm::real> z_max_minus_force_prev;
  bool                   have_prev_xl_force = false;

  // ---- Per-bin 1D dz histogram (z_hist[j][k]) ----
  std::vector<std::vector<cvm::real>> z_hist;

  // ---- dz running moments (long: lifetime of bin since last z_floor reset) ----
  std::vector<cvm::real> dz_sum_long;
  std::vector<cvm::real> dz_sq_long;
  std::vector<cvm::real> dz_weight_long;

  // ---- dz window accumulators (no automatic reset; read by diagnostics) ----
  std::vector<cvm::real> dz_sq_window;
  std::vector<cvm::real> dz_weight_window;
  size_t wall_hits_window  = 0;
  size_t total_hits_window = 0;

  // ---- NEW: spec §6 per-bin state ----
  std::vector<int32_t>   contour_fail_streak;     ///< [§6.4]
  std::vector<int32_t>   flat_pmf_widen_counter;  ///< [§6.4]
  std::vector<cvm::real> z_max_plus_avg;          ///< [§6.5] output-only
  std::vector<cvm::real> z_max_minus_avg;         ///< [§6.5] output-only
  std::vector<cvm::real> z_max_avg_weight;        ///< [§6.5] running weight

  // ---- Eval snapshots (optional history of envelope) ----
  std::vector<std::vector<cvm::real>> z_max_snapshots;

  // ---- Output header bookkeeping ----
  bool history_header_written = false;
  bool eval_header_written    = false;

  // ---- Last-step cache (for write_traj) ----
  cvm::real last_z_max_plus  = 0.0;
  cvm::real last_z_max_minus = 0.0;
  cvm::real last_z_floor     = 0.0;
  cvm::real last_dz          = 0.0;
  bool      last_wall_active = false;

  // ===== Inline bin helpers =====

  inline cvm::real bin_center(size_t j) const {
    return s_min + (static_cast<cvm::real>(j) + cvm::real(0.5)) * bin_spacing;
  }
  inline long z_bin_of(cvm::real dz, size_t j) const {
    if (j >= z_hist_bin_width.size() || z_hist_bin_width[j] <= 0.0) return -1;
    long const k = static_cast<long>(
      std::floor((dz - z_hist_lo[j]) / z_hist_bin_width[j]));
    if (k < 0 || k >= static_cast<long>(n_z_hist_bins)) return -1;
    return k;
  }
  inline cvm::real z_bin_center(size_t k, size_t j) const {
    return z_hist_lo[j] +
           (static_cast<cvm::real>(k) + cvm::real(0.5)) * z_hist_bin_width[j];
  }

  // ===== Algorithm helpers (defined across later phases) =====

  /// Sample-count ramp r in [0, 1].
  cvm::real ramp(cvm::real Nj) const;

  /// Locate the contour `F_hat(dz) = +/- dF_target` walking from the
  /// anchor (argmax(H), or k_anchor for `dz=0` when `anchored=true`).
  /// Returns the signed dz of the crossing in `z_contour`. Returns
  /// false if no crossing inside the histogram.
  /// `j` is needed for the Jacobian correction; pass `SIZE_MAX` to skip.
  bool find_contour_side(std::vector<cvm::real> const &H,
                         cvm::real beta,
                         int side,
                         size_t j,
                         cvm::real &z_contour) const;

  /// Jacobian shift `(3 - N)/2 * kT * ln(|dz|/dz_ref)` to subtract
  /// from `F_hat_raw`. Returns 0 when `jacobian_dim <= 0`.
  cvm::real jacobian_shift(size_t j, cvm::real dz_val) const;

  /// Re-size bin `j`'s dz-histogram window to follow its dz data
  /// ([mean +/- 6 sigma], hysteresis-gated). Resets z_hist[j] on a re-range.
  /// Only invoked when zHistAutoRange is on.
  void update_z_hist_range(size_t j);

  /// Contour adaptation step for bin `j`. Updates z_max_+/-[j],
  /// flat_pmf_widen_counter[j], contour_fail_streak[j].
  void adapt_contour_bin(size_t j);

  /// FE-feedback force on (z_max_plus[j], z_max_minus[j]). Sets to 0
  /// when the histogram is empty or the wall is outside the histogram.
  void compute_xl_fe_force(size_t j,
                           cvm::real &F_plus_fe,
                           cvm::real &F_minus_fe);

  /// Relax z_floor[j] toward weighted-mean dz; reset z_hist[j] and
  /// dz_*_long[j] (past samples were against the *old* floor).
  void update_z_floor_bin(size_t j);

  /// Periodic per-bin envelope dump.
  int write_profile_file();

  /// Write the 2D (s, z) map of the dz-histogram: raw weighted counts and the
  /// conditional free energy F(z|s) = -kT ln H - jacobian, per column. The
  /// joint surface is F(s,z) = F(z|s) + CZAR F(s) (add F(s) downstream).
  int write_2d_pmf_file();

  // ----- Profile loaders -----
  int load_two_col_profile(std::string const &fname,
                           std::string const &label,
                           std::vector<cvm::real> &per_bin,
                           bool require_positive);
  int load_three_col_profile(std::string const &fname,
                             std::string const &label,
                             std::vector<cvm::real> &per_bin_plus,
                             std::vector<cvm::real> &per_bin_minus);
  int init_z_floor_from_path_file(std::string const &fname);

  // ----- Output rows -----
  int emit_history_row(std::vector<cvm::real> *snap = nullptr);
  int emit_eval_row();

  // ----- State I/O templates -----
  template <typename OST> OST &write_state_data_template_(OST &os);
  template <typename IST> IST &read_state_data_template_(IST &is);
};

#endif // COLVARBIAS_PATHTUBE_H
