// -*- c++ -*-

// Unit tests for colvarbias_pathtube per spec §11.1:
//   - bin_center / z_bin_of / z_bin_center round-trip
//   - ramp() boundary values
//   - jacobian_shift on synthetic F_raw = dF + (3-N)/2 * kT * ln(z/z_ref)
//   - find_contour_side: vanilla, anchored, with jacobian correction
//   - adapt_contour_bin flat-PMF widen detector
//   - update_z_floor_bin post-conditions
//   - state I/O round-trip via cvm::memory_stream
//
// The bias instance is created with a minimal colvarproxy_stub backing
// for cvmodule->error() / cvmodule->log(), then the per-bin arrays are
// populated manually (init() is not invoked because that path requires
// two real colvars). A friend test subclass with `using`-declarations
// exposes the protected helpers and state to the test code.

#include <cmath>
#include <cstdint>
#include <iostream>
#include <fstream>
#include <iterator>
#include <sstream>
#include <string>
#include <vector>

#include "colvarbias_pathtube.h"
#include "colvarmodule.h"
#include "colvars_memstream.h"
#include "colvarproxy.h"
#include "colvarproxy_stub.h"


namespace {

class pathtube_test : public colvarbias_pathtube {
public:
  pathtube_test(colvarmodule *cvmod, char const *key)
    : colvarbias_pathtube(cvmod, key) {}

  using colvarbias_pathtube::ramp;
  using colvarbias_pathtube::find_contour_side;
  using colvarbias_pathtube::jacobian_shift;
  using colvarbias_pathtube::adapt_contour_bin;
  using colvarbias_pathtube::hist_refilling;
  using colvarbias_pathtube::update_z_floor_bin;
  using colvarbias_pathtube::bin_center;
  using colvarbias_pathtube::z_bin_of;
  using colvarbias_pathtube::z_bin_center;

  // Scalar config (all protected in base; exposed for manual setup).
  using colvarbias_pathtube::n_bins;
  using colvarbias_pathtube::s_min;
  using colvarbias_pathtube::s_max;
  using colvarbias_pathtube::bin_smoothing;
  using colvarbias_pathtube::bin_spacing;
  using colvarbias_pathtube::sigma;
  using colvarbias_pathtube::force_k;
  using colvarbias_pathtube::z_max_initial;
  using colvarbias_pathtube::z_max_min;
  using colvarbias_pathtube::z_max_max;
  using colvarbias_pathtube::z_max_dF_target;
  using colvarbias_pathtube::n_z_hist_bins;
  using colvarbias_pathtube::z_hist_lo;
  using colvarbias_pathtube::z_hist_bin_width;
  using colvarbias_pathtube::z_hist_auto_range;
  using colvarbias_pathtube::update_z_hist_range;
  using colvarbias_pathtube::output_2d_pmf_file;
  using colvarbias_pathtube::write_2d_pmf_file;
  using colvarbias_pathtube::emit_history_row;
  using colvarbias_pathtube::emit_eval_row;
  using colvarbias_pathtube::n_min;
  using colvarbias_pathtube::n_full;
  using colvarbias_pathtube::adapt_stride;
  using colvarbias_pathtube::adapt_relax_time;
  using colvarbias_pathtube::z_floor_relax_time;
  using colvarbias_pathtube::z_floor_adaptive;
  using colvarbias_pathtube::z_max_asymmetric;
  using colvarbias_pathtube::anchored;
  using colvarbias_pathtube::anchored_band;
  using colvarbias_pathtube::anchor_min_fraction;
  using colvarbias_pathtube::frozen;
  using colvarbias_pathtube::lower_wall;
  using colvarbias_pathtube::contour_resolved;
  using colvarbias_pathtube::jacobian_squared_metric;
  using colvarbias_pathtube::jacobian_dim;
  using colvarbias_pathtube::flat_pmf_widen_after;
  using colvarbias_pathtube::flat_pmf_widen_factor;
  using colvarbias_pathtube::flat_pmf_max_widens;
  using colvarbias_pathtube::jacobian_factor;
  using colvarbias_pathtube::kT_phys;
  using colvarbias_pathtube::mode;
  using colvarbias_pathtube::MODE_ADAPTIVE;
  using colvarbias_pathtube::MODE_PRESCRIBED;

  // Per-bin arrays.
  using colvarbias_pathtube::z_max_plus;
  using colvarbias_pathtube::z_max_minus;
  using colvarbias_pathtube::z_max_plus_ref;
  using colvarbias_pathtube::z_max_minus_ref;
  using colvarbias_pathtube::z_floor_bin;
  using colvarbias_pathtube::z_floor_ref_bin;
  using colvarbias_pathtube::n_samp;
  using colvarbias_pathtube::z_hist;
  using colvarbias_pathtube::dz_sum_long;
  using colvarbias_pathtube::dz_sq_long;
  using colvarbias_pathtube::dz_weight_long;
  using colvarbias_pathtube::dz_sq_window;
  using colvarbias_pathtube::dz_weight_window;
  using colvarbias_pathtube::wall_hits_window;
  using colvarbias_pathtube::total_hits_window;
  using colvarbias_pathtube::contour_fail_streak;
  using colvarbias_pathtube::flat_pmf_widen_counter;
  using colvarbias_pathtube::z_max_plus_avg;
  using colvarbias_pathtube::z_max_minus_avg;
  using colvarbias_pathtube::z_max_avg_weight;
  using colvarbias_pathtube::state_format_version;
  using colvarbias_pathtube::output_history_file;
  using colvarbias_pathtube::output_eval_file;
  using colvarbias_pathtube::z_max_snapshots;
};


// Configure a bias instance with grid layout matching the smoke tests
// (n_bins=30, s in [0,1], n_z_hist=60, z_max_max=0.4, kT=0.6).
// Allocates all per-bin arrays and zeros them.
void configure_default(pathtube_test &b)
{
  b.n_bins        = 30;
  b.s_min         = 0.0;
  b.s_max         = 1.0;
  b.bin_smoothing = 1.0;
  b.bin_spacing   = (b.s_max - b.s_min) / b.n_bins;
  b.sigma         = b.bin_smoothing * b.bin_spacing;

  b.force_k       = 1000.0;
  b.z_max_initial = 0.15;
  b.z_max_min     = 0.001;
  b.z_max_max     = 0.4;
  b.z_max_dF_target = 0.6;

  b.n_z_hist_bins     = 60;
  b.z_hist_auto_range = false;

  b.n_min  = 100.0;
  b.n_full = 1000.0;

  b.adapt_stride       = 200;
  b.adapt_relax_time   = 2000.0;
  b.z_floor_relax_time = 5000.0;
  b.z_floor_adaptive   = true;

  b.z_max_asymmetric = true;
  b.anchored         = false;
  b.frozen           = false;
  // These tests exercise both walls; lowerWall now defaults to off.
  b.lower_wall       = true;
  b.jacobian_dim     = 0;
  b.jacobian_factor  = (3.0 - b.jacobian_dim) / 2.0;
  b.flat_pmf_widen_after  = 5;
  b.flat_pmf_widen_factor = 1.5;
  b.flat_pmf_max_widens   = 3;

  b.kT_phys = 0.6;
  b.mode    = pathtube_test::MODE_ADAPTIVE;

  b.z_max_plus.assign(b.n_bins,      b.z_max_initial);
  b.z_max_minus.assign(b.n_bins,     b.z_max_initial);
  b.z_max_plus_ref.assign(b.n_bins,  b.z_max_initial);
  b.z_max_minus_ref.assign(b.n_bins, b.z_max_initial);
  b.z_floor_bin.assign(b.n_bins,     0.0);
  b.z_floor_ref_bin.assign(b.n_bins, 0.0);
  b.n_samp.assign(b.n_bins, 0.0);
  b.contour_resolved.assign(b.n_bins, 0);

  b.z_hist.assign(b.n_bins, std::vector<cvm::real>(b.n_z_hist_bins, 0.0));
  {
    cvm::real const half = 1.5 * b.z_max_max;   // legacy uniform window
    b.z_hist_lo.assign(b.n_bins, -half);
    b.z_hist_bin_width.assign(b.n_bins, 2.0 * half / b.n_z_hist_bins);
  }
  b.dz_sum_long.assign(b.n_bins,    0.0);
  b.dz_sq_long.assign(b.n_bins,     0.0);
  b.dz_weight_long.assign(b.n_bins, 0.0);
  b.dz_sq_window.assign(b.n_bins,    0.0);
  b.dz_weight_window.assign(b.n_bins, 0.0);
  b.wall_hits_window  = 0;
  b.total_hits_window = 0;

  b.contour_fail_streak.assign(b.n_bins, 0);
  b.flat_pmf_widen_counter.assign(b.n_bins, 0);
  b.z_max_plus_avg.assign(b.n_bins,   b.z_max_initial);
  b.z_max_minus_avg.assign(b.n_bins,  b.z_max_initial);
  b.z_max_avg_weight.assign(b.n_bins, 0.0);
}


// Populate z_hist[j] with a Gaussian peaked at dz_peak with std sigma_dz.
// Returns the analytical z where F_hat = dF (relative to peak).
cvm::real fill_gaussian_hist(pathtube_test &b, size_t j,
                             cvm::real dz_peak, cvm::real sigma_dz,
                             cvm::real total_weight)
{
  for (size_t k = 0; k < b.n_z_hist_bins; k++) {
    cvm::real const dz = b.z_bin_center(k, j);
    cvm::real const arg = (dz - dz_peak) / sigma_dz;
    b.z_hist[j][k] = total_weight * std::exp(-0.5 * arg * arg);
  }
  // For a Gaussian F = (kT) * 0.5 * ((dz-peak)/sigma)^2; crossing at
  // F = dF gives (dz - peak) = sigma * sqrt(2*dF/kT). Returns +side.
  return dz_peak + sigma_dz * std::sqrt(2.0 * b.z_max_dF_target / b.kT_phys);
}


bool approx_eq(cvm::real a, cvm::real b, cvm::real tol)
{
  return std::fabs(a - b) <= tol;
}


// ---------- tests ----------

int test_bin_roundtrip(pathtube_test &b)
{
  int fails = 0;
  for (size_t j = 0; j < b.n_bins; j++) {
    cvm::real const s = b.bin_center(j);
    if (!approx_eq(s, b.s_min + (j + 0.5) * b.bin_spacing, 1e-12)) {
      std::cerr << "bin_center(" << j << ") wrong\n"; fails++;
    }
  }
  for (size_t k = 0; k < b.n_z_hist_bins; k++) {
    cvm::real const dz = b.z_bin_center(k, 0);
    long const kk = b.z_bin_of(dz, 0);
    if (kk != static_cast<long>(k)) {
      std::cerr << "z_bin round-trip failed at k=" << k
                << " (got back " << kk << ")\n";
      fails++;
    }
  }
  return fails;
}


int test_ramp(pathtube_test &b)
{
  int fails = 0;
  if (!approx_eq(b.ramp(b.n_min - 1.0), 0.0, 1e-12))                                  { std::cerr << "ramp pre-min != 0\n"; fails++; }
  if (!approx_eq(b.ramp(b.n_min),       0.0, 1e-12))                                  { std::cerr << "ramp at min != 0\n"; fails++; }
  if (!approx_eq(b.ramp(b.n_full),      1.0, 1e-12))                                  { std::cerr << "ramp at full != 1\n"; fails++; }
  if (!approx_eq(b.ramp(b.n_full + 100.0), 1.0, 1e-12))                               { std::cerr << "ramp past full != 1\n"; fails++; }
  cvm::real const mid = 0.5 * (b.n_min + b.n_full);
  if (!approx_eq(b.ramp(mid), 0.5, 1e-12))                                            { std::cerr << "ramp at midpoint != 0.5\n"; fails++; }
  return fails;
}


int test_find_contour_vanilla(pathtube_test &b)
{
  size_t const j = 5;
  cvm::real const sigma_dz = 0.04;
  cvm::real const expected = fill_gaussian_hist(b, j, /*peak*/0.0, sigma_dz, 1000.0);
  cvm::real z_plus = 0.0, z_minus = 0.0;
  bool const ok_p = b.find_contour_side(b.z_hist[j], 1.0 / b.kT_phys, +1, j, z_plus);
  bool const ok_m = b.find_contour_side(b.z_hist[j], 1.0 / b.kT_phys, -1, j, z_minus);
  int fails = 0;
  if (!ok_p)                                          { std::cerr << "vanilla find_contour +1 failed\n"; fails++; }
  if (!ok_m)                                          { std::cerr << "vanilla find_contour -1 failed\n"; fails++; }
  cvm::real const tol = b.z_hist_bin_width[j];
  if (ok_p && !approx_eq(z_plus,  +expected, tol))    { std::cerr << "vanilla +crossing " << z_plus  << " vs " <<  expected << "\n"; fails++; }
  if (ok_m && !approx_eq(z_minus, -expected, tol))    { std::cerr << "vanilla -crossing " << z_minus << " vs " << -expected << "\n"; fails++; }
  return fails;
}


int test_find_contour_anchored(pathtube_test &b)
{
  // Asymmetric peak: shift to +0.05; anchored=true uses dz=0 as reference
  // so the magnitudes of +crossing and -crossing should differ.
  b.anchored = true;
  size_t const j = 7;
  cvm::real const peak     = 0.05;
  cvm::real const sigma_dz = 0.04;
  for (size_t k = 0; k < b.n_z_hist_bins; k++) {
    cvm::real const dz = b.z_bin_center(k, j);
    cvm::real const arg = (dz - peak) / sigma_dz;
    b.z_hist[j][k] = 1000.0 * std::exp(-0.5 * arg * arg);
  }
  cvm::real z_plus = 0.0, z_minus = 0.0;
  bool const ok_p = b.find_contour_side(b.z_hist[j], 1.0 / b.kT_phys, +1, j, z_plus);
  bool const ok_m = b.find_contour_side(b.z_hist[j], 1.0 / b.kT_phys, -1, j, z_minus);
  int fails = 0;
  if (!ok_p || !ok_m) { std::cerr << "anchored find_contour failed\n"; fails++; }
  // |z_plus| should be roughly the offset from 0 where F(z) - F(0) = dF.
  // F(z) - F(0) = (kT/2)((z-peak)^2 - peak^2) / sigma^2 = dF
  // => (z-peak)^2 = peak^2 + 2*dF*sigma^2/kT
  cvm::real const halfsq = peak * peak + 2.0 * b.z_max_dF_target * sigma_dz * sigma_dz / b.kT_phys;
  cvm::real const half   = std::sqrt(halfsq);
  cvm::real const expected_plus  = peak + half;
  cvm::real const expected_minus = peak - half;
  cvm::real const tol = 1.5 * b.z_hist_bin_width[j];
  if (ok_p && !approx_eq(z_plus,  expected_plus,  tol)) { std::cerr << "anchored +crossing " << z_plus  << " vs " << expected_plus  << "\n"; fails++; }
  if (ok_m && !approx_eq(z_minus, expected_minus, tol)) { std::cerr << "anchored -crossing " << z_minus << " vs " << expected_minus << "\n"; fails++; }
  b.anchored = false;  // reset
  return fails;
}


int test_jacobian_shift(pathtube_test &b)
{
  // Direct check of jacobian_shift formula:
  //   shift = jacobian_factor * kT * ln(|dz|/dz_ref)
  // where dz_ref = max(|peak_center|, jacobian_dz_ref), with peak_center
  // determined by argmax(z_hist[j]).
  int fails = 0;

  size_t const j = 9;
  // Place a single non-zero bin at k_peak so argmax is deterministic.
  std::fill(b.z_hist[j].begin(), b.z_hist[j].end(), 0.0);
  size_t const k_peak = 40;                                // dz ~ +0.21
  b.z_hist[j][k_peak] = 1.0;
  cvm::real const peak_center = b.z_bin_center(k_peak, j);
  cvm::real const jac_dz_ref  = 0.25 * b.z_hist_bin_width[j];
  cvm::real const dz_ref      = std::max(std::fabs(peak_center), jac_dz_ref);

  // jacobian_dim = 0 => shift = 0 always (legacy behavior preserved).
  b.jacobian_dim = 0;
  b.jacobian_factor = (3.0 - b.jacobian_dim) / 2.0;
  if (!approx_eq(b.jacobian_shift(j, 0.05), 0.0, 1e-12))               { std::cerr << "jac dim=0 not 0\n"; fails++; }

  // jacobian_dim = 2 => factor = 0.5
  b.jacobian_dim = 2;
  b.jacobian_factor = (3.0 - b.jacobian_dim) / 2.0;
  cvm::real const dz_test = 0.05;
  cvm::real const dz_abs  = std::max(std::fabs(dz_test), jac_dz_ref);
  cvm::real const expected_dim2 = 0.5 * b.kT_phys * std::log(dz_abs / dz_ref);
  if (!approx_eq(b.jacobian_shift(j, dz_test), expected_dim2, 1e-12)) { std::cerr << "jac dim=2 mismatch\n"; fails++; }

  // jacobian_dim = 4 => factor = -0.5 (sign flips)
  b.jacobian_dim = 4;
  b.jacobian_factor = (3.0 - b.jacobian_dim) / 2.0;
  cvm::real const expected_dim4 = -0.5 * b.kT_phys * std::log(dz_abs / dz_ref);
  if (!approx_eq(b.jacobian_shift(j, dz_test), expected_dim4, 1e-12)) { std::cerr << "jac dim=4 mismatch\n"; fails++; }

  // Reset to default for subsequent tests.
  b.jacobian_dim    = 0;
  b.jacobian_factor = 1.5;
  return fails;
}


// Harmonic fallback of adapt_contour_bin (upper wall) when the histogram
// does not resolve the contour, for the corrected dimensionality-aware
// expressions:
//   squared-distance z (a*pathCV): z_max = (2 beta dF / d_perp) <dz>
//                                   (= sigma * beta dF * sqrt(2/d_perp) if <dz> <= 0)
//   distance-like z   (g*pathCV): z_max = sqrt(2 beta dF <dz^2> / d_perp)
//   jacobianDim = 0 (unknown):     legacy  <dz> + sigma * sqrt(2 beta dF)
// The bin relaxes toward the target with lam = adapt_stride/adapt_relax_time.
int test_fallback_formula(pathtube_test &b)
{
  int fails = 0;
  size_t const j = 7;
  cvm::real const lam = std::min<cvm::real>(1.0, b.adapt_stride / b.adapt_relax_time);
  cvm::real const beta_dF = b.z_max_dF_target / b.kT_phys;
  auto run_case = [&](int jdim, bool squared, cvm::real mean, cvm::real msq,
                      cvm::real expected_target, char const *label) {
    std::fill(b.z_hist[j].begin(), b.z_hist[j].end(), 0.0);   // contour never found
    b.jacobian_dim = jdim;
    b.jacobian_squared_metric = squared;
    b.jacobian_factor = squared ? (3.0 - jdim) / 2.0 : (2.0 - jdim);
    cvm::real const W = 10.0 * b.n_min;
    b.dz_weight_long[j] = W;
    b.dz_sum_long[j]    = mean * W;
    b.dz_sq_long[j]     = msq  * W;
    cvm::real const z0 = 0.5 * (b.z_max_min + b.z_max_max);
    b.z_max_plus[j]  = z0;
    b.z_max_minus[j] = z0;
    b.contour_fail_streak[j]    = 0;
    b.flat_pmf_widen_counter[j] = 0;
    b.adapt_contour_bin(j);
    cvm::real const tgt = std::max(b.z_max_min, std::min(b.z_max_max, expected_target));
    cvm::real const expected = z0 + lam * (tgt - z0);
    if (!approx_eq(b.z_max_plus[j], expected, 1e-9)) {
      std::cerr << "fallback " << label << ": expected z_max_plus " << expected
                << " got " << b.z_max_plus[j] << "\n";
      fails++;
    }
    if (b.contour_resolved[j] != 0) {
      std::cerr << "fallback " << label << ": contour_resolved should be 0\n";
      fails++;
    }
  };
  // Moments chosen so all targets stay inside [z_max_min, z_max_max].
  cvm::real const mean = 0.05, var = 0.0004, msq = var + mean * mean;
  cvm::real const sigma = std::sqrt(var);
  // squared metric, d_perp = 1 (jacobianDim 2)
  run_case(2, true,  mean, msq, 2.0 * beta_dF * mean,               "sq d1");
  // squared metric, d_perp = 2 (jacobianDim 3)
  run_case(3, true,  mean, msq, beta_dF * mean,                     "sq d2");
  // squared metric, non-positive mean -> sigma form
  run_case(2, true,  0.0,  var, sigma * beta_dF * std::sqrt(2.0),   "sq mean<=0");
  // distance-like metric, d_perp = 1
  run_case(2, false, mean, msq, std::sqrt(2.0 * beta_dF * msq),      "lin d1");
  // unknown dimensionality -> legacy Gaussian expression
  run_case(0, true,  mean, msq, mean + sigma * std::sqrt(2.0 * beta_dF), "legacy");
  // restore fixture defaults
  b.jacobian_dim = 0;
  b.jacobian_squared_metric = true;
  b.jacobian_factor = 1.5;
  return fails;
}


int test_widen_detector(pathtube_test &b)
{
  size_t const j = 11;
  // Empty histogram: every contour walk fails. To isolate the widen
  // detector from the Gaussian-fallback relaxation, set the dz moments
  // so the fallback target equals z_max_initial:
  //   mean_dz = 0; gauss_half = sigma_dz * sqrt(2*dF/kT) = z_max_initial
  //   => sigma_dz = z_max_initial / sqrt(2*dF/kT); var = sigma_dz^2.
  std::fill(b.z_hist[j].begin(), b.z_hist[j].end(), 0.0);
  cvm::real const z0 = b.z_max_initial;
  cvm::real const ratio    = std::sqrt(2.0 * b.z_max_dF_target / b.kT_phys);
  cvm::real const sigma_dz = z0 / ratio;
  cvm::real const var_dz   = sigma_dz * sigma_dz;
  b.dz_weight_long[j] = b.n_min;
  b.dz_sum_long[j]    = 0.0;
  b.dz_sq_long[j]     = var_dz * b.dz_weight_long[j];
  b.z_max_plus[j]  = z0;
  b.z_max_minus[j] = z0;
  b.contour_fail_streak[j]    = 0;
  b.flat_pmf_widen_counter[j] = 0;

  // Run widen_after consecutive flat strides; on the last one the
  // counter should fire and inflate the envelope by widen_factor.
  for (int i = 0; i < b.flat_pmf_widen_after; i++) {
    b.adapt_contour_bin(j);
  }
  int fails = 0;
  if (b.flat_pmf_widen_counter[j] != 1) {
    std::cerr << "widen counter expected 1, got " << b.flat_pmf_widen_counter[j] << "\n";
    fails++;
  }
  cvm::real const expected = std::min<cvm::real>(b.z_max_max,
                                                  z0 * b.flat_pmf_widen_factor);
  cvm::real const tol = 1e-6;
  if (!approx_eq(b.z_max_plus[j],  expected, tol)) {
    std::cerr << "widen plus expected " << expected << " got " << b.z_max_plus[j] << "\n";
    fails++;
  }
  if (!approx_eq(b.z_max_minus[j], expected, tol)) {
    std::cerr << "widen minus expected " << expected << " got " << b.z_max_minus[j] << "\n";
    fails++;
  }
  return fails;
}


int test_zfloor_relax(pathtube_test &b)
{
  size_t const j = 13;
  // Populate dz_*_long with a non-zero mean.
  b.dz_weight_long[j] = 100.0;
  b.dz_sum_long[j]    = 5.0;       // mean_dz = 0.05
  b.dz_sq_long[j]     = 1.0;
  b.n_samp[j]         = 250.0;
  std::fill(b.z_hist[j].begin(), b.z_hist[j].end(), 17.0);
  cvm::real const z_floor_pre = b.z_floor_bin[j];

  b.update_z_floor_bin(j);

  cvm::real const lam_expected = std::min<cvm::real>(
    1.0, static_cast<cvm::real>(b.adapt_stride) / b.z_floor_relax_time);
  cvm::real const mean_dz = 0.05;
  cvm::real const z_floor_expected = z_floor_pre + lam_expected * mean_dz;

  int fails = 0;
  if (!approx_eq(b.z_floor_bin[j], z_floor_expected, 1e-12))                  { std::cerr << "z_floor delta wrong\n"; fails++; }
  if (!approx_eq(b.dz_sum_long[j],    0.0, 1e-12))                            { std::cerr << "dz_sum_long not reset\n"; fails++; }
  if (!approx_eq(b.dz_sq_long[j],     0.0, 1e-12))                            { std::cerr << "dz_sq_long not reset\n"; fails++; }
  if (!approx_eq(b.dz_weight_long[j], 0.0, 1e-12))                            { std::cerr << "dz_weight_long not reset\n"; fails++; }
  for (size_t k = 0; k < b.n_z_hist_bins; k++) {
    if (!approx_eq(b.z_hist[j][k], 0.0, 1e-12))                               { std::cerr << "z_hist not reset\n"; fails++; break; }
  }
  if (!approx_eq(b.n_samp[j], 250.0, 1e-12))                                  { std::cerr << "n_samp clobbered\n"; fails++; }
  return fails;
}


int test_state_roundtrip(colvarmodule *cvmod)
{
  pathtube_test a(cvmod, "tube_a");
  pathtube_test b(cvmod, "tube_b");
  configure_default(a);
  configure_default(b);
  b.state_format_version = 2;

  // Populate a with arbitrary state.
  for (size_t j = 0; j < a.n_bins; j++) {
    a.z_max_plus[j]            = 0.1 + 0.001 * j;
    a.z_max_minus[j]           = 0.2 - 0.001 * j;
    a.z_max_plus_ref[j]        = 0.15 + 0.0005 * j;
    a.z_max_minus_ref[j]       = 0.15 - 0.0005 * j;
    a.z_floor_bin[j]           = 0.02 * j;
    a.z_floor_ref_bin[j]       = 0.01 * j;
    a.n_samp[j]                = 50.0 + j;
    a.dz_sum_long[j]           = 0.7 * j;
    a.dz_sq_long[j]            = 0.3 * j;
    a.dz_weight_long[j]        = 10.0 + j;
    a.dz_sq_window[j]          = 0.4 * j;
    a.dz_weight_window[j]      = 5.0 + j;
    a.contour_fail_streak[j]    = static_cast<int32_t>(j % 7);
    a.flat_pmf_widen_counter[j] = static_cast<int32_t>(j % 4);
    a.z_max_plus_avg[j]        = 0.16 + 0.0007 * j;
    a.z_max_minus_avg[j]       = 0.14 + 0.0009 * j;
    a.z_max_avg_weight[j]      = 100.0 * j;
    a.z_hist_lo[j]             = -0.75 + 0.01 * j;
    a.z_hist_bin_width[j]      = 0.01 + 0.0001 * j;
    for (size_t k = 0; k < a.n_z_hist_bins; k++) {
      a.z_hist[j][k] = 1.0 + 0.01 * (j + k);
    }
  }
  a.wall_hits_window  = 4242;
  a.total_hits_window = 9999;
  a.z_max_snapshots.assign(3, std::vector<cvm::real>(a.n_bins, 0.0));
  for (size_t k = 0; k < a.z_max_snapshots.size(); k++)
    for (size_t j = 0; j < a.n_bins; j++)
      a.z_max_snapshots[k][j] = 0.1 + 0.01 * k + 0.001 * j;

  cvm::memory_stream buf(1L << 24);
  if (!a.write_state_data(buf)) {
    std::cerr << "write_state_data returned bad memstream\n";
    return 1;
  }
  if (!b.read_state_data(buf)) {
    std::cerr << "read_state_data returned bad memstream; tellg="
              << buf.tellg() << " state=" << buf.rdstate() << "\n";
    return 1;
  }
  if (buf.tellg() != buf.length()) {
    std::cerr << "post-read tellg=" << buf.tellg() << " != length=" << buf.length() << "\n";
    return 1;
  }

  int fails = 0;
  for (size_t j = 0; j < a.n_bins; j++) {
    if (a.z_max_plus[j]            != b.z_max_plus[j])             { std::cerr << "z_max_plus mismatch j=" << j << "\n"; fails++; }
    if (a.z_max_minus[j]           != b.z_max_minus[j])            { std::cerr << "z_max_minus mismatch j=" << j << "\n"; fails++; }
    if (a.z_max_plus_ref[j]        != b.z_max_plus_ref[j])         { std::cerr << "z_max_plus_ref mismatch j=" << j << "\n"; fails++; }
    if (a.z_max_minus_ref[j]       != b.z_max_minus_ref[j])        { std::cerr << "z_max_minus_ref mismatch j=" << j << "\n"; fails++; }
    if (a.z_floor_bin[j]           != b.z_floor_bin[j])            { std::cerr << "z_floor_bin mismatch j=" << j << "\n"; fails++; }
    if (a.z_floor_ref_bin[j]       != b.z_floor_ref_bin[j])        { std::cerr << "z_floor_ref_bin mismatch j=" << j << "\n"; fails++; }
    if (a.n_samp[j]                != b.n_samp[j])                 { std::cerr << "n_samp mismatch j=" << j << "\n"; fails++; }
    if (a.dz_sum_long[j]           != b.dz_sum_long[j])            { std::cerr << "dz_sum_long mismatch j=" << j << "\n"; fails++; }
    if (a.dz_sq_long[j]            != b.dz_sq_long[j])             { std::cerr << "dz_sq_long mismatch j=" << j << "\n"; fails++; }
    if (a.dz_weight_long[j]        != b.dz_weight_long[j])         { std::cerr << "dz_weight_long mismatch j=" << j << "\n"; fails++; }
    if (a.dz_sq_window[j]          != b.dz_sq_window[j])           { std::cerr << "dz_sq_window mismatch j=" << j << "\n"; fails++; }
    if (a.dz_weight_window[j]      != b.dz_weight_window[j])       { std::cerr << "dz_weight_window mismatch j=" << j << "\n"; fails++; }
    if (a.contour_fail_streak[j]    != b.contour_fail_streak[j])   { std::cerr << "contour_fail_streak mismatch j=" << j << "\n"; fails++; }
    if (a.flat_pmf_widen_counter[j] != b.flat_pmf_widen_counter[j]){ std::cerr << "widen_counter mismatch j=" << j << "\n"; fails++; }
    if (a.z_max_plus_avg[j]        != b.z_max_plus_avg[j])         { std::cerr << "avg+ mismatch j=" << j << "\n"; fails++; }
    if (a.z_max_minus_avg[j]       != b.z_max_minus_avg[j])        { std::cerr << "avg- mismatch j=" << j << "\n"; fails++; }
    if (a.z_max_avg_weight[j]      != b.z_max_avg_weight[j])       { std::cerr << "avg_weight mismatch j=" << j << "\n"; fails++; }
    if (a.z_hist_lo[j]             != b.z_hist_lo[j])              { std::cerr << "z_hist_lo mismatch j=" << j << "\n"; fails++; }
    if (a.z_hist_bin_width[j]      != b.z_hist_bin_width[j])       { std::cerr << "z_hist_bin_width mismatch j=" << j << "\n"; fails++; }
    for (size_t k = 0; k < a.n_z_hist_bins; k++) {
      if (a.z_hist[j][k] != b.z_hist[j][k]) { std::cerr << "z_hist[" << j << "][" << k << "] mismatch\n"; fails++; break; }
    }
  }
  if (a.wall_hits_window  != b.wall_hits_window)  { std::cerr << "wall_hits mismatch\n"; fails++; }
  if (a.total_hits_window != b.total_hits_window) { std::cerr << "total_hits mismatch\n"; fails++; }
  if (a.z_max_snapshots != b.z_max_snapshots)      { std::cerr << "evaluation snapshots mismatch\n"; fails++; }
  return fails;
}


int test_text_state_geometry(colvarmodule *cvmod)
{
  pathtube_test a(cvmod, "tube_text_a");
  pathtube_test b(cvmod, "tube_text_b");
  configure_default(a);
  configure_default(b);
  b.state_format_version = 2;

  for (size_t j = 0; j < a.n_bins; j++) {
    a.z_hist_lo[j]        = -1.25 + 0.02 * j;
    a.z_hist_bin_width[j] = 0.015 + 0.0002 * j;
    a.dz_weight_long[j]   = 100.0 + j;
    a.dz_sum_long[j]      = 2.0 * j;
    a.dz_sq_long[j]       = 3.0 * j;
    for (size_t k = 0; k < a.n_z_hist_bins; k++) {
      a.z_hist[j][k] = 0.5 + 0.01 * j + 0.001 * k;
    }
  }
  a.z_max_snapshots.assign(2, std::vector<cvm::real>(a.n_bins, 0.25));

  std::stringstream state;
  a.write_state_data(state);
  b.read_state_data(state);

  int fails = 0;
  for (size_t j = 0; j < a.n_bins; j++) {
    if (a.z_hist_lo[j] != b.z_hist_lo[j]) {
      std::cerr << "text z_hist_lo mismatch j=" << j << "\n";
      fails++;
    }
    if (a.z_hist_bin_width[j] != b.z_hist_bin_width[j]) {
      std::cerr << "text z_hist_bin_width mismatch j=" << j << "\n";
      fails++;
    }
    for (size_t k = 0; k < a.n_z_hist_bins; k++) {
      if (a.z_hist[j][k] != b.z_hist[j][k]) {
        std::cerr << "text z_hist mismatch j=" << j << " k=" << k << "\n";
        fails++;
        break;
      }
    }
  }
  if (a.z_max_snapshots != b.z_max_snapshots) {
    std::cerr << "text evaluation snapshots mismatch\n";
    fails++;
  }
  return fails;
}


int test_diagnostic_outputs(colvarmodule *cvmod)
{
  pathtube_test b(cvmod, "tube_diag");
  configure_default(b);
  std::fill(b.n_samp.begin(), b.n_samp.end(), b.n_full);
  std::fill(b.dz_sq_window.begin(), b.dz_sq_window.end(), 4.0);
  std::fill(b.dz_weight_window.begin(), b.dz_weight_window.end(), 2.0);
  b.wall_hits_window = 2;
  b.total_hits_window = 10;
  b.output_history_file = "/tmp/pathtube_history_unit.dat";
  b.output_eval_file = "/tmp/pathtube_eval_unit.dat";

  std::vector<cvm::real> snap;
  int fails = 0;
  if (b.emit_history_row(&snap) != COLVARS_OK || snap.size() != b.n_bins) {
    std::cerr << "history output failed\n";
    fails++;
  }
  std::ifstream history(b.output_history_file);
  std::string history_text((std::istreambuf_iterator<char>(history)),
                           std::istreambuf_iterator<char>());
  if (history_text.find("mean_zMaxPlus") == std::string::npos) {
    std::cerr << "history output missing header/data\n";
    fails++;
  }

  for (size_t k = 0; k < 4; k++) {
    std::vector<cvm::real> row(b.n_bins, b.z_max_initial);
    for (size_t j = 0; j < b.n_bins; j++) row[j] += 1.0e-4 * k * j;
    b.z_max_snapshots.push_back(row);
  }
  if (b.emit_eval_row() != COLVARS_OK) {
    std::cerr << "evaluation output failed\n";
    fails++;
  }
  std::ifstream eval(b.output_eval_file);
  std::string eval_text((std::istreambuf_iterator<char>(eval)),
                        std::istreambuf_iterator<char>());
  if (eval_text.find("two_half_RMSE") == std::string::npos ||
      eval_text.find("eff_n_snap") == std::string::npos) {
    std::cerr << "evaluation output missing header/data\n";
    fails++;
  }
  return fails;
}

} // anonymous namespace


// zHistAutoRange: the per-bin dz window must follow the data ([mean +/- 6 sigma])
// and be fully decoupled from zMaxMax (the old coupling made bin width ~ zMaxMax).
int test_zhist_autorange(pathtube_test &b)
{
  int fails = 0;
  size_t const j = 3;
  cvm::real const Kf = 6.0;

  // Loose excursion cap: under the OLD coupling this forced bin width
  // ~ 3*zMaxMax/n = 3*300/60 = 15, blind to any tight dz distribution.
  b.z_max_max = 300.0;

  // (a) chignolin-like tight data: mean 0.5, sigma 0.2.
  {
    cvm::real const mean = 0.5, sd = 0.2, W = 1.0e4;
    b.dz_weight_long[j] = W;
    b.dz_sum_long[j]    = W * mean;
    b.dz_sq_long[j]     = W * (sd*sd + mean*mean);
    b.anchored = false;
    b.update_z_hist_range(j);
    cvm::real const exp_lo = mean - Kf*sd;
    cvm::real const exp_w  = (2.0*Kf*sd) / b.n_z_hist_bins;
    if (!approx_eq(b.z_hist_lo[j],        exp_lo, 1e-9)) { std::cerr << "autorange lo "    << b.z_hist_lo[j]        << " vs " << exp_lo << "\n"; fails++; }
    if (!approx_eq(b.z_hist_bin_width[j], exp_w,  1e-9)) { std::cerr << "autorange width " << b.z_hist_bin_width[j] << " vs " << exp_w  << "\n"; fails++; }
    if (b.z_hist_bin_width[j] > 0.1) { std::cerr << "autorange width still coupled to zMaxMax\n"; fails++; }  // sigma-scale ~0.04, not ~15
  }

  // (b) NANMA-like: data rides far from the floor (mean 100, sigma 5).
  //     Not anchored => window follows the data; dz=0 is OUTSIDE [70,130].
  {
    cvm::real const mean = 100.0, sd = 5.0, W = 1.0e4;
    b.dz_weight_long[j] = W;
    b.dz_sum_long[j]    = W * mean;
    b.dz_sq_long[j]     = W * (sd*sd + mean*mean);
    b.anchored = false;
    b.update_z_hist_range(j);
    if (b.z_bin_of(0.0, j) >= 0) { std::cerr << "autorange: dz=0 wrongly in-range when not anchored\n"; fails++; }
    if (b.z_bin_of(100.0, j) < 0) { std::cerr << "autorange: data mean not in-range\n"; fails++; }
  }

  // (c) anchored => dz=0 forced into the window.
  {
    b.anchored = true;
    b.update_z_hist_range(j);
    if (b.z_bin_of(0.0, j) < 0) { std::cerr << "autorange: dz=0 not in-range when anchored\n"; fails++; }
    b.anchored = false;
  }
  return fails;
}


// 2D PMF writer: fills two bins with Gaussians, writes the (s,z) map, reads it
// back and checks structure (rows/block, blank separators), the z = floor+dz
// mapping, and F_cond = 0 at each column's peak.
int test_2d_pmf_output(pathtube_test &b)
{
  int fails = 0;
  b.anchored = false;
  for (size_t j = 0; j < b.n_bins; j++) std::fill(b.z_hist[j].begin(), b.z_hist[j].end(), 0.0);
  b.z_floor_bin[5] = -1.50;  fill_gaussian_hist(b, 5, /*peak*/0.0,  0.04, 1000.0);
  b.z_floor_bin[8] = -1.45;  fill_gaussian_hist(b, 8, /*peak*/0.10, 0.04, 1000.0);

  b.output_2d_pmf_file = "/tmp/pathtube_2d_unit.dat";
  if (b.write_2d_pmf_file() != COLVARS_OK) { std::cerr << "write_2d_pmf_file returned error\n"; return ++fails; }

  std::ifstream in("/tmp/pathtube_2d_unit.dat");
  if (!in) { std::cerr << "2d pmf file not written\n"; return ++fails; }
  size_t data_rows = 0, blanks = 0, fcond_count = 0;
  cvm::real min_fcond = 1e9, max_neg = 0.0;
  std::string line;
  while (std::getline(in, line)) {
    if (line.empty()) { blanks++; continue; }
    if (line[0] == '#') continue;
    std::istringstream ls(line);
    cvm::real s, z, dz, w; std::string fcond;
    if (!(ls >> s >> z >> dz >> w >> fcond)) continue;
    data_rows++;
    // z = floor + dz must hold for the bins we filled (5: floor -1.5).
    if (std::fabs(s - b.bin_center(5)) < 1e-6 && !approx_eq(z, -1.50 + dz, 1e-5)) {
      std::cerr << "2d z != floor+dz at s-bin 5\n"; fails++;
    }
    if (fcond != "nan") {
      cvm::real const f = std::stod(fcond);
      min_fcond = std::min(min_fcond, f);
      max_neg   = std::min(max_neg, f);     // F_cond is referenced to the peak => >= 0
      fcond_count++;
    }
  }
  if (data_rows != b.n_bins * b.n_z_hist_bins) { std::cerr << "2d rows " << data_rows << " != " << b.n_bins*b.n_z_hist_bins << "\n"; fails++; }
  if (blanks != b.n_bins)                       { std::cerr << "2d blank separators " << blanks << " != " << b.n_bins << "\n"; fails++; }
  if (fcond_count == 0)                         { std::cerr << "2d no F_cond rows\n"; fails++; }
  if (std::fabs(min_fcond) > 1e-6)              { std::cerr << "2d min F_cond " << min_fcond << " != 0 (peak ref)\n"; fails++; }
  if (max_neg < -1e-6)                          { std::cerr << "2d F_cond went negative " << max_neg << "\n"; fails++; }
  b.output_2d_pmf_file.clear();
  return fails;
}


int test_jacobian_shift_anchored(pathtube_test &b)
{
  // Anchored: the Jacobian reference is the anchor bin's reference
  // (jac_dz_ref), independent of where the histogram peak sits.
  int fails = 0;
  size_t const j = 9;
  std::fill(b.z_hist[j].begin(), b.z_hist[j].end(), 0.0);
  b.z_hist[j][40] = 1.0;                                   // far-off peak
  cvm::real const jac_dz_ref = 0.25 * b.z_hist_bin_width[j];
  b.jacobian_dim = 2;
  b.jacobian_factor = (3.0 - b.jacobian_dim) / 2.0;
  b.anchored = true;
  cvm::real const dz_test = 0.05;
  cvm::real const dz_abs  = std::max(std::fabs(dz_test), jac_dz_ref);
  cvm::real const expected = 0.5 * b.kT_phys * std::log(dz_abs / jac_dz_ref);
  if (!approx_eq(b.jacobian_shift(j, dz_test), expected, 1e-12)) { std::cerr << "anchored jac ref mismatch\n"; fails++; }
  // At the anchor reference distance the shift is zero.
  if (!approx_eq(b.jacobian_shift(j, jac_dz_ref), 0.0, 1e-12))   { std::cerr << "anchored jac ref not zero\n"; fails++; }
  b.anchored = false;
  b.jacobian_dim = 0;
  b.jacobian_factor = (3.0 - b.jacobian_dim) / 2.0;
  return fails;
}

int test_refill_gate(pathtube_test &b)
{
  // A column whose binned histogram holds less than minSamples of weight
  // (e.g. just zeroed by a re-range) must not adapt its wall.
  int fails = 0;
  size_t const j = 5;
  std::fill(b.z_hist[j].begin(), b.z_hist[j].end(), 0.0);
  b.z_hist[j][30] = 0.5 * b.n_min;                         // sparse: below minSamples
  if (b.hist_refilling.size() < b.n_bins) b.hist_refilling.assign(b.n_bins, 0);
  b.hist_refilling[j] = 1;                                 // zeroed by a re-range
  b.dz_weight_long[j] = 10.0 * b.n_min;                    // moments say "enough data"
  cvm::real const before = 1.234;
  b.z_max_plus[j] = before;
  b.adapt_contour_bin(j);
  if (!approx_eq(b.z_max_plus[j], before, 1e-15)) { std::cerr << "refill gate did not hold the wall\n"; fails++; }
  // Once refilled past minSamples the column adapts again.
  b.z_hist[j][30] = 2.0 * b.n_min;
  b.adapt_contour_bin(j);
  if (approx_eq(b.z_max_plus[j], before, 1e-15)) { std::cerr << "refilled column did not adapt\n"; fails++; }
  if (b.hist_refilling[j]) { std::cerr << "refill flag not cleared\n"; fails++; }
  return fails;
}

int test_rebin_conserves(pathtube_test &b)
{
  // Overlap re-binning: total weight conserved and the mean preserved to
  // within a fraction of a bin when the window is re-sized.
  int fails = 0;
  size_t const j = 3;
  bool const saved_auto = b.z_hist_auto_range; b.z_hist_auto_range = true;
  // Fill a Gaussian into the current window.
  cvm::real const w0 = b.z_hist_bin_width[j], lo0 = b.z_hist_lo[j];
  std::fill(b.z_hist[j].begin(), b.z_hist[j].end(), 0.0);
  cvm::real sum0 = 0.0, m0 = 0.0;
  for (size_t k = 0; k < b.n_z_hist_bins; k++) {
    cvm::real const dz = b.z_bin_center(k, j);
    cvm::real const h = 100.0 * std::exp(-0.5 * dz * dz / (0.05 * 0.05));
    b.z_hist[j][k] = h; sum0 += h; m0 += h * dz;
  }
  m0 /= sum0;
  // Moments implying a window ~3x narrower than the current one -> re-range.
  cvm::real const W = 10.0 * b.n_min;
  cvm::real const half_new = 0.5 * b.n_z_hist_bins * w0 / 3.0;
  cvm::real const sd = half_new / 6.0;            // K = 6 for jacobian_dim 0
  b.dz_weight_long[j] = W; b.dz_sum_long[j] = 0.0; b.dz_sq_long[j] = W * sd * sd;
  b.update_z_hist_range(j);
  if (approx_eq(b.z_hist_bin_width[j], w0, 1e-12)) { std::cerr << "rebin: window did not change\n"; fails++; }
  cvm::real sum1 = 0.0, m1 = 0.0, inwin = 0.0;
  for (size_t k = 0; k < b.n_z_hist_bins; k++) { sum1 += b.z_hist[j][k]; m1 += b.z_hist[j][k] * b.z_bin_center(k, j); }
  m1 /= (sum1 > 0 ? sum1 : 1.0);
  // Weight that lay inside the new window before re-binning.
  cvm::real const nlo = b.z_hist_lo[j], nhi = nlo + b.n_z_hist_bins * b.z_hist_bin_width[j];
  for (size_t k = 0; k < b.n_z_hist_bins; k++) {
    cvm::real const dz = lo0 + (k + 0.5) * w0;
    if (dz >= nlo && dz < nhi) inwin += 100.0 * std::exp(-0.5 * dz * dz / (0.05 * 0.05));
  }
  if (!approx_eq(sum1, inwin, 0.02 * inwin)) { std::cerr << "rebin: weight not conserved " << sum1 << " vs " << inwin << "\n"; fails++; }
  if (!approx_eq(m1, m0, w0))                { std::cerr << "rebin: mean moved " << m1 << " vs " << m0 << "\n"; fails++; }
  b.z_hist_auto_range = saved_auto;
  return fails;
}

int test_anchored_band(pathtube_test &b)
{
  // Off-path well: density peaks at dz = +0.20 (far from the anchor at 0),
  // so F_hat DROPS from the anchor outward. Band: wall where F_hat(dz)-F_hat(0)
  // = -dF (descending side, close in). Legacy one-sided: wall on the far rise.
  int fails = 0;
  size_t const j = 8;
  cvm::real const peak = 0.20, sig = 0.05;
  for (size_t k = 0; k < b.n_z_hist_bins; k++) {
    cvm::real const dz = b.z_bin_center(k, j);
    cvm::real const arg = (dz - peak) / sig;
    b.z_hist[j][k] = 1000.0 * std::exp(-0.5 * arg * arg) + 1e-3;
  }
  b.jacobian_dim = 0; b.jacobian_factor = (3.0 - b.jacobian_dim) / 2.0;
  b.anchored = true;
  cvm::real z_band = 0.0, z_legacy = 0.0;
  b.anchored_band = true;  bool const ok_b = b.find_contour_side(b.z_hist[j], 1.0 / b.kT_phys, +1, j, z_band);
  b.anchored_band = false; bool const ok_l = b.find_contour_side(b.z_hist[j], 1.0 / b.kT_phys, +1, j, z_legacy);
  if (!ok_b || !ok_l) { std::cerr << "anchored band: contour not found\n"; fails++; }
  // F(dz)-F(0) = (kT/2 sig^2)((dz-peak)^2 - peak^2); band crossing at -dF:
  // (dz-peak)^2 = peak^2 - 2 dF sig^2/kT, descending branch dz < peak.
  cvm::real const q = peak * peak - 2.0 * b.z_max_dF_target * sig * sig / b.kT_phys;
  cvm::real const expect_band = peak - std::sqrt(q);
  cvm::real const tol = 1.5 * b.z_hist_bin_width[j];
  if (ok_b && !approx_eq(z_band, expect_band, tol)) { std::cerr << "band crossing " << z_band << " vs " << expect_band << "\n"; fails++; }
  if (ok_l && !(z_legacy > peak))                  { std::cerr << "legacy crossing not beyond the peak: " << z_legacy << "\n"; fails++; }
  b.anchored = false; b.anchored_band = true;
  return fails;
}

int test_anchor_tie_guard_jacobian(pathtube_test &b)
{
  // dz = 0 exactly on a bin edge (symmetric window), radial data (dz >= 0
  // only): (a) the anchor must resolve to the populated [0, w] bin, not the
  // dead [-w, 0] bin; (b) an empty anchor bin falls back to the peak walk;
  // (c) with a Jacobian correction the crossing is measured from
  // F_hat(anchor) = 0.
  int fails = 0;
  size_t const j = 9;
  cvm::real const w = 0.005;
  b.z_hist_bin_width[j] = w;
  b.z_hist_lo[j] = -0.5 * w * static_cast<cvm::real>(b.n_z_hist_bins);  // edge at 0
  cvm::real const kT = b.kT_phys;
  cvm::real const L  = 0.05;                       // exp decay length in dz
  auto fill = [&](bool jac_like) {
    for (size_t k = 0; k < b.n_z_hist_bins; k++) {
      cvm::real const dz = b.z_bin_center(k, j);
      if (dz < 0.0) { b.z_hist[j][k] = 0.0; continue; }
      cvm::real h = 1000.0 * std::exp(-dz / L);
      if (jac_like) h *= std::sqrt(dz / (0.25 * w)); // d_perp = 3 volume element
      b.z_hist[j][k] = h;
    }
  };
  cvm::real const dz_a = 0.5 * w;                  // centre of the [0, w] bin
  cvm::real const tol  = 1.5 * w;
  cvm::real z_plus = 0.0;

  // (a) tie-break: anchored band on a raw exponential, no Jacobian.
  b.anchored = true; b.anchored_band = true; b.jacobian_dim = 0;
  fill(false);
  bool ok = b.find_contour_side(b.z_hist[j], 1.0 / kT, +1, j, z_plus);
  cvm::real const expected = dz_a + L * b.z_max_dF_target / kT;
  if (!ok) { std::cerr << "anchor tie: contour not found\n"; fails++; }
  else if (!approx_eq(z_plus, expected, tol)) {
    std::cerr << "anchor tie: +crossing " << z_plus << " vs " << expected << " (collapsed?)\n"; fails++;
  }

  // (b) guard: empty anchor bin -> legacy peak walk (same answer as unanchored).
  fill(false);
  size_t const k0 = static_cast<size_t>(std::floor((0.0 - b.z_hist_lo[j]) / w + 1.0e-6));
  b.z_hist[j][k0] = 1.0e-9;
  cvm::real z_guard = 0.0, z_legacy = 0.0;
  bool const okg = b.find_contour_side(b.z_hist[j], 1.0 / kT, +1, j, z_guard);
  b.anchored = false;
  bool const okl = b.find_contour_side(b.z_hist[j], 1.0 / kT, +1, j, z_legacy);
  b.anchored = true;
  if (!okg || !okl) { std::cerr << "anchor guard: contour not found\n"; fails++; }
  else if (!approx_eq(z_guard, z_legacy, 1.0e-9)) {
    std::cerr << "anchor guard: " << z_guard << " vs legacy " << z_legacy << "\n"; fails++;
  }

  // (c) Jacobian referenced at the anchor: H ~ sqrt(dz) * exp(-dz/L),
  // jacobianDim 4 (squared metric, factor -1/2) => corrected F_hat is
  // exactly kT*(dz - dz_a)/L, same crossing as (a).
  b.jacobian_dim = 4; b.jacobian_squared_metric = true;
  b.jacobian_factor = (3.0 - static_cast<cvm::real>(b.jacobian_dim)) / 2.0;
  fill(true);
  ok = b.find_contour_side(b.z_hist[j], 1.0 / kT, +1, j, z_plus);
  if (!ok) { std::cerr << "anchor jacobian: contour not found\n"; fails++; }
  else if (!approx_eq(z_plus, expected, tol)) {
    std::cerr << "anchor jacobian: +crossing " << z_plus << " vs " << expected << "\n"; fails++;
  }
  b.jacobian_dim = 0; b.jacobian_factor = 1.5; b.anchored = false;
  return fails;
}

int test_anchor_bin_integral_dperp1(pathtube_test &b)
{
  // d_perp = 1 (jacobianDim 2, squared metric, factor +1/2): the density in
  // dz ~ eps^2 is dz^{-1/2} exp(-dz/L). Fill the histogram with BIN-INTEGRATED
  // counts (as a real histogram is): int_0^z t^{-1/2} e^{-t/L} dt =
  // sqrt(pi L) erf(sqrt(z/L)). The corrected F_hat is kT dz/L, so the band
  // must cross dF* at dz = L dF*/kT measured from the true path level.
  // Referencing the anchor Jacobian at the bin centre instead puts the
  // crossing at L (dF* - kT/2 ln 2)/kT (27 Aug 2026 defect).
  int fails = 0;
  size_t const j = 9;
  cvm::real const w = 0.005;
  b.z_hist_bin_width[j] = w;
  b.z_hist_lo[j] = -0.5 * w * static_cast<cvm::real>(b.n_z_hist_bins);  // edge at 0
  cvm::real const kT = b.kT_phys;
  cvm::real const L  = 0.05;
  auto cum = [&](cvm::real z) { return std::sqrt(M_PI * L) * std::erf(std::sqrt(z / L)); };
  for (size_t k = 0; k < b.n_z_hist_bins; k++) {
    cvm::real const lo = b.z_hist_lo[j] + static_cast<cvm::real>(k) * w;
    cvm::real const hi = lo + w;
    if (hi <= 0.0) { b.z_hist[j][k] = 0.0; continue; }
    b.z_hist[j][k] = 1.0e4 * (cum(hi) - cum(std::max(lo, 0.0)));
  }
  b.anchored = true; b.anchored_band = true;
  b.jacobian_dim = 2; b.jacobian_squared_metric = true;
  b.jacobian_factor = (3.0 - static_cast<cvm::real>(b.jacobian_dim)) / 2.0;
  cvm::real z_plus = 0.0;
  bool const ok = b.find_contour_side(b.z_hist[j], 1.0 / kT, +1, j, z_plus);
  cvm::real const expected = L * b.z_max_dF_target / kT;
  cvm::real const wrong    = L * (b.z_max_dF_target - 0.5 * kT * std::log(2.0)) / kT;
  if (!ok) { std::cerr << "anchor bin integral: contour not found\n"; fails++; }
  else if (!approx_eq(z_plus, expected, 1.5 * w)) {
    std::cerr << "anchor bin integral: +crossing " << z_plus << " vs " << expected
              << " (centre-referenced value would be " << wrong << ")\n"; fails++;
  }
  b.jacobian_dim = 0; b.jacobian_factor = 1.5; b.anchored = false; b.anchored_band = false;
  return fails;
}

int main(int /*argc*/, char const * /*argv*/[])
{
  // Spin up cvmodule via proxy_stub so cvmodule->error / log don't crash.
  colvarproxy_stub *proxy = new colvarproxy_stub();
  colvarmodule *cvmodule  = proxy->cvmodule;

  pathtube_test b(cvmodule, "tube_unit");
  configure_default(b);

  int fails = 0;
  fails += test_bin_roundtrip(b);                  std::cout << "bin_roundtrip:      " << (fails ? "FAIL" : "ok") << "\n"; int prev = fails;
  fails += test_ramp(b);                           std::cout << "ramp:               " << (fails > prev ? "FAIL" : "ok") << "\n"; prev = fails;
  fails += test_find_contour_vanilla(b);           std::cout << "find_contour_vanilla: " << (fails > prev ? "FAIL" : "ok") << "\n"; prev = fails;
  fails += test_find_contour_anchored(b);          std::cout << "find_contour_anchored:" << (fails > prev ? "FAIL" : "ok") << "\n"; prev = fails;
  fails += test_jacobian_shift(b);                 std::cout << "jacobian_shift:     " << (fails > prev ? "FAIL" : "ok") << "\n"; prev = fails;
  fails += test_jacobian_shift_anchored(b);        std::cout << "jacobian_anchored:  " << (fails > prev ? "FAIL" : "ok") << "\n"; prev = fails;
  fails += test_refill_gate(b);                    std::cout << "refill_gate:        " << (fails > prev ? "FAIL" : "ok") << "\n"; prev = fails;
  fails += test_rebin_conserves(b);                std::cout << "rebin_conserves:    " << (fails > prev ? "FAIL" : "ok") << "\n"; prev = fails;
  fails += test_anchored_band(b);                  std::cout << "anchored_band:      " << (fails > prev ? "FAIL" : "ok") << "\n"; prev = fails;
  fails += test_anchor_tie_guard_jacobian(b);      std::cout << "anchor_tie_guard_jac:" << (fails > prev ? "FAIL" : "ok") << "\n"; prev = fails;
  fails += test_anchor_bin_integral_dperp1(b);     std::cout << "anchor_bin_integral: " << (fails > prev ? "FAIL" : "ok") << "\n"; prev = fails;
  fails += test_fallback_formula(b);               std::cout << "fallback_formula:   " << (fails > prev ? "FAIL" : "ok") << "\n"; prev = fails;
  fails += test_widen_detector(b);                 std::cout << "widen_detector:     " << (fails > prev ? "FAIL" : "ok") << "\n"; prev = fails;
  fails += test_zfloor_relax(b);                   std::cout << "zfloor_relax:       " << (fails > prev ? "FAIL" : "ok") << "\n"; prev = fails;
  fails += test_zhist_autorange(b);                std::cout << "zhist_autorange:    " << (fails > prev ? "FAIL" : "ok") << "\n"; prev = fails;
  fails += test_2d_pmf_output(b);                  std::cout << "2d_pmf_output:      " << (fails > prev ? "FAIL" : "ok") << "\n"; prev = fails;
  fails += test_state_roundtrip(cvmodule);         std::cout << "state_roundtrip:    " << (fails > prev ? "FAIL" : "ok") << "\n";
  prev = fails;
  fails += test_text_state_geometry(cvmodule);     std::cout << "text_state_geometry:" << (fails > prev ? "FAIL" : "ok") << "\n";
  prev = fails;
  fails += test_diagnostic_outputs(cvmodule);      std::cout << "diagnostic_outputs: " << (fails > prev ? "FAIL" : "ok") << "\n";

  // proxy intentionally not deleted — leaking on test exit avoids the
  // colvarbias destructor chain trying to reference a partly-torn-down
  // cvmodule. The OS reclaims the memory.
  std::cout << "\nTOTAL FAILS: " << fails << "\n";
  return fails;
}
