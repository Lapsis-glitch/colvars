// -*- c++ -*-

// This file is part of the Collective Variables module (Colvars).
// The original version of Colvars and its updates are located at:
// https://github.com/Colvars/colvars
// Please update all Colvars source files before making any changes.
// If you wish to distribute your changes, please submit them to the
// Colvars repository at GitHub.

// Path-tube bias. See colvarbias_pathtube.h for an overview of the two
// modes (prescribed / adaptive) and the two adaptation methods
// (contour / xl). Algorithm of record is the Python reference at
//   wtm_eabf/bias/pathtube.py
// and the spec at
//   notes/colvars_implementation_spec.md
//
// PHASE 1 (this file): class skeleton. All non-trivial methods are
// stubs returning success / empty streams. Subsequent phases fill in:
//   P2: init()  + profile loaders + path-file z_floor seed
//   P3: update() shared per-step machinery
//   P4: contour adaptation
//   P5: XL adaptation
//   P6: NEW features (jacobianDim, anchored, freezeTube, flatPmf*)
//   P7: traj + profile output
//   P8: state I/O

#include <ostream>
#include <istream>

#include "colvarbias_pathtube.h"
#include "colvarmodule.h"
#include "colvars_memstream.h"


colvarbias_pathtube::colvarbias_pathtube(colvarmodule *cvmodule_in,
                                         char const *key)
  : colvarbias(cvmodule_in, key)
{
}


colvarbias_pathtube::~colvarbias_pathtube() = default;


// ---------------- init ----------------

int colvarbias_pathtube::init(std::string const &conf)
{
  int const error_code = colvarbias::init(conf);
  if (error_code != COLVARS_OK) return error_code;

  // PHASE 2 fills this in. For now, just accept the keyword block so
  // the bias parses cleanly and the registration plumbing can be
  // exercised end-to-end.
  return COLVARS_OK;
}


// ---------------- update ----------------

int colvarbias_pathtube::update()
{
  // PHASE 3 will compute kernel weights, walls, histogram, forces.
  // The base class default is fine for a no-op bias: bias_energy = 0,
  // colvar_forces left at their zero-initialized state.
  return COLVARS_OK;
}


// ---------------- output ----------------

int colvarbias_pathtube::write_output_files()
{
  return COLVARS_OK;
}


std::ostream &colvarbias_pathtube::write_traj_label(std::ostream &os)
{
  return os;
}


std::ostream &colvarbias_pathtube::write_traj(std::ostream &os)
{
  return os;
}


// ---------------- state I/O ----------------

std::string const colvarbias_pathtube::get_state_params() const
{
  return std::string();
}


int colvarbias_pathtube::set_state_params(std::string const &conf)
{
  // Silence unused-parameter warning until P8 implements the body.
  (void)conf;
  return COLVARS_OK;
}


template <typename OST>
OST &colvarbias_pathtube::write_state_data_template_(OST &os)
{
  return os;
}


template <typename IST>
IST &colvarbias_pathtube::read_state_data_template_(IST &is)
{
  return is;
}


std::ostream &colvarbias_pathtube::write_state_data(std::ostream &os)
{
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
  (void)Nj;
  return 0.0;
}


bool colvarbias_pathtube::find_contour_side(std::vector<cvm::real> const &H,
                                            cvm::real beta,
                                            int side,
                                            size_t j,
                                            cvm::real &z_contour) const
{
  (void)H; (void)beta; (void)side; (void)j;
  z_contour = 0.0;
  return false;
}


cvm::real colvarbias_pathtube::jacobian_shift(size_t j, cvm::real dz_val) const
{
  (void)j; (void)dz_val;
  return 0.0;
}


void colvarbias_pathtube::adapt_contour_bin(size_t j) { (void)j; }


void colvarbias_pathtube::compute_xl_fe_force(size_t j,
                                              cvm::real &F_plus_fe,
                                              cvm::real &F_minus_fe)
{
  (void)j;
  F_plus_fe  = 0.0;
  F_minus_fe = 0.0;
}


void colvarbias_pathtube::update_z_floor_bin(size_t j) { (void)j; }


int colvarbias_pathtube::write_profile_file() { return COLVARS_OK; }


int colvarbias_pathtube::load_two_col_profile(std::string const &fname,
                                              std::string const &label,
                                              std::vector<cvm::real> &per_bin,
                                              bool require_positive)
{
  (void)fname; (void)label; (void)per_bin; (void)require_positive;
  return cvmodule->error("Error: pathtube profile loader not implemented "
                         "(stub; phase 2).\n", COLVARS_NOT_IMPLEMENTED);
}


int colvarbias_pathtube::load_three_col_profile(std::string const &fname,
                                                std::string const &label,
                                                std::vector<cvm::real> &per_bin_plus,
                                                std::vector<cvm::real> &per_bin_minus)
{
  (void)fname; (void)label; (void)per_bin_plus; (void)per_bin_minus;
  return cvmodule->error("Error: pathtube profile loader not implemented "
                         "(stub; phase 2).\n", COLVARS_NOT_IMPLEMENTED);
}


int colvarbias_pathtube::init_z_floor_from_path_file(std::string const &fname)
{
  (void)fname;
  return cvmodule->error("Error: pathtube path-file z_floor seed not "
                         "implemented (stub; phase 2).\n",
                         COLVARS_NOT_IMPLEMENTED);
}


int colvarbias_pathtube::emit_history_row(std::vector<cvm::real> *snap)
{
  (void)snap;
  return COLVARS_OK;
}


int colvarbias_pathtube::emit_eval_row() { return COLVARS_OK; }
