//!
//! Energy routines (C++ port of mod_energy.f90).
//! Author : Veselin Kolev <vesso.kolev@gmail.com>
//! License: GPLv2
//!
//! Computes ion-ion, ion-protein, and ion-electrode pair energies (Coulomb + LJ).
//! Long-range part from eqs. 1, 4, 5, 7; ion-electrode from eq. 11 (DOI 10.1063/1.477342).
//!

#ifndef ENERGY_HPP
#define ENERGY_HPP

#include "types.hpp"
#include <array>
#include <vector>

//! Computes the components of the distance vector with PBC in x and y only (Fortran: dist_components).
std::array<float, 3> dist_components(const Param& param,
  const float* pos_i, const float* pos_j);

//! Long-range pair contribution (Fortran: e_lr_one; eqs. 1, 4, 5, 7 from DOI 10.1063/1.477342).
float e_lr_one(const Param& param, float Q, float z, float L);

//! Ion-electrode energy (Fortran: get_ion_el_e; eq. 11 from DOI 10.1063/1.477342).
float get_ion_el_e(const Param& param, const float* pos_i, float charge_i);

//! Pair energy: Coulomb (short-range + long-range) and LJ (Fortran: get_pair_e).
//! res = (short_range, long_range, lj); col = collision flag.
void get_pair_e(const Param& param,
  const float* pos_i, const float* pos_j,
  float lj_e_i, float lj_e_j, float lj_s_i, float lj_s_j,
  float charge_i, float charge_j, bool in_mem,
  float res[3], bool& col);

//! Total ion-ion energy over all ion pairs (Fortran: get_ii_e_tot).
void get_ii_e_tot(const Param& param,
  const std::vector<std::array<float,3>>& coord,
  const std::vector<int>& ion_serial,
  const std::vector<float>& lj_e, const std::vector<float>& lj_s,
  const std::vector<int>& lj_assigned, const std::vector<float>& unique_charge,
  const std::vector<int>& charge, float res[3], int& num_col);

//! Total ion-protein energy over all ion-protein pairs (Fortran: get_ip_e_tot).
void get_ip_e_tot(const Param& param, const std::vector<int>& pos,
  const std::vector<std::array<float,3>>& coord,
  const std::vector<int>& ion_serial, const std::vector<int>& pro_serial,
  const std::vector<float>& lj_e, const std::vector<float>& lj_s,
  const std::vector<int>& lj_assigned, const std::vector<float>& unique_charge,
  const std::vector<int>& charge, float res[3], int& num_col);

//! Ion-ion energy for one ion k; single loop over other ions, O(N) (Fortran: get_ii_e_one).
void get_ii_e_one(const Param& param,
  const std::vector<std::array<float,3>>& coord, int k,
  const std::vector<int>& ion_serial,
  const std::vector<float>& lj_e, const std::vector<float>& lj_s,
  const std::vector<int>& lj_assigned, const std::vector<float>& unique_charge,
  const std::vector<int>& charge, float res[3], int& num_col);

//! Ion-protein energy for one ion i (Fortran: get_ip_e_one).
void get_ip_e_one(const Param& param, const std::vector<int>& pos,
  const std::vector<std::array<float,3>>& coord, int i,
  const std::vector<int>& ion_serial, const std::vector<int>& pro_serial,
  const std::vector<float>& lj_e, const std::vector<float>& lj_s,
  const std::vector<int>& lj_assigned, const std::vector<float>& unique_charge,
  const std::vector<int>& charge, float res[3], int& num_col);

//! Total ion-electrode energy summed over all ions (Fortran: get_iw_e_tot).
float get_iw_e_tot(const Param& param,
  const std::vector<std::array<float,3>>& coord,
  const std::vector<int>& ion_serial, const std::vector<float>& unique_charge,
  const std::vector<int>& charge);

#endif
