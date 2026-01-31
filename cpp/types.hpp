//!
//! Types for MC simulation (C++ port of mod_types.f90).
//! Author : Veselin Kolev <vesso.kolev@gmail.com>
//! License: GPLv2
//!
//! Param: simulation parameters and box/electrode/membrane data (Fortran: param_t).
//! HistBin: one bin of the charge histogram (Fortran: hist_t element).
//!

#ifndef TYPES_HPP
#define TYPES_HPP

#include <array>
#include <string>

//! Simulation parameters and derived quantities (Fortran: type(param_t)).
struct Param {
  std::string hdf5_file;
  std::string hdf5_out_file;
  int num_steps{0};
  int num_atoms{0};
  int num_ions{0};
  int num_pros{0};
  int num_bins{0};
  int freq{0};
  std::array<float, 3> params_float{};
  std::array<float, 3> box{};
  std::array<float, 3> box_h{};
  float el_area{0.f};
  std::array<float, 2> charge_on_el{};
  std::array<float, 4> z_limits{};
  float z_scale{0.f}, z_scale_ni{0.f}, z_scale_m{0.f}, z_scale_l{0.f}, z_scale_r{0.f};
  float eps{0.f}, eps0{0.f}, eps_decr{0.f};
  float hist_s{0.f};
  float f{0.f}, R{0.f}, T{0.f}, R_T_div_f{0.f};
  std::array<float, 2> total_crg{};
  std::array<float, 2> crg_reduction{};
  float m_4_div_L{0.f};
  bool is_open{false};
};

//! One bin of the charge histogram (Fortran: hist_t element: z, amount, freq).
struct HistBin {
  double z{0.};
  double amount{0.};
  long long freq{0};
};

//! Pi * 2 (Fortran: pix2).
inline constexpr float PIX2 = 6.283185307179586232f;

#endif
