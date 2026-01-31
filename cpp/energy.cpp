//!
//! Energy routines implementation (C++ port of mod_energy.f90).
//! Author : Veselin Kolev <vesso.kolev@gmail.com>
//! License: GPLv2
//!

#include "energy.hpp"
#include <cmath>
#include <omp.h>

// -----------------------------------------------------------------------------
// dist_components: components of the distance vector with PBC in x and y.
// -----------------------------------------------------------------------------
std::array<float, 3> dist_components(const Param& param,
  const float* pos_i, const float* pos_j) {
  std::array<float, 3> delta;
  for (int i = 0; i < 3; ++i) delta[i] = std::fabs(pos_i[i] - pos_j[i]);
  for (int i = 0; i < 2; ++i)
    if (delta[i] >= param.box_h[i]) delta[i] = param.box[i] - delta[i];
  return delta;
}

// -----------------------------------------------------------------------------
// e_lr_one: long-range pair contribution (eqs. 1, 4, 5, 7 from DOI 10.1063/1.477342).
// -----------------------------------------------------------------------------
float e_lr_one(const Param& param, float Q, float z, float L) {
  float z_div_L_sqr = (z / L) * (z / L);
  float r1 = std::sqrt(0.50f + z_div_L_sqr);
  float r2 = std::sqrt(0.25f + z_div_L_sqr);
  float gamma_ = param.m_4_div_L * z;
  return -Q * (4.f * std::log((0.5f + r1) / r2) + gamma_ * std::atan(gamma_ * r1));
}

float get_ion_el_e(const Param& param, const float* pos_i, float charge_i) {
  float z = std::fabs(pos_i[2]);
  return charge_i * (param.charge_on_el[0] * z + param.charge_on_el[1] * (param.box[2] - z));
}

void get_pair_e(const Param& param,
  const float* pos_i, const float* pos_j,
  float lj_e_i, float lj_e_j, float lj_s_i, float lj_s_j,
  float charge_i, float charge_j, bool in_mem,
  float res[3], bool& col) {
  col = false;
  res[0] = res[1] = res[2] = 0.f;
  std::array<float, 3> delta = dist_components(param, pos_i, pos_j);
  float d = delta[0]*delta[0] + delta[1]*delta[1] + delta[2]*delta[2];

  if (d <= param.params_float[1]) { col = true; return; }

  if (d < param.params_float[2]) {
    float d_s = lj_s_i + lj_s_j;
    float d_e = lj_e_i * lj_e_j;
    float d_d = d_s * d_s * d_s * d_s * d_s * d_s;
    d_d /= (d * d * d);
    res[2] = d_e * (d_d * d_d - d_d);
  }

  float d_d = charge_i * charge_j;
  d = std::sqrt(d);
  if (in_mem && d_d != 0.f) {
    float d_e = d * param.eps_decr;
    float d_s = (d_e > 8.f) ? (1.f + param.eps0) : (1.f + param.eps0 * (1.f - std::exp(-d_e)));
    d_d *= param.eps / d_s;
  }
  if (d_d != 0.f) {
    res[0] = d_d / d;
    res[1] = e_lr_one(param, d_d, delta[2], param.box[0]);
  }
}

void get_ii_e_tot(const Param& param,
  const std::vector<std::array<float,3>>& coord,
  const std::vector<int>& ion_serial, const std::vector<float>& lj_e,
  const std::vector<float>& lj_s, const std::vector<int>& lj_assigned,
  const std::vector<float>& unique_charge, const std::vector<int>& charge,
  float res[3], int& num_col) {
  float sum0 = 0.f, sum1 = 0.f, sum2 = 0.f;
  int ncol = 0;
  const size_t n = ion_serial.size();
#pragma omp parallel for reduction(+:sum0,sum1,sum2,ncol) schedule(dynamic)
  for (size_t i = 0; i < n; ++i) {
    for (size_t j = i + 1; j < n; ++j) {
      int p = ion_serial[i], q = ion_serial[j];
      bool col = false;
      float tmp[3];
      get_pair_e(param, coord[p-1].data(), coord[q-1].data(),
                 lj_e[lj_assigned[p-1]], lj_e[lj_assigned[q-1]],
                 lj_s[lj_assigned[p-1]], lj_s[lj_assigned[q-1]],
                 unique_charge[charge[p-1]-1], unique_charge[charge[q-1]-1],
                 false, tmp, col);
      if (col) ++ncol;
      sum0 += tmp[0]; sum1 += tmp[1]; sum2 += tmp[2];
    }
  }
  res[0] = sum0; res[1] = sum1 / param.box[0]; res[2] = sum2;
  num_col = ncol;
}

void get_ip_e_tot(const Param& param, const std::vector<int>& pos_vec,
  const std::vector<std::array<float,3>>& coord,
  const std::vector<int>& ion_serial, const std::vector<int>& pro_serial,
  const std::vector<float>& lj_e, const std::vector<float>& lj_s,
  const std::vector<int>& lj_assigned, const std::vector<float>& unique_charge,
  const std::vector<int>& charge, float res[3], int& num_col) {
  float sum0 = 0.f, sum1 = 0.f, sum2 = 0.f;
  int ncol = 0;
#pragma omp parallel for reduction(+:sum0,sum1,sum2,ncol) schedule(dynamic)
  for (size_t ii = 0; ii < ion_serial.size(); ++ii) {
    int p = ion_serial[ii];
    for (int q : pro_serial) {
      bool in_mem = (pos_vec[p-1] == 1 || pos_vec[q-1] == 1);
      bool col = false;
      float tmp[3];
      get_pair_e(param, coord[p-1].data(), coord[q-1].data(),
                 lj_e[lj_assigned[p-1]], lj_e[lj_assigned[q-1]],
                 lj_s[lj_assigned[p-1]], lj_s[lj_assigned[q-1]],
                 unique_charge[charge[p-1]-1], unique_charge[charge[q-1]-1],
                 in_mem, tmp, col);
      if (col) ++ncol;
      sum0 += tmp[0]; sum1 += tmp[1]; sum2 += tmp[2];
    }
  }
  res[0] = sum0; res[1] = sum1 / param.box[0]; res[2] = sum2;
  num_col = ncol;
}

void get_ii_e_one(const Param& param,
  const std::vector<std::array<float,3>>& coord, int k,
  const std::vector<int>& ion_serial, const std::vector<float>& lj_e,
  const std::vector<float>& lj_s, const std::vector<int>& lj_assigned,
  const std::vector<float>& unique_charge, const std::vector<int>& charge,
  float res[3], int& num_col) {
  float sum0 = 0.f, sum1 = 0.f, sum2 = 0.f;
  int ncol = 0;
  int p = ion_serial[k];
  const float* pos_p = coord[p - 1].data();
  const size_t n = ion_serial.size();
#pragma omp parallel for reduction(+:sum0,sum1,sum2,ncol)
  for (size_t j = 0; j < n; ++j) {
    if (static_cast<int>(j) == k) continue;
    int q = ion_serial[j];
    bool col = false;
    float tmp[3];
    get_pair_e(param, pos_p, coord[q - 1].data(),
               lj_e[lj_assigned[p-1]], lj_e[lj_assigned[q-1]],
               lj_s[lj_assigned[p-1]], lj_s[lj_assigned[q-1]],
               unique_charge[charge[p-1]-1], unique_charge[charge[q-1]-1],
               false, tmp, col);
    if (col) ++ncol;
    sum0 += tmp[0]; sum1 += tmp[1]; sum2 += tmp[2];
  }
  res[0] = sum0; res[1] = sum1 / param.box[0]; res[2] = sum2;
  num_col = ncol;
}

void get_ip_e_one(const Param& param, const std::vector<int>& pos_vec,
  const std::vector<std::array<float,3>>& coord, int i,
  const std::vector<int>& ion_serial, const std::vector<int>& pro_serial,
  const std::vector<float>& lj_e, const std::vector<float>& lj_s,
  const std::vector<int>& lj_assigned, const std::vector<float>& unique_charge,
  const std::vector<int>& charge, float res[3], int& num_col) {
  float sum0 = 0.f, sum1 = 0.f, sum2 = 0.f;
  int ncol = 0;
  int p = ion_serial[i];
  const float* pos_p = coord[p - 1].data();
#pragma omp parallel for reduction(+:sum0,sum1,sum2,ncol)
  for (size_t j = 0; j < pro_serial.size(); ++j) {
    int q = pro_serial[j];
    bool in_mem = (pos_vec[p-1] == 1 || pos_vec[q-1] == 1);
    bool col = false;
    float tmp[3];
    get_pair_e(param, pos_p, coord[q-1].data(),
               lj_e[lj_assigned[p-1]], lj_e[lj_assigned[q-1]],
               lj_s[lj_assigned[p-1]], lj_s[lj_assigned[q-1]],
               unique_charge[charge[p-1]-1], unique_charge[charge[q-1]-1],
               in_mem, tmp, col);
    if (col) ++ncol;
    sum0 += tmp[0]; sum1 += tmp[1]; sum2 += tmp[2];
  }
  res[0] = sum0; res[1] = sum1 / param.box[0]; res[2] = sum2;
  num_col = ncol;
}

float get_iw_e_tot(const Param& param,
  const std::vector<std::array<float,3>>& coord,
  const std::vector<int>& ion_serial, const std::vector<float>& unique_charge,
  const std::vector<int>& charge) {
  float res = 0.f;
#pragma omp parallel for reduction(+:res)
  for (size_t i = 0; i < ion_serial.size(); ++i) {
    int idx = ion_serial[i];
    res += get_ion_el_e(param, coord[idx-1].data(), unique_charge[charge[idx-1]-1]);
  }
  return res;
}
