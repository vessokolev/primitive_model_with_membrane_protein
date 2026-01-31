//!
//! Histogram implementation (C++ port of mod_hist.f90).
//! Author : Veselin Kolev <vesso.kolev@gmail.com>
//! License: GPLv2
//!

#include "hist.hpp"
#include <algorithm>

void Histogram::init(const Param& param) {
  bins.resize(param.num_bins);
  for (int i = 0; i < param.num_bins; ++i) {
    bins[i].z = (i + 0.5) * param.hist_s;
    bins[i].amount = 0.;
    bins[i].freq = 0;
  }
}

// -----------------------------------------------------------------------------
// update_histogram: accumulate charge per z-bin for ions in serial (Fortran: update_histogram).
// -----------------------------------------------------------------------------
void update_histogram(const Param& param,
  const std::vector<std::array<float,3>>& coord,
  const std::vector<int>& serial, const std::vector<float>& unique_charge,
  const std::vector<int>& charge, Histogram& hist_n, Histogram& hist_p) {
  const size_t n = serial.size();
  const int nb = param.num_bins;
#pragma omp parallel for
  for (size_t i = 0; i < n; ++i) {
    int j = serial[i];
    if (j < 1 || j > (int)coord.size()) continue;
    int k = static_cast<int>(coord[j-1][2] / param.hist_s);
    k = std::max(0, std::min(k, nb - 1));
    float q = unique_charge[charge[j-1]-1];
    if (q < 0.f) {
#pragma omp atomic
      hist_n.bins[k].amount += static_cast<double>(q);
#pragma omp atomic
      hist_n.bins[k].freq++;
    } else if (q > 0.f) {
#pragma omp atomic
      hist_p.bins[k].amount += static_cast<double>(q);
#pragma omp atomic
      hist_p.bins[k].freq++;
    }
  }
}

std::vector<double> Histogram::amount_vector() const {
  std::vector<double> v(bins.size());
  for (size_t i = 0; i < bins.size(); ++i) v[i] = bins[i].amount;
  return v;
}
