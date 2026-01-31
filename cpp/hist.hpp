//!
//! Histogram for charge distribution alongside the simulation box (C++ port of mod_hist.f90).
//! Author : Veselin Kolev <vesso.kolev@gmail.com>
//! License: GPLv2
//!
//! Tracks accumulation of charge per z-bin. hist_n for negative, hist_p for positive.
//!

#ifndef HIST_HPP
#define HIST_HPP

#include "types.hpp"
#include <vector>

struct Histogram {
  std::vector<HistBin> bins;
  void init(const Param& param);
  std::vector<double> amount_vector() const;
};

//! Update histograms with current ion positions and charges (Fortran: update_histogram).
void update_histogram(const Param& param,
  const std::vector<std::array<float,3>>& coord,
  const std::vector<int>& serial, const std::vector<float>& unique_charge,
  const std::vector<int>& charge, Histogram& hist_n, Histogram& hist_p);

#endif
