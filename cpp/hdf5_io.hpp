//!
//! HDF5 read/write (C++ port of mod_hdf5.f90, using HDF5 C API).
//! Author : Veselin Kolev <vesso.kolev@gmail.com>
//! License: GPLv2
//!
//! Reads input topology and parameters from HDF5; writes output groups and
//! datasets (histograms, energies, ion counts, etc.) per frame.
//!

#ifndef HDF5_IO_HPP
#define HDF5_IO_HPP

#include "types.hpp"  // Param, PIX2
#include <vector>
#include <array>
#include <string>

//! Data set names for the input HDF5 file (Fortran: names_t).
struct Hdf5Names {
  std::string coord{"coord"}, box{"box"}, unique_charge{"unique_charge"};
  std::string charge{"charge"}, lj_e{"lj_e"}, lj_s{"lj_s"}, lj_assigned{"lj_assigned"};
  std::string pos{"pos"}, component_id{"component_id"}, ion_serial{"ion_serial"}, pro_serial{"pro_serial"};
  std::string params_int{"params_int"}, params_float{"params_float"}, charge_on_el{"charge_on_el"};
  std::string z_limits{"z_limits"}, eps{"eps"}, fRT{"fRT"}, total_crg{"total_crg"};
};

//! Read the input data sets from the input HDF5 database (Fortran: read_hdf5_storage).
void read_hdf5_storage(Param& param, const Hdf5Names& names,
  std::vector<std::array<float,3>>& coord,
  std::vector<float>& unique_charge, std::vector<int>& charge,
  std::vector<float>& lj_e, std::vector<float>& lj_s, std::vector<int>& lj_assigned,
  std::vector<int>& pos, std::vector<int>& component_id,
  std::vector<int>& ion_serial, std::vector<int>& pro_serial);

//! Opaque HDF5 handles (hid_t in implementation).
using H5Handle = void*;
H5Handle create_output_storage(const Param& param);
H5Handle create_frame_group(H5Handle file_id, const std::string& group_name);
void save_hist_as_dataset(H5Handle group_id, const std::string& dset_name, const std::vector<double>& data);
void save_ave_num_ions_as_dataset(H5Handle group_id, const std::vector<double>& ave);
void save_actual_mc_step_as_dataset(H5Handle group_id, long long step);
void save_energy_as_dataset(H5Handle group_id, const std::array<float,8>& energy);
void close_frame_group(H5Handle group_id);
void close_output_storage(H5Handle file_id);

#endif
