//!
//! HDF5 I/O implementation (C++ port of mod_hdf5.f90, HDF5 C API).
//! Author : Veselin Kolev <vesso.kolev@gmail.com>
//! License: GPLv2
//!

#include "hdf5_io.hpp"
#include <hdf5.h>
#include <cstring>
#include <stdexcept>
#include <iostream>

#define HDF5_ERRCHECK(e) do { if ((e) < 0) { std::cerr << "HDF5 error at " << __FILE__ << ":" << __LINE__ << std::endl; std::abort(); } } while(0)

// -----------------------------------------------------------------------------
// Read 1D float dataset (Fortran: read_1d_real_set for reals).
// -----------------------------------------------------------------------------
static void read_1d_float(hid_t file_id, const char* name, std::vector<float>& out) {
  hid_t dset = H5Dopen2(file_id, name, H5P_DEFAULT);
  if (dset < 0) throw std::runtime_error(std::string("HDF5: cannot open ") + name);
  hid_t space = H5Dget_space(dset);
  hsize_t dims[1];
  H5Sget_simple_extent_dims(space, dims, nullptr);
  out.resize(dims[0]);
  HDF5_ERRCHECK(H5Dread(dset, H5T_NATIVE_FLOAT, H5S_ALL, H5S_ALL, H5P_DEFAULT, out.data()));
  H5Sclose(space);
  H5Dclose(dset);
}

static void read_1d_int(hid_t file_id, const char* name, std::vector<int>& out) {
  hid_t dset = H5Dopen2(file_id, name, H5P_DEFAULT);
  if (dset < 0) throw std::runtime_error(std::string("HDF5: cannot open ") + name);
  hid_t space = H5Dget_space(dset);
  hsize_t dims[1];
  H5Sget_simple_extent_dims(space, dims, nullptr);
  out.resize(dims[0]);
  HDF5_ERRCHECK(H5Dread(dset, H5T_NATIVE_INT, H5S_ALL, H5S_ALL, H5P_DEFAULT, out.data()));
  H5Sclose(space);
  H5Dclose(dset);
}

// -----------------------------------------------------------------------------
// Read 2D float dataset (Fortran: read_2d_real_set). File from Python: (N, 3) row-major.
// -----------------------------------------------------------------------------
static void read_2d_float(hid_t file_id, const char* name, std::vector<std::array<float,3>>& out) {
  hid_t dset = H5Dopen2(file_id, name, H5P_DEFAULT);
  if (dset < 0) throw std::runtime_error(std::string("HDF5: cannot open ") + name);
  hid_t space = H5Dget_space(dset);
  hsize_t dims[2];
  H5Sget_simple_extent_dims(space, dims, nullptr);
  // File written by Python (h5py): shape (N, 3) row-major. C API gives dims[0]=N, dims[1]=3.
  std::vector<float> buf(dims[0] * dims[1]);
  HDF5_ERRCHECK(H5Dread(dset, H5T_NATIVE_FLOAT, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf.data()));
  out.resize(dims[0]);
  for (hsize_t j = 0; j < dims[0]; ++j)
    for (hsize_t i = 0; i < dims[1]; ++i)
      out[j][i] = buf[j * dims[1] + i];
  H5Sclose(space);
  H5Dclose(dset);
}

// -----------------------------------------------------------------------------
// read_hdf5_storage: read all input datasets and set param (Fortran: read_hdf5_storage).
// -----------------------------------------------------------------------------
void read_hdf5_storage(Param& param, const Hdf5Names& names,
  std::vector<std::array<float,3>>& coord,
  std::vector<float>& unique_charge, std::vector<int>& charge,
  std::vector<float>& lj_e, std::vector<float>& lj_s, std::vector<int>& lj_assigned,
  std::vector<int>& pos, std::vector<int>& component_id,
  std::vector<int>& ion_serial, std::vector<int>& pro_serial) {
  HDF5_ERRCHECK(H5open());
  hid_t file_id = H5Fopen(param.hdf5_file.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
  if (file_id < 0) throw std::runtime_error("HDF5: cannot open " + param.hdf5_file);

  read_2d_float(file_id, names.coord.c_str(), coord);
  param.num_atoms = static_cast<int>(coord.size());

  std::vector<float> box_vec;
  read_1d_float(file_id, names.box.c_str(), box_vec);
  param.box[0] = box_vec[0]; param.box[1] = box_vec[1]; param.box[2] = box_vec[2];
  if (param.box[0] != param.box[1]) throw std::runtime_error("Box x and y must be equal");
  param.box_h[0] = param.box[0]/2; param.box_h[1] = param.box[1]/2; param.box_h[2] = param.box[2]/2;
  param.el_area = param.box[0] * param.box[0];

  std::vector<float> tmp;
  read_1d_float(file_id, names.charge_on_el.c_str(), tmp);
  param.charge_on_el[0] = -PIX2 * tmp[0] / param.el_area;
  param.charge_on_el[1] = -PIX2 * tmp[1] / param.el_area;

  read_1d_float(file_id, names.eps.c_str(), tmp);
  param.eps = tmp[0]; param.eps0 = tmp[1]; param.eps_decr = tmp[2];

  read_1d_float(file_id, names.z_limits.c_str(), tmp);
  for (int i = 0; i < 4; ++i) param.z_limits[i] = tmp[i];

  read_1d_float(file_id, names.fRT.c_str(), tmp);
  param.f = tmp[0]; param.R = tmp[1]; param.T = tmp[2];
  param.R_T_div_f = param.R * param.T / param.f;

  read_1d_float(file_id, names.total_crg.c_str(), tmp);
  param.total_crg[0] = tmp[0]; param.total_crg[1] = tmp[1];

  read_1d_float(file_id, names.unique_charge.c_str(), unique_charge);
  read_1d_int(file_id, names.charge.c_str(), charge);
  read_1d_float(file_id, names.lj_e.c_str(), lj_e);
  read_1d_float(file_id, names.lj_s.c_str(), lj_s);
  read_1d_int(file_id, names.lj_assigned.c_str(), lj_assigned);
  read_1d_int(file_id, names.pos.c_str(), pos);
  read_1d_int(file_id, names.component_id.c_str(), component_id);
  read_1d_int(file_id, names.ion_serial.c_str(), ion_serial);
  read_1d_int(file_id, names.pro_serial.c_str(), pro_serial);
  param.num_ions = static_cast<int>(ion_serial.size());
  param.num_pros = static_cast<int>(pro_serial.size());

  std::vector<int> pint;
  read_1d_int(file_id, names.params_int.c_str(), pint);
  param.num_steps = pint[0];
  param.is_open = (pint.size() > 1 && pint[1] == 1);  // Fortran: tmp_int(2)==1 -> is_open
  param.freq = pint[2]; param.num_bins = pint[3];
  param.hist_s = param.box[2] / param.num_bins;

  read_1d_float(file_id, names.params_float.c_str(), tmp);
  param.params_float[0] = tmp[0]; param.params_float[1] = tmp[1]; param.params_float[2] = tmp[2];
  if (param.params_float[0] <= 0.f || param.params_float[0] > 1.f) param.params_float[0] = 1.f;
  if (param.params_float[2] == 0.f) {
    float sum_s = 0.f;
    for (float s : lj_s) sum_s += s;
    param.params_float[2] = 2.5f * sum_s / static_cast<float>(lj_s.size());
  }
  param.params_float[1] *= param.params_float[1];
  param.params_float[2] *= param.params_float[2];

  param.m_4_div_L = 4.f / param.box[0];
  // Match Fortran mod_hdf5: z_limits(1:4) -> z_limits[0:3]
  param.z_scale_l = param.z_limits[1] - param.z_limits[0];  // limits(2)-limits(1)
  param.z_scale_r = param.z_limits[3] - param.z_limits[2];  // limits(4)-limits(3)
  param.z_scale_m = param.z_limits[2] - param.z_limits[1];  // limits(3)-limits(2)
  param.z_scale   = param.z_limits[3] - param.z_limits[1];  // limits(4)-limits(2)
  param.z_scale_ni = param.z_scale_l + param.z_scale_r;

  H5Fclose(file_id);
}

static void write_1d_double(H5Handle group_id, const char* name, const std::vector<double>& data) {
  hid_t gid = static_cast<hid_t>(reinterpret_cast<intptr_t>(group_id));
  hsize_t dims[1] = { data.size() };
  hid_t space = H5Screate_simple(1, dims, nullptr);
  hid_t dset = H5Dcreate2(gid, name, H5T_NATIVE_DOUBLE, space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
  HDF5_ERRCHECK(H5Dwrite(dset, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, data.data()));
  H5Dclose(dset);
  H5Sclose(space);
}

H5Handle create_output_storage(const Param& param) {
  hid_t file_id = H5Fcreate(param.hdf5_out_file.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
  if (file_id < 0) throw std::runtime_error("HDF5: cannot create " + param.hdf5_out_file);
  return reinterpret_cast<H5Handle>(static_cast<intptr_t>(file_id));
}

H5Handle create_frame_group(H5Handle file_id, const std::string& group_name) {
  hid_t fid = static_cast<hid_t>(reinterpret_cast<intptr_t>(file_id));
  hid_t gid = H5Gcreate2(fid, group_name.c_str(), H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
  if (gid < 0) throw std::runtime_error("HDF5: cannot create group " + group_name);
  return reinterpret_cast<H5Handle>(static_cast<intptr_t>(gid));
}

void save_hist_as_dataset(H5Handle group_id, const std::string& dset_name, const std::vector<double>& data) {
  write_1d_double(group_id, dset_name.c_str(), data);
}

void save_ave_num_ions_as_dataset(H5Handle group_id, const std::vector<double>& ave) {
  write_1d_double(group_id, "num_ions", ave);
}

void save_actual_mc_step_as_dataset(H5Handle group_id, long long step) {
  hid_t gid = static_cast<hid_t>(reinterpret_cast<intptr_t>(group_id));
  hsize_t dims[1] = { 1 };
  hid_t space = H5Screate_simple(1, dims, nullptr);
  hid_t dset = H5Dcreate2(gid, "num_mc_steps", H5T_NATIVE_LONG, space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
  long val = static_cast<long>(step);
  HDF5_ERRCHECK(H5Dwrite(dset, H5T_NATIVE_LONG, H5S_ALL, H5S_ALL, H5P_DEFAULT, &val));
  H5Dclose(dset);
  H5Sclose(space);
}

void save_energy_as_dataset(H5Handle group_id, const std::array<float,8>& energy) {
  hid_t gid = static_cast<hid_t>(reinterpret_cast<intptr_t>(group_id));
  hsize_t dims[1] = { 8 };
  hid_t space = H5Screate_simple(1, dims, nullptr);
  hid_t dset = H5Dcreate2(gid, "energy", H5T_NATIVE_FLOAT, space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
  HDF5_ERRCHECK(H5Dwrite(dset, H5T_NATIVE_FLOAT, H5S_ALL, H5S_ALL, H5P_DEFAULT, energy.data()));
  H5Dclose(dset);
  H5Sclose(space);
}

void close_frame_group(H5Handle group_id) {
  HDF5_ERRCHECK(H5Gclose(static_cast<hid_t>(reinterpret_cast<intptr_t>(group_id))));
}

void close_output_storage(H5Handle file_id) {
  HDF5_ERRCHECK(H5Fclose(static_cast<hid_t>(reinterpret_cast<intptr_t>(file_id))));
  H5close();
}
