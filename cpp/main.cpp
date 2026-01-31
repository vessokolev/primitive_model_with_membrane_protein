//!
//! This program implements Metropolis-Hastings based Monte Carlo simulation
//! to establish the equilibrium charge distribution of ions inside a confined
//! simulation box containing, apart from the ions, two electrodes, a protein
//! molecule, and a membrane.
//!
//! C++ port of the Fortran main.f90. Same logic and algorithm.
//! Author : Veselin Kolev <vesso.kolev@gmail.com>
//! License: GPLv2
//!
//! OpenMP: Build with -fopenmp. Set OMP_NUM_THREADS for parallelism.
//!

#include "types.hpp"
#include "energy.hpp"
#include "hist.hpp"
#include "hdf5_io.hpp"
#include "xtc_writer.hpp"
#include <iostream>
#include <iomanip>
#include <vector>
#include <array>
#include <random>
#include <cmath>
#include <cstdlib>
#include <omp.h>

// -----------------------------------------------------------------------------
// Random number generator (Fortran: random_number, rand_int).
// -----------------------------------------------------------------------------
static std::mt19937 rng(std::random_device{}());
static std::uniform_real_distribution<float> u01(0.f, 1.f);

//! Returns integer in [1, maxint] (Fortran: rand_int).
static int rand_int(int maxint) {
  return static_cast<int>(u01(rng) * maxint) + 1;
}

// -----------------------------------------------------------------------------
// Displace a selected ion (Fortran: displacing_ion_ng).
//! z_limits: Fortran (1..4) = C++ [0..3]. Left compartment z in [z_limits(1),
//! z_limits(2)], right in [z_limits(3), z_limits(4)]. Membrane in between.
// -----------------------------------------------------------------------------
static void displace_ion(const Param& param, int& pos, float pos_i[3]) {
  // Receive the displacement vector from the random number generator:
  float disp[3] = { u01(rng), u01(rng), u01(rng) };
  float dir[3] = { u01(rng), u01(rng), u01(rng) };
  for (int i = 0; i < 3; ++i)
    if (dir[i] < 0.5f) disp[i] = -disp[i];
  // Scale the displacement using the shortest size of the simulation box
  // (note that x and y sizes have to be equal): pos_i = pos_i + disp*params_float(1)*box(1)
  pos_i[0] += disp[0] * param.params_float[0] * param.box[0];
  pos_i[1] += disp[1] * param.params_float[0] * param.box[0];
  pos_i[2] += disp[2] * param.params_float[0] * param.box[0];
  // Implement the PBC in x and y directions (keep the ions inside the box):
  for (int i = 0; i < 2; ++i) {
    if (pos_i[i] < 0.f) pos_i[i] += param.box[i];
    else if (pos_i[i] >= param.box[i]) pos_i[i] -= param.box[i];
  }
  if (param.is_open) {
    // Membrane is open: ions can jump through it and change their hosting sub-volume.
    if (pos_i[2] > param.z_limits[1] && pos_i[2] < param.z_limits[2]) {
      float loc = u01(rng);
      if (loc < 0.5f) {
        pos_i[2] -= param.z_scale_l;
        pos = 0;
      } else {
        pos_i[2] += param.z_scale_r;
        pos = 2;
      }
    } else {
      if (pos_i[2] < param.z_limits[0]) pos_i[2] += param.z_scale_l;
      else if (pos_i[2] > param.z_limits[3]) pos_i[2] -= param.z_scale_r;
    }
  } else {
    // Membrane is closed: keep the ion inside its original sub-volume.
    if (pos == 0) {
      if (pos_i[2] < param.z_limits[0]) pos_i[2] += param.z_scale_l;
      else if (pos_i[2] > param.z_limits[1]) pos_i[2] -= param.z_scale_l;
    } else {
      if (pos_i[2] < param.z_limits[2]) pos_i[2] += param.z_scale_r;
      else if (pos_i[2] > param.z_limits[3]) pos_i[2] -= param.z_scale_r;
    }
  }
}

int main() {
  // ---------------------------------------------------------------------------
  // Parameter and data set names (Fortran: param, names).
  // ---------------------------------------------------------------------------
  Param param;
  param.hdf5_file = "topo_in.hdf5";
  param.hdf5_out_file = "stats_out.hdf5";
  param.num_bins = 500;

  Hdf5Names names;
  std::vector<std::array<float,3>> coord;
  std::vector<float> unique_charge, lj_e, lj_s;
  std::vector<int> charge, lj_assigned, pos, component_id, ion_serial, pro_serial;

  // Read the input data sets from the input HDF5 database.
  read_hdf5_storage(param, names, coord, unique_charge, charge, lj_e, lj_s,
                    lj_assigned, pos, component_id, ion_serial, pro_serial);

  // Initialize the histograms for tracking the charge distribution alongside
  // the simulation box. hist_p tracks positive, hist_n negative charge.
  Histogram hist_p, hist_n;
  hist_p.init(param);
  hist_n.init(param);

  // Formal time to match the frame descriptions in XTC trajectory file.
  float time = 0.1f;
  std::array<float, 8> energy{};
  int num_col = 0;

  // Compute initial energies and check for collisions in initial coordinates.
  get_ip_e_tot(param, pos, coord, ion_serial, pro_serial, lj_e, lj_s,
               lj_assigned, unique_charge, charge, &energy[4], num_col);
  if (num_col > 0) { std::cerr << "FATAL: ion-protein collisions in initial coords\n"; std::exit(1); }
  get_ii_e_tot(param, coord, ion_serial, lj_e, lj_s, lj_assigned, unique_charge, charge, &energy[1], num_col);
  if (num_col > 0) { std::cerr << "FATAL: ion-ion collisions in initial coords\n"; std::exit(1); }
  energy[7] = get_iw_e_tot(param, coord, ion_serial, unique_charge, charge);
  energy[0] = energy[1] + energy[2] + energy[3] + energy[4] + energy[5] + energy[6] + energy[7];

  float box[3][3] = {};
  box[0][0] = param.box[0]; box[1][1] = param.box[1]; box[2][2] = param.box[2];
  int num_atoms = static_cast<int>(coord.size());

  H5Handle file_id = create_output_storage(param);
  H5Handle group_id;
  group_id = create_frame_group(file_id, "000000000001");
  update_histogram(param, coord, ion_serial, unique_charge, charge, hist_n, hist_p);

  auto hist_p_amt = hist_p.amount_vector();
  auto hist_n_amt = hist_n.amount_vector();
  double sum_p = 0, sum_n = 0;
  for (double x : hist_p_amt) sum_p += x;
  for (double x : hist_n_amt) sum_n += x;
  if (sum_p != 0.) { for (auto& x : hist_p_amt) x = x / sum_p * param.total_crg[1]; }
  if (sum_n != 0.) { for (auto& x : hist_n_amt) x = x / sum_n * param.total_crg[0]; }
  save_hist_as_dataset(group_id, "hist_p", hist_p_amt);
  save_hist_as_dataset(group_id, "hist_n", hist_n_amt);
  std::vector<double> ave(4, 0.);
  int num_na_l = 0, num_cl_l = 0, num_na_r = 0, num_cl_r = 0;
#pragma omp parallel for reduction(+:num_na_l,num_cl_l,num_na_r,num_cl_r)
  for (size_t i = 0; i < ion_serial.size(); ++i) {
    int idx = ion_serial[i];
    float z = coord[idx-1][2];
    float q = unique_charge[charge[idx-1]-1];
    if (z <= param.z_limits[1]) { if (q > 0) num_na_l++; else num_cl_l++; }
    else if (z >= param.z_limits[2]) { if (q > 0) num_na_r++; else num_cl_r++; }
  }
  ave[0] = num_na_l; ave[1] = num_cl_l; ave[2] = num_na_r; ave[3] = num_cl_r;
  save_ave_num_ions_as_dataset(group_id, ave);
  save_actual_mc_step_as_dataset(group_id, 0);
  save_energy_as_dataset(group_id, energy);
  close_frame_group(group_id);

  XtcWriter xtc;
  xtc.open("traj.xtc");
  xtc.write(num_atoms, 1, time, box, coord, 1000.f);

  long long num_na_left = 0, num_cl_left = 0, num_na_right = 0, num_cl_right = 0;
  int k = 1;
  std::array<float, 3> coord_bak;
  std::array<float, 8> energy_bak;

  for (int step = 1; step <= param.num_steps; ++step) {
    int j = rand_int(param.num_ions);
    int p_idx = ion_serial[j - 1];
    float* pos_i = coord[p_idx - 1].data();
    energy_bak = energy;
    float tmp[3];
    get_ii_e_one(param, coord, j - 1, ion_serial, lj_e, lj_s, lj_assigned, unique_charge, charge, tmp, num_col);
    energy[1] -= tmp[0]; energy[2] -= tmp[1]; energy[3] -= tmp[2];
    get_ip_e_one(param, pos, coord, j - 1, ion_serial, pro_serial, lj_e, lj_s, lj_assigned, unique_charge, charge, tmp, num_col);
    energy[4] -= tmp[0]; energy[5] -= tmp[1]; energy[6] -= tmp[2];
    energy[7] -= get_ion_el_e(param, pos_i, unique_charge[charge[p_idx-1]-1]);
    int pos_bak = pos[p_idx - 1];
    coord_bak = coord[p_idx - 1];
    displace_ion(param, pos[p_idx - 1], pos_i);
    bool reject = false;
    get_ip_e_one(param, pos, coord, j - 1, ion_serial, pro_serial, lj_e, lj_s, lj_assigned, unique_charge, charge, tmp, num_col);
    if (num_col != 0) reject = true;
    else {
      // Add the contribution of the j-th ion after the displacement.
      energy[4] += tmp[0]; energy[5] += tmp[1]; energy[6] += tmp[2];
      // Compute the contribution due to the ion-ion interactions after the displacement.
      get_ii_e_one(param, coord, j - 1, ion_serial, lj_e, lj_s, lj_assigned, unique_charge, charge, tmp, num_col);
      if (num_col != 0) reject = true;
      else {
        energy[1] += tmp[0]; energy[2] += tmp[1]; energy[3] += tmp[2];
        energy[7] += get_ion_el_e(param, pos_i, unique_charge[charge[p_idx-1]-1]);
        energy[0] = energy[1] + energy[2] + energy[3] + energy[4] + energy[5] + energy[6] + energy[7];
        // Perform the Metropolis-Hastings check.
        float delta = energy[0] - energy_bak[0];
        // Accept implicitly all proposals for which delta < 0. Treat explicitly only delta > 0.
        if (delta > 0.f) {
          if (delta > 8.f) reject = true;
          else if (std::exp(-delta) <= u01(rng)) reject = true;
        }
      }
    }

    if (reject) {
      // Restore the previous coordinates, position in the box, and energies.
      pos[p_idx - 1] = pos_bak;
      coord[p_idx - 1] = coord_bak;
      energy = energy_bak;
    } else {
      ++k;
      update_histogram(param, coord, ion_serial, unique_charge, charge, hist_n, hist_p);
      num_na_l = num_cl_l = num_na_r = num_cl_r = 0;
#pragma omp parallel for reduction(+:num_na_l,num_cl_l,num_na_r,num_cl_r)
      for (size_t i = 0; i < ion_serial.size(); ++i) {
        int idx = ion_serial[i];
        float z = coord[idx-1][2];
        float q = unique_charge[charge[idx-1]-1];
        if (z <= param.z_limits[1]) { if (q > 0) num_na_l++; else num_cl_l++; }
        else if (z >= param.z_limits[2]) { if (q > 0) num_na_r++; else num_cl_r++; }
      }
      num_na_left += num_na_l; num_cl_left += num_cl_l; num_na_right += num_na_r; num_cl_right += num_cl_r;

      if (k % param.freq == 0) {
        // After making 'freq' successful proposals, write report and save frame (Fortran: mod(k,param%freq)==0).
        ave[0] = static_cast<double>(num_na_left) / k;
        ave[1] = static_cast<double>(num_cl_left) / k;
        ave[2] = static_cast<double>(num_na_right) / k;
        ave[3] = static_cast<double>(num_cl_right) / k;
#pragma omp critical
        {
          std::cout << std::endl;
          std::cout << "   Report at MC step  " << std::setw(12) << step << " (out of " << param.num_steps << " requested)" << std::endl;
          std::cout << std::endl;
          std::cout << "   Frame step number    " << "          : " << std::setw(12) << k << std::endl;
          std::cout << std::endl;
          std::cout << std::scientific << std::setprecision(6);
          std::cout << "   Total Potential Energy (in RT) : " << std::setw(14) << energy[0] << std::endl;
          std::cout << std::endl;
          std::cout << "Contributions to the Total Potential Energy (in RT):" << std::endl;
          std::cout << std::endl;
          std::cout << "   E(ion-ion) [SR,LR,LJ]: " << std::setw(14) << energy[1] << " " << std::setw(14) << energy[2] << " " << std::setw(14) << energy[3] << std::endl;
          std::cout << "   E(ion-pro) [SR,LR,LJ]: " << std::setw(14) << energy[4] << " " << std::setw(14) << energy[5] << " " << std::setw(14) << energy[6] << std::endl;
          std::cout << "   E(ion-electrodes)    : " << std::setw(14) << energy[7] << std::endl;
          std::cout << std::endl;
          std::cout << "Average number of ions inside the left sub-box:" << std::endl;
          std::cout << std::endl;
          std::cout << " NA: " << std::setw(14) << ave[0] << "  CL: " << std::setw(14) << ave[1] << std::endl;
          std::cout << std::endl;
          std::cout << "Average number of ions inside the right sub-box:" << std::endl;
          std::cout << std::endl;
          std::cout << " NA: " << std::setw(14) << ave[2] << "  CL: " << std::setw(14) << ave[3] << std::endl;
          std::cout << std::endl;
          std::cout << "---------------------------------------------------------------------" << std::endl;
        }
        char frame_name[16];
        std::snprintf(frame_name, sizeof(frame_name), "%012d", k);
        group_id = create_frame_group(file_id, frame_name);
        hist_p_amt = hist_p.amount_vector();
        hist_n_amt = hist_n.amount_vector();
        sum_p = sum_n = 0;
        for (double x : hist_p_amt) sum_p += x;
        for (double x : hist_n_amt) sum_n += x;
        if (sum_p != 0.) for (auto& x : hist_p_amt) x = x / sum_p * param.total_crg[1];
        if (sum_n != 0.) for (auto& x : hist_n_amt) x = x / sum_n * param.total_crg[0];
        save_hist_as_dataset(group_id, "hist_p", hist_p_amt);
        save_hist_as_dataset(group_id, "hist_n", hist_n_amt);
        save_ave_num_ions_as_dataset(group_id, ave);
        save_actual_mc_step_as_dataset(group_id, step);
        save_energy_as_dataset(group_id, energy);
        close_frame_group(group_id);
        xtc.write(num_atoms, k, time * k, box, coord, 1000.f);
      }
    }
  }

  // Close the output HDF5 file and the XTC trajectory (Fortran: close_output_storage, xtc_out%close).
  close_output_storage(file_id);
  xtc.close();
  std::exit(0);
}
