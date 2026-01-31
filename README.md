# Monte Carlo simulation of ion charge distribution in a confined system with electrodes, membrane, and protein

This code implements Metropolis–Hastings Monte Carlo simulations to obtain the equilibrium charge distribution of ions (e.g. Na⁺, Cl⁻) inside a confined simulation box that contains, in addition to the ions, two planar electrodes, a protein molecule, and a membrane separating two compartments.

It supports the research described in:

[*J. Phys. Chem. B* (ACS)](https://pubs.acs.org/doi/abs/10.1021/acs.jpcb.7b09530)  

DOI: [10.1021/acs.jpcb.7b09530](https://doi.org/10.1021/acs.jpcb.7b09530)

The major part of the scientific work was performed by [Prof. Arieh Warshel](https://laetro.usc.edu). Other contributors are [Dr. Myungjin Lee](https://pubs.acs.org/action/doSearch?field1=Contrib&text1=Myungjin%20Lee) and [Dr. Veselin Kolev](https://pubs.acs.org/action/doSearch?field1=Contrib&text1=Vesselin%20Kolev).

The author of the programming code is [Dr. Veselin Kolev](https://pubs.acs.org/action/doSearch?field1=Contrib&text1=Vesselin%20Kolev), and the entire code development process was closely supervised by [Prof. Arieh Warshel](https://laetro.usc.edu).

The project provides both Fortran and C++ implementations (same algorithm and physics).

Contents

- [System and geometry](#system-and-geometry)
- [Energy contributions (dimensionless, in units of RT)](#energy-contributions-dimensionless-in-units-of-rt)
- [Algorithm (Metropolis–Hastings MC)](#algorithm-metropolishastings-mc)
- [Build and run](#build-and-run)
- [OpenMP parallel rank and thread scaling](#openmp-parallel-rank-and-thread-scaling)
- [Repository layout](#repository-layout)
- [Licence and citation of the code in the repository](#licence-and-citation-of-the-code-in-the-repository)

---

## System and geometry

- Simulation box:

   Orthogonal box with sizes \(L_x = L_y\) and \(L_z\). Periodic boundary conditions (PBC) are applied *only in the x and y directions*; the system is confined in *z* between two planar electrodes.

- Electrodes:

   Two charged planar electrodes at \(z = 0\) (left) and \(z = L_z\) (right). Their surface charge densities enter the ion–electrode potential.

- Membrane:

   A membrane in the central region (between two z-limits) divides the box into left and right compartments. It can be *closed* (ions cannot cross) or *open* (ions can move between compartments).

- Protein:

A fixed protein structure (atoms with charges and Lennard-Jones parameters) inside the box. Ions interact with the protein via the same pair potentials as ion–ion (Coulomb + LJ); inside the membrane region a distance-dependent dielectric can be used.

- Ions:

Mobile ions (e.g. Na⁺, Cl⁻) that are displaced by the MC procedure. Their equilibrium distribution and the total energy are the main outputs.

---

## Energy contributions (dimensionless, in units of \(RT\))

The total potential energy is written in *dimensionless form* (in \(RT\)); multiplying by \(RT\) gives the physical energy. Charges in the code are scaled so that Coulomb terms are already in \(RT\). The code sums the following contributions:

### 1. Ion–ion

- Short-range Coulomb (direct):

  \(U_{\mathrm{es}}(i,j) = \dfrac{q_i q_j}{r_{ij}}\)  
  with \(r_{ij}\) the distance between ions \(i\) and \(j\); \(q_i,q_j\) are the scaled charges (see below).

- Long-range Coulomb (periodic images in x, y; confined in z):

  Implemented via the expression from [J. Chem. Phys. 109, 7362 (1998)](https://dx.doi.org/10.1063/1.477342) (eqs. 1, 4, 5, 7). The result for a pair depends on the product of charges \(Q = q_i q_j\) and the z-separation; it is divided by \(L_x\) when summed over all pairs.

- 12–6 Lennard-Jones:

  \[
  U_{\mathrm{LJ}}(i,j) = \varepsilon_{ij} \left[ \left(\frac{\sigma_{ij}}{r_{ij}}\right)^{12} - \left(\frac{\sigma_{ij}}{r_{ij}}\right)^6 \right]
  \]  
  with \(\sigma_{ij} = (\sigma_i + \sigma_j)/2\) (arithmetic mean) and \(\varepsilon_{ij}\) from the geometric mean of the input \(\varepsilon\) values. The potential is truncated at a cutoff (e.g. \(r \ge 2.5\,\sigma\)) and is dimensionless (multiply by \(RT\) for energy in physical units).

### 2. Ion–protein

- Same functional form as ion–ion: direct Coulomb, long-range Coulomb (same reference), and 12–6 LJ.  
- Distance-dependent dielectric (in membrane): If either ion or protein atom is in the membrane region, the Coulomb part uses a distance-dependent relative permittivity (eq. 18 in Warshel & Schutz, *PROTEINS* 44, 400–417 (2001)):  
  \[
  \varepsilon(r) = 1 + \varepsilon_0 \left(1 - e^{-\varepsilon_{\mathrm{decr}}\, r}\right).
  \]

### 3. Ion–electrode

- Interaction of a point charge with two charged planes at \(z = 0\) and \(z = L_z\), from [J. Chem. Phys. 109, 7362 (1998)](https://dx.doi.org/10.1063/1.477342) (eq. 11):  
  \[
  U_{\mathrm{el}} = q_i \left[ \sigma_{\mathrm{left}}\, z_i + \sigma_{\mathrm{right}}\, (L_z - z_i) \right],
  \]  
  where \(\sigma_{\mathrm{left}}\), \(\sigma_{\mathrm{right}}\) are the electrode surface charge densities (in the same dimensionless charge convention as the rest).

---

## Algorithm (Metropolis–Hastings MC)

1. Initialisation:

   Read topology, coordinates, and parameters from HDF5 (`topo_in.hdf5`). Compute total energy (ion–ion, ion–protein, ion–electrode). Check for ion–protein or ion–ion overlaps (collisions); exit if any.

2. MC step (repeated for the requested number of steps):

   - Choose an ion uniformly at random.
   - Remove its contributions from the current total energy (ion–ion, ion–protein, ion–electrode for that ion).
   - Displace the ion:  
     - Random displacement vector (uniform in a cube), scaled by a maximum step size (input parameter) and the box length \(L_x\).  
     - Apply PBC in x and y.  
     - In z: if the membrane is closed, reflect the ion back into its compartment if it crosses the membrane; if open, allow moves into the other compartment (with appropriate wrapping of z).
   - Recompute the energy contributions for the moved ion (ion–protein first to detect collisions, then ion–ion, then ion–electrode).
   - Accept or reject:  
     - If \(\Delta E = E_{\mathrm{new}} - E_{\mathrm{old}} \le 0\), accept.  
     - If \(\Delta E > 0\), accept with probability \(\min(1, e^{-\Delta E})\) (draw uniform random in \([0,1)\) and accept if \(e^{-\Delta E} > \mathrm{random}\)).
   - If accepted: add the new ion contributions to the total energy; update histograms (charge distribution along z) and, at selected intervals, write HDF5 statistics and XTC trajectory. If rejected: restore the ion position and the old energy.
3. Output: HDF5 file with histograms and average ion counts per compartment; XTC trajectory of coordinates; optional console reporting of energy and ion counts.

---

## Build and run

### Requirements

The build requires:

- HDF5 installed with headers (development package): the C library and, if building the Fortran executable, the Fortran bindings. CMake must be able to find `hdf5.h` and, for Fortran, the HDF5 Fortran module/headers.
- Compilers with OpenMP support built-in: a C compiler (for the xdrfile library), and either a Fortran compiler (for `main`) or a C++ compiler (for `main_cpp`), each with OpenMP enabled. Use compilers that ship with OpenMP (e.g. GCC, LLVM/Clang, Intel oneAPI). Set compilers and flags via CMake as in the examples below.

### Build (CMake)

From the project root (activate your environment if HDF5 is provided by conda/venv).

Configure with explicit compilers and optimisation flags:

```bash
cmake -B build-gcc \
  -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_C_COMPILER=gcc \
  -DCMAKE_Fortran_COMPILER=gfortran \
  -DCMAKE_CXX_COMPILER=g++ \
  -DCMAKE_C_FLAGS="-O3" \
  -DCMAKE_Fortran_FLAGS="-O3" \
  -DCMAKE_CXX_FLAGS="-O3"
cmake --build build-gcc
```

- Fortran only:

   add `-DBUILD_CPP=OFF` to the `cmake` call.  

- C++ only:

   add `-DBUILD_FORTRAN=OFF` to the `cmake` call.  

- HDF5 from conda:

   add `-DCMAKE_PREFIX_PATH=$CONDA_PREFIX` to the `cmake` call.

Executables: `main` (Fortran), `main_cpp` (C++), under `build-gcc/` or `build/` respectively.

### Input

- `topo_in.hdf5` (path set in code or via input):

   Contains coordinates, box, charges, LJ parameters, ion/protein serials, electrode and run parameters (number of steps, membrane open/closed, z-limits, etc.). Typically produced by the Python scripts in the repository (e.g. `4_prepare_input.py`).

### Output

- `stats_out.hdf5`:

   Histograms and average ion counts per compartment, energies per frame.

- `traj.xtc`:

   Trajectory of all atoms (XTC format).

### Parallelism

The OpenMP library is used in the Fortran (and C++) code for energy and histogram loops. Set `OMP_NUM_THREADS` as needed. See the chapter [OpenMP parallel rank and thread scaling](#openmp-parallel-rank-and-thread-scaling) below for parallel rank, useful thread count, and when scaling is lost.

---

## OpenMP parallel rank and thread scaling

This note summarises the *parallel rank* (degree of parallelism) of the OpenMP parallelisation in the Fortran (and C++) Monte Carlo code, how many threads can help, and when productivity is lost.

### OpenMP usage

| Location | Loop bound | Iterations | Notes |
|----------|------------|------------|--------|
| `mod_energy`: `get_ii_e_tot` | `i = 1 .. num_ions-1` | `num_ions` − 1 | Startup only; inner pair loop, load imbalanced (static). |
| `mod_energy`: `get_ii_e_one` | `j = 1 .. num_ions` (j≠k) | `num_ions` − 1 | Per MC step (twice: subtract then add). |
| `mod_energy`: `get_ip_e_tot` | `i = 1 .. num_ions` | `num_ions` | Startup only; inner loop over protein. |
| `mod_energy`: `get_ip_e_one` | `j = 1 .. num_pros` | `num_pros` | Per MC step (twice). |
| `mod_energy`: `get_iw_e_tot` | `i = 1 .. num_ions` | `num_ions` | Startup only. |
| `mod_hist`: `update_histogram` | `i = 1 .. size(ion_serial)` | `num_ions` | Per accepted move; *atomics* on bins → contention. |
| `main`: ion counting | `l = 1 .. size(ion_serial)` | `num_ions` | Per accepted move; reduction. |

`num_ions` = number of ions, `num_pros` = number of protein atoms (from input HDF5).

### Parallel rank (degree of parallelism)

- Theoretical maximum number of iterations that run in parallel in any single region:

  - `max(num_ions, num_pros)` (from `get_ii_e_one` and `get_ip_e_one`).

- In practice, per MC step the code runs:

  1. `get_ii_e_one`: `num_ions − 1` iterations.
  2. `get_ip_e_one`: `num_pros` iterations.

So the parallel rank is effectively `max(num_ions, num_pros)`. Using more threads than that in the energy kernels brings no benefit.

Often `num_pros ≫ num_ions` (many protein atoms, fewer ions). Then:

- The *ion–ion* loop (`get_ii_e_one`) is the *smaller* parallel dimension: `num_ions`.
- The *ion–protein* loop (`get_ip_e_one`) can use up to `num_pros` threads.

Because both run every step, the *limiting* region for "how many threads still help" is usually the *smaller* one: `num_ions`. So the *effective* parallel rank relevant for scaling is often `num_ions`.

### Useful thread count

- Upper bound:

   More than `max(num_ions, num_pros)` threads cannot do extra work (no additional iterations).

- Practical cap:

   For typical systems, `num_ions` is smaller, so:

  - Use at most on the order of `num_ions` threads (e.g. ≤ `num_ions`).
  - Example: `num_ions` = 100 → up to ~ 32–64 threads can still help (with grain size and overhead in mind); `num_ions` = 20 → 4–8 threads is often enough.

Rough guidance:

| `num_ions` (approx) | Suggested `OMP_NUM_THREADS` range | Comment |
|-------------------|---------------------------------|--------|
| &lt; 20            | 2–4                             | Small grain; more threads add overhead. |
| 20–50             | 4–8                             | 8 threads often near sweet spot. |
| 50–200            | 8–24                            | Scale up to ~num_ions/2–num_ions. |
| 200–1000          | 16–64                           | Test; watch load balance and atomics. |
| &gt; 1000          | 32–num_ions                     | Still cap at num_ions; benchmark. |

### Diminishing returns and loss of productivity

Productivity is lost when:

1. More threads than iterations

   One of the dominant loops has `num_ions` or `num_pros` iterations; beyond that, extra threads are idle in that region.

2. Too small grain size

   Iterations per thread = (`num_ions` − 1) / threads (or `num_pros` / threads). If this drops to a few (e.g. &lt; 5–10), fork/join and reduction overhead dominate. Example: `num_ions` = 50, 32 threads → ~1–2 iterations per thread in the ion–ion loop → often diminishing or negative returns.

3. Atomic contention (histogram)

   `update_histogram` runs over `num_ions` iterations but updates `num_bins` (e.g. 500) bins with `!$omp atomic`. Many threads hitting the same bin cause contention. So even if `num_ions` is large, very high thread counts can slow the histogram phase.

4. Serial (critical) sections

   I/O (XTC, HDF5, reporting) is inside `!$omp critical`. If I/O is frequent (e.g. every `freq` accepted moves), a larger fraction of time is serial and scaling flattens or drops.

5. Memory bandwidth

   Energy loops are memory-bound (random access to coordinates, charges, etc.). Beyond a certain number of threads per socket, bandwidth limits can reduce speedup.

Rule of thumb:

- Diminishing returns often start when threads ≳ `num_ions` (for the ion–ion–limited case) or when iterations per thread ≲ 5–10 in the main loops.  
- Noticeable slowdown can occur when the thread count goes far beyond that (e.g. 64 threads when num_ions = 30) due to overhead and contention.

### Practical recommendation

1. Obtain system size:

   Read `num_ions` and `num_pros` from the input (e.g. from the HDF5 or from a short run's output).

2. Set

   `OMP_NUM_THREADS = min(desired_max, num_ions)`

   (or `min(desired_max, num_pros)` when optimising for the ion–protein loop). A safe default is `min(16, num_ions)` or `min(8, num_ions)` for small systems.

3. Benchmark a fixed number of MC steps (e.g. 1000 or 10000) for `OMP_NUM_THREADS` = 1, 2, 4, 8, 16, 24, 32 and plot time vs threads. Where the curve flattens or worsens, the useful range has been exceeded.

4. Optional:

In the code or launcher script, cap threads using `num_ions` (e.g. from `param%num_ions`) so that over-subscription is avoided on large runs.

### Summary

| Topic | Summary |
|-------|--------|
| Parallel rank | `max(num_ions, num_pros)` in theory; effectively often `num_ions` for scaling. |
| Useful thread count | Up to about `num_ions` (or `num_pros` for the ion–protein part); in practice 4–32 for typical small/medium systems. |
| Diminishing returns | When threads ≳ num_ions, or iterations per thread ≲ 5–10, or atomic/critical contention and I/O dominate. Benchmark for the typical input. |

---

## Repository layout

- `fortran/` – Fortran source (main program and modules: types, energy, hist, HDF5 I/O; `xdrfort/` for XTC).
- `cpp/` – C++ port (same logic, OpenMP).
- `xdrfile-1.1.4/` – C library for XTC/TRR trajectory I/O (used by both).
- Python scripts – PDB/topology handling and input preparation (e.g. `4_prepare_input.py`), histogram dumping (`5_dump_histograms.py`).

---

## Licence and citation of the code in the repository

- Licence: GPLv2.  
- Author: Veselin Kolev \<vesso.kolev@gmail.com\>, \<kolev@usc.edu\>.  

If you use this code in work leading to a publication, please cite the article:

*J. Phys. Chem. B* (2017), DOI: [10.1021/acs.jpcb.7b09530](https://doi.org/10.1021/acs.jpcb.7b09530).
