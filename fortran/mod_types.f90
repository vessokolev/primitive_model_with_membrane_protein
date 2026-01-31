module mod_types
   !
   ! This module defines the basic types and variables shared by the Monte Carlo
   ! simulator (main program and other modules).
   !
   ! Author : Veselin Kolev <vesso.kolev@gmail.com>, <kolev@usc.edu>
   ! Version: 2026013100
   ! Obsoletes: 2018121100
   ! License: GPLv2
   !
   ! ---------------------------------------------------------------------------
   ! Public interface
   ! ---------------------------------------------------------------------------
   !   param_t   : derived type holding simulation parameters (box, limits, etc.)
   !   pix2      : real parameter, pi*2
   ! ---------------------------------------------------------------------------
   !
   ! ---------------------------------------------------------------------------
   ! No private entities; all types and parameters are part of the public API.
   ! ---------------------------------------------------------------------------
   !
   use iso_c_binding,only:C_INT,C_FLOAT
   !
   implicit none
   !
   public :: param_t
   public :: pix2
   !
   type :: param_t
      !
      character(len=4096) :: hdf5_file
      character(len=4096) :: hdf5_out_file
      integer(C_INT)      :: num_steps
      integer(C_INT)      :: num_atoms
      integer(C_INT)      :: num_ions
      integer(C_INT)      :: num_pros
      integer(C_INT)      :: num_bins
      integer(C_INT)      :: freq
      real(C_FLOAT)       :: params_float(3)
      real(C_FLOAT)       :: box(3)
      real(C_FLOAT)       :: box_h(3)
      real(C_FLOAT)       :: el_area
      real(C_FLOAT)       :: charge_on_el(2)
      real(C_FLOAT)       :: z_limits(4)
      real(C_FLOAT)       :: z_scale
      real(C_FLOAT)       :: z_scale_ni
      real(C_FLOAT)       :: z_scale_m
      real(C_FLOAT)       :: z_scale_l
      real(C_FLOAT)       :: z_scale_r
      real(C_FLOAT)       :: eps
      real(C_FLOAT)       :: eps0
      real(C_FLOAT)       :: eps_decr
      real(C_FLOAT)       :: hist_s
      real(C_FLOAT)       :: f
      real(C_FLOAT)       :: R
      real(C_FLOAT)       :: T
      real(C_FLOAT)       :: R_T_div_f
      real(C_FLOAT)       :: total_crg(2)
      real(C_FLOAT)       :: crg_reduction(2)
      real(C_FLOAT)       :: m_4_div_L
      logical             :: is_open
      !
   end type param_t
   !
   ! This is pi*2:
   !
   real(C_FLOAT),parameter :: pix2=6.283185307179586232
   !
end module mod_types
