module mod_hist
   !
   ! This module provides the subroutines required for creating and maintaining
   ! the histograms accumulating the distribution of the atomic charge alongside
   ! the z-direction of the simulation box.
   !
   ! Author : Veselin Kolev <vesso.kolev@gmail.com>, <kolev@usc.edu>
   ! Version: 2026013100
   ! Obsoletes: 2018121100
   ! License: GPLv2
   !
   ! ---------------------------------------------------------------------------
   ! Public interface
   ! ---------------------------------------------------------------------------
   !   hist_t             : derived type for a single histogram (z, amount, freq)
   !   init_histogram     : allocate and initialise histogram array
   !   update_histogram   : update hist_p and hist_n from current coordinates
   !   save_hist_as_dataset : write histogram data to HDF5 group
   ! ---------------------------------------------------------------------------
   !
   ! ---------------------------------------------------------------------------
   ! No private procedures; all types and subroutines are public.
   ! ---------------------------------------------------------------------------
   !
   use iso_c_binding,only:C_INT,C_LONG,C_FLOAT,C_DOUBLE
   use mod_types
   use hdf5
   !
   implicit none
   !
   public :: hist_t
   public :: init_histogram
   public :: update_histogram
   public :: save_hist_as_dataset
   !
   ! The type 'hist_t' supports the creation and handling of objects dedicated
   ! to store compactly the bins and the accumulation to the bins.
   !
   type :: hist_t
      !
      real(C_DOUBLE)  :: z
      real(C_DOUBLE)  :: amount
      integer(C_LONG) :: freq
      !
   end type hist_t
   !
contains


   subroutine init_histogram(param,hist)
   !
   ! This subroutine creates and initialises the histogram stored in the object
   ! 'hist'.
   !
   ! Interface variables:
   !
   type(param_t),intent(inout)          :: param
   type(hist_t),allocatable,intent(out) :: hist(:)
   !
   ! Local variables:
   !
   integer(C_INT)                       :: i
   !
   allocate(hist(param%num_bins))
   !
   param%hist_s=param%box(3)/param%num_bins
   !
   do i=1,param%num_bins
      !
      ! hist(i)%z is the center of the i-th bin:
      !
      hist(i)%z=(i-0.5)*param%hist_s*1.0_C_DOUBLE
      !
      hist(i)%amount=0.0_C_DOUBLE
      !
      hist(i)%freq=0_C_LONG
      !
   end do
   !
   end subroutine init_histogram


   subroutine update_histogram(param,coord,unique_charge,charge,&
                               serial,hist_p,hist_n)
   !
   ! This subroutine updates the histograms stored in 'hist_p' and 'hist_n'.
   !
   ! Interface variables:
   !
   type(param_t),intent(in)   :: param
   real(C_FLOAT),intent(in)   :: coord(:,:)
   real(C_FLOAT),intent(in)   :: unique_charge(:)
   integer(C_INT),intent(in)  :: charge(:)
   integer(C_INT),intent(in)  :: serial(:)
   type(hist_t),intent(inout) :: hist_p(:)
   type(hist_t),intent(inout) :: hist_n(:)
   !
   ! Local variables:
   !
   integer(C_INT)             :: i
   integer(C_INT)             :: j
   integer(C_INT)             :: k

   !$omp parallel do private(j,k)
   do i=1,ubound(serial,1)
      !
      j=serial(i)
      !
      ! Skip invalid atom indices (e.g. from bad input or 0-based indexing).
      !
      if (j<1.or.j>ubound(coord,2)) cycle
      !
      ! Find the bind index based on the z-position of the examined atom:
      ! Clamp k to [1, num_bins] to avoid out-of-bounds when coord(3,j) >= box(3).
      !
      k=int(coord(3,j)/param%hist_s)+1
      k=max(1,min(k,param%num_bins))
      !
      if (unique_charge(charge(j))<0.0) then
         !
         ! Update the histogram counting the charge distribution of the
         ! negatively charged atoms/ions:
         !
         !$omp atomic
         hist_n(k)%amount=hist_n(k)%amount+unique_charge(charge(j))*1.0_C_DOUBLE
         !$omp atomic
         hist_n(k)%freq=hist_n(k)%freq+1_C_LONG
         !
      else if (unique_charge(charge(j))>0.0) then
         !
         ! Update the histogram counting the charge distribution of the
         ! positively charged atoms/ions:
         !
         !$omp atomic
         hist_p(k)%amount=hist_p(k)%amount+unique_charge(charge(j))*1.0_C_DOUBLE
         !$omp atomic
         hist_p(k)%freq=hist_p(k)%freq+1_C_LONG
         !
      end if
      !
   end do
   !$omp end parallel do

   end subroutine update_histogram


   subroutine save_hist_as_dataset(dset_name,group_id,hist)
   !
   ! Interface variables:
   !
   character(len=*),intent(in) :: dset_name
   integer(HID_T),intent(in)   :: group_id
   real(C_DOUBLE),intent(in)   :: hist(:)
   !
   ! Local variables:
   !
   integer(C_INT)              :: error
   integer(HID_T)              :: dset_id
   integer(HID_T)              :: dspace_id
   integer(HSIZE_T)            :: data_dims(1)
   !
   ! Create the data space to save the histogram bins for the histograms
   ! describing the distribution of the negative and positive ion charge.
   !
   data_dims=shape(hist)
   !
   call h5screate_simple_f(1,data_dims,dspace_id,error)
   !
   ! Create the dataset with default properties.
   !
   call h5dcreate_f(group_id,trim(adjustl(dset_name)),H5T_NATIVE_DOUBLE,&
                    dspace_id,dset_id,error)
   !
   ! Write the dataset (normalize the value by crg_reduction).
   !
   call h5dwrite_f(dset_id,H5T_NATIVE_DOUBLE,hist,data_dims,error)
   !
   ! Close the access to the data set:
   !
   call h5dclose_f(dset_id,error)
   !
   ! Dispose the data space:
   !
   call h5sclose_f(dspace_id,error)
   !
   end subroutine save_hist_as_dataset


end module mod_hist
