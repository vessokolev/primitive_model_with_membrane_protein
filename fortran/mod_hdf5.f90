module mod_hdf5
   !
   ! This module handles both input and output HDF5 storages (topology input,
   ! statistics and frame groups, datasets).
   !
   ! Author : Veselin Kolev <vesso.kolev@gmail.com>, <kolev@usc.edu>
   ! Version: 2026013100
   ! Obsoletes: 2018121100
   ! License: GPLv2
   !
   ! ---------------------------------------------------------------------------
   ! Public interface (used by main and mod_hist)
   ! ---------------------------------------------------------------------------
   !   names_t                        : derived type holding HDF5 dataset names
   !   read_hdf5_storage              : read full topology/parameters from HDF5
   !   create_output_storage          : create output HDF5 file and root structure
   !   create_frame_group             : create a frame group in the output file
   !   close_frame_group              : close a frame group
   !   close_output_storage           : close output HDF5 file
   !   save_ave_num_ions_as_dataset   : write average ion counts to HDF5 group
   !   save_actual_mc_step_as_dataset : write MC step index to HDF5 group
   ! ---------------------------------------------------------------------------
   !
   ! ---------------------------------------------------------------------------
   ! Private (internal I/O helpers; not part of the module API)
   ! ---------------------------------------------------------------------------
   !   read_1d_real_set    : read 1D real dataset
   !   read_2d_real_set    : read 2D real dataset
   !   read_1d_integer_set : read 1D integer dataset
   !   print_error_001     : print error and exit if dataset open failed
   ! ---------------------------------------------------------------------------
   !
   use iso_c_binding,only:C_INT,C_LONG,C_FLOAT
   use mod_types
   use hdf5
   !
   implicit none
   !
   public :: names_t
   public :: read_hdf5_storage
   public :: create_output_storage
   public :: create_frame_group
   public :: close_frame_group
   public :: close_output_storage
   public :: save_ave_num_ions_as_dataset
   public :: save_actual_mc_step_as_dataset
   !
   private :: read_1d_real_set
   private :: read_2d_real_set
   private :: read_1d_integer_set
   private :: print_error_001
   !
   type :: names_t
      !
      character(len=128)  :: coord
      character(len=128)  :: box
      character(len=128)  :: unique_charge
      character(len=128)  :: charge
      character(len=128)  :: lj_e
      character(len=128)  :: lj_s
      character(len=128)  :: lj_assigned
      character(len=128)  :: pos
      character(len=128)  :: component_id
      character(len=128)  :: ion_serial
      character(len=128)  :: pro_serial
      character(len=128)  :: params_int
      character(len=128)  :: params_float
      character(len=128)  :: charge_on_el
      character(len=128)  :: z_limits
      character(len=128)  :: eps
      character(len=128)  :: fRT
      character(len=128)  :: total_crg
      !
   end type names_t
   !
contains


    subroutine read_hdf5_storage(param,names,coord,unique_charge,charge,&
                                 lj_e,lj_s,lj_assigned,pos,component_id,&
                                 ion_serial,pro_serial)
    !
    ! This subroutine reads the input storage, where all input coordinates
    ! are parameters are stored. Some other parameters are assigned inside
    ! the subroutine code, based on the input.
    !
    ! Interface variables:
    !
    type(param_t),intent(inout)            :: param
    type(names_t),intent(in)               :: names
    real(C_FLOAT),allocatable,intent(out)  :: coord(:,:)
    real(C_FLOAT),allocatable,intent(out)  :: unique_charge(:)
    integer(C_INT),allocatable,intent(out) :: charge(:)
    real(C_FLOAT),allocatable,intent(out)  :: lj_e(:)
    real(C_FLOAT),allocatable,intent(out)  :: lj_s(:)
    integer(C_INT),allocatable,intent(out) :: lj_assigned(:)
    integer(C_INT),allocatable,intent(out) :: pos(:)
    integer(C_INT),allocatable,intent(out) :: component_id(:)
    integer(C_INT),allocatable,intent(out) :: ion_serial(:)
    integer(C_INT),allocatable,intent(out) :: pro_serial(:)
    !
    ! Local variables:
    !
    integer(HID_T)                         :: file_id
    integer(C_INT),allocatable             :: tmp_int(:)
    integer(C_INT)                         :: error
    real(C_FLOAT),allocatable              :: tmp_real(:)
    !

    !########### CREATING HDF5 INTERFACE ###########
    call h5open_f(error)


    !########### OPENING THE HDF5 FILE ###########
    call h5fopen_f(trim(adjustl(param%hdf5_file)),H5F_ACC_RDONLY_F,file_id,error)


    !########### READING COORDS DATASET ###########
    !
    call read_2d_real_set(file_id,names%coord,coord)


    !########### OBTAIN THE NUMBER OF ATOMS ###########
    !
    param%num_atoms = ubound(coord,2)


    !########### READING BOX DATASET ###########
    !
    call read_1d_real_set(file_id,names%box,tmp_real)
    !
    param%box=tmp_real(1:3)
    !
    if (param%box(1)/=param%box(2)) then
       print *
       print *,'ERROR: The x and y sizes of the simulation '//&
               'box are not equal. Such a case is not supported '//&
               'by this simulator! Printed below are the sizes: '
       print *
       print *,param%box
       print *
       !
       call exit(1)
       !
    end if
    !
    ! Compute the half of each box dimension
    !
    param%box_h=param%box/2
    !
    ! Compute the electrode surface:
    !
    param%el_area=param%box(1)**2
    !
    deallocate(tmp_real)


    !########### READING CHARGE_ON_EL DATASET ###########
    !
    call read_1d_real_set(file_id,names%charge_on_el,tmp_real)
    !
    param%charge_on_el=-pix2*tmp_real(1:2)/param%el_area
    !
    deallocate(tmp_real)


    !########### READING EPS DATASET ###########
    !
    ! That brings to the program the value of dielectric permittivity
    ! used for reducing the atomic charges:
    !
    call read_1d_real_set(file_id,names%eps,tmp_real)
    !
    param%eps=tmp_real(1)
    !
    param%eps0=tmp_real(2)
    !
    param%eps_decr=tmp_real(3)
    !
    deallocate(tmp_real)


    !########### READING Z_LIMITS DATASET ###########
    !
    call read_1d_real_set(file_id,names%z_limits,tmp_real)
    !
    param%z_limits=tmp_real(1:4)
    !
    deallocate(tmp_real)
    !
    param%z_scale_l=param%z_limits(2)-param%z_limits(1)
    param%z_scale_r=param%z_limits(4)-param%z_limits(3)
    param%z_scale_m=param%z_limits(3)-param%z_limits(2)
    param%z_scale=  param%z_limits(4)-param%z_limits(2)
    param%z_scale_ni=param%z_scale_l+param%z_scale_r


    !########### READING fRT_DATASET ###########
    !
    allocate(tmp_real(3))
    !
    call read_1d_real_set(file_id,names%fRT,tmp_real)
    !
    param%f=tmp_real(1)
    !
    param%R=tmp_real(2)
    !
    param%T=tmp_real(3)
    !
    param%R_T_div_f=param%R*param%T/param%f
    !
    deallocate(tmp_real)


    !########### READING TOTAL_CRG_DATASET ###########
    !
    allocate(tmp_real(2))
    !
    call read_1d_real_set(file_id,names%total_crg,tmp_real)
    !
    param%total_crg=tmp_real(:)
    !
    deallocate(tmp_real)


    !########### READING UNIQUE_CHARGE DATASET ###########
    !
    call read_1d_real_set(file_id,names%unique_charge,unique_charge)


    !########### READING CHARGE DATASET ###########
    !
    ! Set of integers, pointing to the unique charges stored in 'unique_charge'.
    !
    call read_1d_integer_set(file_id,names%charge,charge)


    !########### READING LJ_E DATASET ###########
    !
    call read_1d_real_set(file_id,names%lj_e,lj_e)


    !########### READING LJ_S DATASET ###########
    !
    call read_1d_real_set(file_id,names%lj_s,lj_s)


    !########### READING LJ_ASSIGNED DATASET ###########
    !
    ! Set of integers, pointing to the unique values stored in 'lj_e' and 'lj_s'.
    !
    call read_1d_integer_set(file_id,names%lj_assigned,lj_assigned)


    !########### READING POS DATASET ###########
    !
    call read_1d_integer_set(file_id,names%pos,pos)


    !########### READING COMPONENT_ID DATASET ###########
    !
    call read_1d_integer_set(file_id,names%pos,component_id)


    !########### READING ION_SERIAL DATASET ###########
    !
    call read_1d_integer_set(file_id,names%ion_serial,ion_serial)


    !########### OBTAIN THE NUMBER OF IONS ###########
    !
    param%num_ions = ubound(ion_serial,1)


    !########### READING PRO_SERIAL DATASET ###########
    !
    call read_1d_integer_set(file_id,names%pro_serial,pro_serial)


    !########### OBTAIN THE NUMBER OF PROTEIN ATOMS ###########
    !
    param%num_pros = ubound(pro_serial,1)


    !########### READING PARAMS_INT DATASET ###########
    !
    call read_1d_integer_set(file_id,names%params_int,tmp_int)
    !
    param%num_steps=tmp_int(1)
    !
    if (tmp_int(2)==1) then
       !
       param%is_open=.true.
       !
    else
       !
       param%is_open=.false.
       !
    end if
    !
    param%freq=tmp_int(3)
    !
    param%num_bins=tmp_int(4)
    !
    deallocate(tmp_int)


    !########### READING PARAMS_FLOAT DATASET ###########
    !
    call read_1d_real_set(file_id,names%params_float,tmp_real)
    !
    param%params_float=tmp_real(1:3)
    !
    ! If the displacement is not in (0,1] move it back there:
    !
    if (param%params_float(1)<=0.0.or.param%params_float(1)>1.0) then
       !
       param%params_float(1)=1.0
       !
    end if
    !
    if (param%params_float(3)==0.0) then
       !
       ! 12-6 LJ-potential is usually truncated at r = 2.5*sigma. To
       ! estimated the truncation automatically, one need to use the
       ! average sigma:
       !
       param%params_float(3)=2.5*sum(lj_s)/ubound(lj_s,1)
       !
    end if
    !
    param%params_float(2:3)=param%params_float(2:3)**2
    !
    deallocate(tmp_real)


    !########### CLOSING THE HDF5 FILE ###########
    call h5fclose_f(file_id, error)


    !########### DESTROYING THE HDF5 INTERFACE ###########
    call h5close_f(error)


    param%R_T_div_f=param%R_T_div_f*param%eps
    !
    param%crg_reduction=param%R_T_div_f/abs(param%total_crg)
    !
    param%m_4_div_L=4/param%box(1)

    end subroutine read_hdf5_storage


    subroutine read_1d_integer_set(file_id,set_name,set_out)
    !
    ! This subroutine standardises the reading of 1D integer arrays.
    !
    ! Interface variables:
    !
    integer(HID_T),intent(in)              :: file_id
    character(len=*),intent(in)            :: set_name
    integer(C_INT),allocatable,intent(out) :: set_out(:)
    !
    ! Local variables:
    !
    integer(HID_T)                         :: dset_id
    integer(HID_T)                         :: dataspace
    integer(HSIZE_T),dimension(1)          :: data_dims
    integer(HSIZE_T),dimension(1)          :: max_data_dims
    integer(C_INT)                         :: rank
    integer(C_INT)                         :: error
    !
    ! Get the dataset ID number:
    !
    call h5dopen_f(file_id,trim(adjustl(set_name)),dset_id,error)
    !
    ! Exit if the data set is not found in the HDF5 file:
    !
    call print_error_001(error,set_name)
    !
    ! Get the dataspace id:
    !
    call h5dget_space_f(dset_id,dataspace,error)
    !
    ! Get the rank of the dataspace:
    !
    call h5sget_simple_extent_ndims_f(dataspace,rank,error)
    !
    ! Get the dimension(shape) of the array:
    !
    call h5sget_simple_extent_dims_f(dataspace,data_dims,max_data_dims,error)
    !
    allocate(set_out(data_dims(1)))
    !
    ! Reading the dataset:
    !
    call h5dread_f(dset_id,H5T_NATIVE_INTEGER,set_out,data_dims,error)
    !
    ! Close dataset:
    !
    call h5dclose_f(dset_id,error)
    !
    end subroutine read_1d_integer_set


    subroutine read_1d_real_set(file_id,set_name,set_out)
    !
    ! This subroutine standardises the reading of 1D float arrays (single
    ! precision floating point numbers data set).
    !
    ! Interface variables:
    !
    integer(HID_T),intent(in)             :: file_id
    character(len=*),intent(in)           :: set_name
    real(C_FLOAT),allocatable,intent(out) :: set_out(:)
    !
    ! Local variables:
    !
    integer(HID_T)                        :: dset_id
    integer(HID_T)                        :: dataspace
    integer(HSIZE_T),dimension(1)         :: data_dims
    integer(HSIZE_T),dimension(1)         :: max_data_dims
    integer(C_INT)                        :: rank
    integer(C_INT)                        :: error
    !
    ! Get the dataset ID number:
    !
    call h5dopen_f(file_id,trim(adjustl(set_name)),dset_id,error)
    !
    ! Exit if the data set is not found in the HDF5 file:
    !
    call print_error_001(error,set_name)
    !
    ! Get the dataspace id:
    !
    call h5dget_space_f(dset_id,dataspace,error)
    !
    ! Get the rank of the dataspace:
    !
    call h5sget_simple_extent_ndims_f(dataspace,rank,error)
    !
    ! Get the dimension(shape) of the array:
    !
    call h5sget_simple_extent_dims_f(dataspace,data_dims,max_data_dims,error)
    !
    allocate(set_out(data_dims(1)))
    !
    ! Reading the dataset:
    !
    call h5dread_f(dset_id,H5T_NATIVE_REAL,set_out,data_dims,error)
    !
    ! Close dataset:
    !
    call h5dclose_f(dset_id,error)
    !
    end subroutine read_1d_real_set


    subroutine read_2d_real_set(file_id,set_name,set_out)
    !
    ! This subroutine standardises the reading of 2D float arrays (single
    ! precision floating point numbers data set).
    !
    ! Interface variables:
    !
    integer(HID_T),intent(in)             :: file_id
    character(len=*),intent(in)           :: set_name
    real(C_FLOAT),allocatable,intent(out) :: set_out(:,:)
    !
    ! Local variables:
    !
    integer(HID_T)                        :: dset_id
    integer(HID_T)                        :: dataspace
    integer(HSIZE_T),dimension(2)         :: data_dims
    integer(HSIZE_T),dimension(2)         :: max_data_dims
    integer(C_INT)                        :: rank
    integer(C_INT)                        :: error
    !
    ! Get the dataset ID number:
    !
    call h5dopen_f(file_id,trim(adjustl(set_name)),dset_id,error)
    !
    ! Exit if the data set is not found in the HDF5 file:
    !
    call print_error_001(error,set_name)
    !
    ! Get the dataspace id:
    !
    call h5dget_space_f(dset_id,dataspace,error)
    !
    ! Get the rank of the dataspace:
    !
    call h5sget_simple_extent_ndims_f(dataspace,rank,error)
    !
    ! Get the dimension(shape) of the array:
    !
    call h5sget_simple_extent_dims_f(dataspace,data_dims,max_data_dims,error)
    !
    allocate(set_out(data_dims(1),data_dims(2)))
    !
    ! Reading the dataset:
    !
    call h5dread_f(dset_id,H5T_NATIVE_REAL,set_out,data_dims,error)
    !
    ! Close dataset:
    !
    call h5dclose_f(dset_id,error)
    !
    end subroutine read_2d_real_set


    subroutine print_error_001(error,dsetname)
    !
    ! Interface variables:
    !
    integer(C_INT),intent(in)   :: error
    character(len=*),intent(in) :: dsetname
    !
    if (error/=0) then
       !
       print *
       print *,'FATAL ERROR: Cannot find the data set with name '//&
               trim(adjustl(dsetname))//' inside the input HDF5 file.'
       print *
       !
       call exit(1)
       !
    end if
    !
    end subroutine print_error_001


    subroutine create_output_storage(param,file_id)
    !
    ! Creates output HDF5 storage as file.
    !
    ! Interface variables:
    !
    type(param_t),intent(in)   :: param
    integer(HID_T),intent(out) :: file_id
    !
    ! Local variables:
    !
    integer(C_INT)             :: error
    !
    ! Initialize the Fortran HDF5 interface.
    !
    call h5open_f(error)
    !
    ! Create the file to store the output data.
    !
    call h5fcreate_f(param%hdf5_out_file,H5F_ACC_TRUNC_F,file_id,error)
    !
    if (error/=0) then
       !
       print *
       print *,'FATAL ERROR: Cannot create the output HDF5 file:'
       print *
       print *,trim(adjustl(param%hdf5_out_file))
       print *
       !
       call exit(1)
       !
    end if
    !
    ! To close the file after finishing adding records, do execute the
    ! subroutine 'close_output_storage'.
    !
    end subroutine create_output_storage


    subroutine create_frame_group(param,group_name,file_id,group_id)
    !
    ! Once a proposal is accepted by means of the Metropolis-Hastings
    ! criterion, a frame need to be stored (one frame == one accepted
    ! proposal). The information regarding the frame (the atom
    ! coordinates and the contributions to the total potential energy)
    ! is stored as severl data set inside a new HDF5 group (one frame
    ! == one HDF5 group). This subroutine appends the group and data
    ! sets to the HDF5 storage file.
    !
    ! Interface variables:
    !
    type(param_t),intent(in)    :: param
    character(len=*),intent(in) :: group_name
    integer(HID_T),intent(in)   :: file_id
    integer(HID_T),intent(out)  :: group_id
    !
    ! Local variables:
    !
    integer(C_INT)              :: error
    !
    ! Create a group named 'group_name' in the file.
    !
    call h5gcreate_f(file_id,trim(adjustl(group_name)),group_id,error)
    !
    if (error/=0) then
       !
       print *
       print *,'FATAL ERROR: Cannot create the group:'
       print *
       print *,trim(adjustl(group_name))
       print *
       print *,'inside the HDF5 file:'
       print *
       print *,trim(adjustl(param%hdf5_out_file))
       print *
       !
       call exit(1)
       !
    end if
    !
    ! To close the file after finishing adding records, do execute the
    ! subroutine 'close_frame_group'.
    !
    end subroutine create_frame_group


    subroutine close_frame_group(param,group_name,group_id)
    !
    ! Closes the group containing the frame records (after
    ! creating and filling the data sets there in).
    !
    ! Interface variables:
    !
    type(param_t),intent(in)    :: param
    character(len=*),intent(in) :: group_name
    integer(HID_T),intent(in)   :: group_id
    !
    ! Local variables:
    !
    integer(C_INT)              :: error
    !
    ! Close the group named 'group_name' in the file.
    !
    call h5gclose_f(group_id,error)
    !
    if (error/=0) then
       !
       print *
       print *,'FATAL ERROR: Cannot close the group:'
       print *
       print *,trim(adjustl(group_name))
       print *
       print *,'inside the HDF5 file:'
       print *
       print *,trim(adjustl(param%hdf5_out_file))
       print *
       !
       call exit(1)
       !
    end if
    !
    end subroutine close_frame_group


    subroutine close_output_storage(param,file_id)
    !
    ! Closes the output storage file after finishing adding records
    ! there.
    !
    ! Interface variable:
    !
    type(param_t),intent(in)  :: param
    integer(HID_T),intent(in) :: file_id
    !
    ! Local variables:
    !
    integer(C_INT)            :: error
    !
    ! Close the HDF5 file:
    !
    call h5fclose_f(file_id,error)
    !
    if (error/=0) then
       !
       print *
       print *,'FATAL ERROR: Cannot close the output HDF5 file:'
       print *
       print *,trim(adjustl(param%hdf5_out_file))
       print *
       !
       call exit(1)
       !
    end if
    !
    ! Close the Fortran HDF5 interface:
    !
    call h5close_f(error)
    !
    end subroutine close_output_storage


    subroutine save_ave_num_ions_as_dataset(dset_name,group_id,ave)
    !
    ! Interface variables:
    !
    character(len=*),intent(in) :: dset_name
    integer(HID_T),intent(in)   :: group_id
    real(C_DOUBLE),intent(in)   :: ave(4)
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
    data_dims=shape(ave)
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
    call h5dwrite_f(dset_id,H5T_NATIVE_DOUBLE,ave,data_dims,error)
    !
    ! Close the access to the data set:
    !
    call h5dclose_f(dset_id,error)
    !
    ! Dispose the data space:
    !
    call h5sclose_f(dspace_id,error)
    !
    end subroutine save_ave_num_ions_as_dataset


    subroutine save_actual_mc_step_as_dataset(dset_name,group_id,step)
    !
    ! Interface variables:
    !
    character(len=*),intent(in) :: dset_name
    integer(HID_T),intent(in)   :: group_id
    integer(C_LONG),intent(in)  :: step(1)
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
    data_dims=shape(step)
    !
    call h5screate_simple_f(1,data_dims,dspace_id,error)
    !
    ! Create the dataset with default properties.
    !
    call h5dcreate_f(group_id,trim(adjustl(dset_name)),H5T_NATIVE_INTEGER,&
                     dspace_id,dset_id,error)
    !
    ! Write the dataset (normalize the value by crg_reduction).
    !
    call h5dwrite_f(dset_id,H5T_NATIVE_INTEGER,step,data_dims,error)
    !
    ! Close the access to the data set:
    !
    call h5dclose_f(dset_id,error)
    !
    ! Dispose the data space:
    !
    call h5sclose_f(dspace_id,error)
    !
    end subroutine save_actual_mc_step_as_dataset


end module mod_hdf5
