program main
   !
   ! This program implements Metropolis-Hastings based Monte Carlo
   ! simulation to establish the equilibrium charge distribution of
   ! ions inside confined simulation box containing, apart from the
   ! ions, two electrodes, a protein molecule, and a membrane.
   !
   ! Author : Veselin Kolev <vesso.kolev@gmail.com>, <kolev@usc.edu>
   ! Version: 2026013100
   ! Obsoletes: 2018121100
   ! License: GPLv2
   !
   ! OpenMP: Use -fopenmp (GCC), -qopenmp (Intel), or -mp (PGI). Set OMP_NUM_THREADS.
   !
   use iso_c_binding,only:C_INT,C_LONG,C_FLOAT,C_DOUBLE
   !
   use hdf5
   use mod_types
   use mod_hist
   use mod_hdf5
   use mod_energy
   use xdr
   !
   implicit none
   !
   integer(C_INT)                    :: i
   integer(C_INT)                    :: j
   integer(C_INT)                    :: k
   integer(C_INT)                    :: l
   integer(C_INT)                    :: num_na_ions_left
   integer(C_INT)                    :: num_cl_ions_left
   integer(C_INT)                    :: num_na_ions_right
   integer(C_INT)                    :: num_cl_ions_right
   integer(C_LONG)                   :: num_na_left
   integer(C_LONG)                   :: num_cl_left
   integer(C_LONG)                   :: num_na_right
   integer(C_LONG)                   :: num_cl_right
   integer(C_INT)                    :: num_col
   integer(C_INT)                    :: pos_bak
   integer(C_INT)                    :: num_atoms
   !
   integer(C_INT),pointer            :: p
   !
   integer(C_INT),allocatable        :: charge(:)
   integer(C_INT),allocatable        :: lj_assigned(:)
   integer(C_INT),allocatable        :: pos(:)
   integer(C_INT),allocatable        :: component_id(:)
   !
   integer(C_INT),allocatable,target :: ion_serial(:)
   integer(C_INT),allocatable,target :: pro_serial(:)
   !
   integer(HID_T)                    :: file_id 
   integer(HID_T)                    :: group_id
   !
   real(C_FLOAT)                     :: crg_ion_left
   real(C_FLOAT)                     :: crg_ion_right
   real(C_DOUBLE)                    :: ave(4)
   !
   real(C_FLOAT)                     :: time
   real(C_FLOAT)                     :: dummy
   real(C_FLOAT)                     :: delta
   real(C_FLOAT)                     :: energy(8)
   real(C_FLOAT)                     :: energy_bak(8)
   real(C_FLOAT)                     :: coord_bak(3)
   real(C_FLOAT)                     :: tmp(3)
   real(C_FLOAT)                     :: box(3,3)
   !
   real(C_FLOAT),allocatable         :: coord(:,:)
   real(C_FLOAT),allocatable         :: unique_charge(:)
   real(C_FLOAT),allocatable         :: lj_e(:)
   real(C_FLOAT),allocatable         :: lj_s(:)
   !
   logical                           :: flag
   !
   character(len=12)                 :: frame_num_str
   character(len=12)                 :: step_num_str
   character(len=12)                 :: total_frame_num_str
   !
   type(hist_t),allocatable          :: hist_p(:)
   type(hist_t),allocatable          :: hist_n(:)
   !
   type(param_t)                     :: param
   type(xtcfile)                     :: xtc_out
   !
   ! The variable 'names' will carry all data set names that will be read from
   ! the file, whose location and name is assigned to 'names%hdf5_file':
   !
   type(names_t) :: names
   !
   ! Supply here the names of all data sets whose presence in the input HDF5 file
   ! is mandatory:
   !
   param%hdf5_file='topo_in.hdf5'
   !
   ! Declare the HDF5 data set names:
   !
   names%coord='coord'
   names%box='box'
   names%unique_charge='unique_charge'
   names%charge='charge'
   names%lj_s='lj_s'
   names%lj_e='lj_e'
   names%lj_assigned='lj_assigned'
   names%pos='pos'
   names%component_id='component_id'
   names%ion_serial='ion_serial'
   names%pro_serial='pro_serial'
   names%params_int='params_int'
   names%params_float='params_float'
   names%charge_on_el='charge_on_el'
   names%z_limits='z_limits'
   names%eps='eps'
   names%fRT='fRT'
   names%total_crg='total_crg'
   !
   ! Read the input data sets from the input HDF5 database.
   !
   call read_hdf5_storage(param,names,coord,unique_charge,charge,&
                          lj_e,lj_s,lj_assigned,pos,component_id,&
                          ion_serial,pro_serial)
   !
   param%num_bins=500
   !
   ! Formal time to match the frame descriptions in XTC trajectory file.
   !
   time=0.1
   !
   ! Initialize the histograms for tracking the charge distribution alongside
   ! the simulation box.
   !
   ! 'hist_p' is the object that tracks the charge distribution due to the
   ! presence of the positive ions:
   !
   call init_histogram(param,hist_p)
   !
   ! 'hist_n' is the object that tracks the charge distribution due to the
   ! presence of the negative ions:
   !
   call init_histogram(param,hist_n)
   !
   param%hdf5_out_file='stats_out.hdf5'
   !
   call create_output_storage(param,file_id)
   !
   call create_frame_group(param,'hist_bins',file_id,group_id)
   !
   call save_hist_as_dataset('hist_z',group_id,hist_p%z)
   !
   call close_frame_group(param,'hist_bins',group_id)
   !
   num_na_left=0
   num_cl_left=0
   !
   num_na_right=0
   num_cl_right=0
   !
   ! Checks on the initial coordinates of the ions.
   !
   ! Check if any of the ions is located by accident inside the membrane (rise an
   ! error message if found any of them there):
   !
   do i=1,param%num_ions
      !
      p=>null()
      !
      p=>ion_serial(i)
      !
      if (coord(3,p)>param%z_limits(2).and.coord(3,p)<param%z_limits(3)) then
         !
         print *
         print *,'ERROR: The ion with serial number ',p,' is located inside '//&
                 'the membrane (that includes the excluded volumes next to '//&
                 'the membrane). Correct the input coordinate dataset!'
         print *
         !
         call exit(1)
         !
      end if
      !
      if (coord(3,p)<param%z_limits(1).or.coord(3,p)>param%z_limits(4)) then
         !
         print *
         print *,'ERROR: The ion with serial number ',p,' is located inside '//&
                 'the excluded volume next to one of the electrodes. Correct '//&
                 'the input coordinate dataset!'
         print *
         !
         call exit(1)
         !
      end if
      !
   end do
   !
   flag=.true.
   !
!   param%is_open=.true.
   !
   energy(5:7)=get_ip_e_tot(param,pos,coord,ion_serial,pro_serial,&
                            lj_e,lj_s,lj_assigned,unique_charge,&
                            charge,num_col)
   !
   if (num_col>0) then
      !
      print *
      print *,'FATAL ERROR: There are '
      print *
      print *,num_col
      print *
      print *,'collisions between the positions of the ions and protein atoms'
      print *,'inside the simulation box. Correct the initial ion coordinates!' 
      print *,'Note that the critical minimum distance between any ion-ion'
      print *,'pair is',sqrt(param%params_float(2)),'nm!'
      print *
      !
      call exit(1)
      !
   end if
   !
   energy(2:4)=get_ii_e_tot(param,coord,ion_serial,&
                            lj_e,lj_s,lj_assigned,unique_charge,&
                            charge,num_col)
   !
   if (num_col>0) then
      !
      print *
      print *,'FATAL ERROR: There are '
      print *
      print *,num_col
      print *
      print *,'collisions between the positions of the ions inside the'
      print *,'simulation box. Correct the initial ion coordinates!'
      print *,'Note that the critical minimum distance between any pair'
      print *,'ion-ion is',sqrt(param%params_float(2)),'nm!'
      print *
      !
      call exit(1)
      !
   end if
   !
   energy(8)=get_iw_e_tot(param,coord,ion_serial,unique_charge,charge)
   !
   energy(1)=sum(energy(2:8))
   !
   ! ENERGY MAP:
   !
   !   energy(1) - total energy
   !   energy(2) - ion-ion (direct interactions, short-range)
   !   energy(3) - ion-ion (periodic interactions, long-range)
   !   energy(4) - ion-ion (12-6 Lennard-Jones pair potential)
   !   energy(5) - ion-pro (direct interactions, short-range)
   !   energy(6) - ion-pro (periodic interactions, long-range)
   !   energy(7) - ion-pro (12-6 Lennard-Jones pair potential)
   !   energy(8) - ion-electrode
   !
   box=0.0
   !
   box(1,1)=param%box(1)
   box(2,2)=param%box(2)
   box(3,3)=param%box(3)
   !
   num_atoms=ubound(coord,2)
   !
   !$omp critical
   !
   call xtc_out % init("traj.xtc", 'w')
   !
   ! Here 'k' counts the number of successful proposals
   !
   k=1
   !
   write(total_frame_num_str,"(I12.12)") param%num_steps
   !
   write(frame_num_str,"(I12.12)") k
   !
   call update_histogram(param,coord,unique_charge,charge,&
                         ion_serial,hist_p,hist_n)
   !
   call create_frame_group(param,frame_num_str,file_id,group_id)
   !
   ! Normalize histograms for output; avoid division by zero when no ions in a bin set.
   !
   if (sum(hist_p%amount)/=0.0_C_DOUBLE) then
      call save_hist_as_dataset('hist_p',group_id,&
                                hist_p%amount/sum(hist_p%amount)*param%total_crg(2)*1.0_C_DOUBLE)
   else
      call save_hist_as_dataset('hist_p',group_id,hist_p%amount)
   end if
   if (sum(hist_n%amount)/=0.0_C_DOUBLE) then
      call save_hist_as_dataset('hist_n',group_id,&
                                hist_n%amount/sum(hist_n%amount)*param%total_crg(1)*1.0_C_DOUBLE)
   else
      call save_hist_as_dataset('hist_n',group_id,hist_n%amount)
   end if
   !
   ! This values takes into account the total charge due to the presence of the
   ! ions in the respective sub-volume:
   !
   crg_ion_left=0.0
   crg_ion_right=0.0
   !
   ! This variable accumulates the number of Na ions observed inside the left
   ! sub-volume of the simulation box (this number is used later to obtain the
   ! average number of Na ions there, by dividing 'num_na_ions_left' by the
   ! number of successfully performed MC steps):
   !
   num_na_ions_left=0
   !
   ! This variable accumulates the number of Cl ions observed inside the left
   ! sub-volume of the simulation box (this number is used later to obtain the
   ! average number of Cl ions there, by dividing 'num_cl_ions_left' by the
   ! number of successfully performed MC steps):
   !
   num_cl_ions_left=0
   !
   ! This variable accumulates the number of Na ions observed inside the right
   ! sub-volume of the simulation box (this number is used later to obtain the
   ! average number of Na ions there, by dividing 'num_na_ions_right' by the
   ! number of successfully performed MC steps):
   !
   num_na_ions_right=0
   !
   ! This variable accumulates the number of Cl ions observed inside the right
   ! sub-volume of the simulation box (this number is used later to obtain the
   ! average number of Cl ions there, by dividing 'num_na_ions_right' by the
   ! number of successfully performed MC steps):
   !
   num_cl_ions_right=0
   !
   ! Do iterate over the atom serial numbers belonging to the Na and Cl ions and
   ! collect the numbers that are expected to be assigned to the variables
   ! initialised above:
   !
   !$omp parallel do reduction(+:num_na_ions_left,num_cl_ions_left,&
   !$omp & num_na_ions_right,num_cl_ions_right,crg_ion_left,crg_ion_right)
   do l=1,ubound(ion_serial,1)
      !
      if (coord(3,ion_serial(l))<=param%z_limits(2)) then
         !
         ! This part is for the ions located left of the membrane in z:
         !
         if (unique_charge(charge(ion_serial(l)))>0.0) then
            !
            num_na_ions_left=num_na_ions_left+1
            !
            crg_ion_left=crg_ion_left+unique_charge(charge(ion_serial(l)))
            !
         else
            !
            num_cl_ions_left=num_cl_ions_left+1
            !
            crg_ion_left=crg_ion_left+unique_charge(charge(ion_serial(l)))
            !
         end if
         !
      else if (coord(3,ion_serial(l))>=param%z_limits(3)) then
         !
         ! This part is for the ions located right of the membrane in z:
         !
         if (unique_charge(charge(ion_serial(l)))>0.0) then
            !
            num_na_ions_right=num_na_ions_right+1
            !
            crg_ion_right=crg_ion_right+unique_charge(charge(ion_serial(l)))
            !
         else
            !
            num_cl_ions_right=num_cl_ions_right+1
            !
            crg_ion_right=crg_ion_right+unique_charge(charge(ion_serial(l)))
            !
         end if
         !
      end if
      !
   end do
   !$omp end parallel do
   !
   ! This is the average number of Na ions located inside the left sub-volume of
   ! the box:
   !
   ave(1)=dble(num_na_ions_left)
   !
   ! This is the average number of Cl ions located inside the left sub-volume of
   ! the box:
   !
   ave(2)=dble(num_cl_ions_left)
   !
   ! This is the average number of Na ions located inside the right sub-volume of
   ! the box:
   !
   ave(3)=dble(num_na_ions_right)
   !
   ! This is the average number of Cl ions located inside the right sub-volume of
   ! the box:
   !
   ave(4)=dble(num_cl_ions_right)
   !
   ! Write down the average number of ions located inside each
   ! sub-volume: 
   !
   call save_ave_num_ions_as_dataset('num_ions',group_id,ave)
   !
   ! Save the current number of Monte Carlo steps performed so far:
   !
   call save_actual_mc_step_as_dataset('num_mc_steps',group_id,[0_C_LONG])
   !
   ! Save the total energy and the contributions to the total energy:
   !
   call save_energy_as_dataset('energy',group_id,energy)
   !
   call xtc_out%write(num_atoms,k,time*k,box,coord,1000.0)
   !
   !$omp end critical
   !
   do i=1,param%num_steps
      !
      ! Select an ion to displace:
      !
      j=rand_int(param%num_ions)
      !
      ! Point 'p' to the atom serial number of the ion in the topology
      ! (nullify the pointer before that):
      !
      p=>null()
      !
      p=>ion_serial(j)
      !
      ! Reduce the ion-ion energy by subtracting the contribution of the
      ! ion selected for displacing:
      !
      energy_bak=energy(:)
      !
      tmp=get_ii_e_one(param,coord,j,ion_serial,&
                       lj_e,lj_s,lj_assigned,unique_charge,&
                       charge,num_col)
      !
      energy(2:4)=energy(2:4)-tmp
      !
      ! Reduce the ion-protein energy by the subtracting the contribution of the
      ! ion selected for displacing:
      !
      tmp=get_ip_e_one(param,pos,coord,j,ion_serial,pro_serial,&
                       lj_e,lj_s,lj_assigned,unique_charge,&
                       charge,num_col)
      !
      energy(5:7)=energy(5:7)-tmp
      !
      ! Reduce the ion-electrode energy by subtracting the contribution of the
      ! ion selected for displacing:
      !
      energy(8)=energy(8)-get_ion_el_e(param,coord(:,p),unique_charge(charge(p)))
      !
      ! Proceed with the displacement process.
      !
      ! First, backup in advance the location of the ions:
      !
      pos_bak=pos(p)
      !
      ! and the coordinates:
      !
      coord_bak=coord(:,p)
      !
      ! Then, do the displacement.
      !
      call displacing_ion_ng(param,pos(p),coord(:,p))
      !
      ! Use the helper variable 'flat' to reduce the amount of code for
      ! restoring the previous coordinates, positions in the box, and the
      ! energies in case of rejecting the proposal below:
      !
      flag=.false.
      !
      ! Statistically, a collision between ion and protein atoms is more likely
      ! to happen, than one between ion and ion, since the number of ions is
      ! usually lesser than that of protein atoms. Therefore, check if the
      ! displacement is successful by computing the ion-protein energy
      ! contribution:
      !
      tmp=get_ip_e_one(param,pos,coord,j,ion_serial,pro_serial,&
                       lj_e,lj_s,lj_assigned,unique_charge,&
                       charge,num_col)
      !
      ! Proceed with the process if no ion-protein atom collision is detected:
      !
      if (num_col==0) then
         !
         ! Add to the corresponding energies the contribution of the j-th ion
         ! after the displacement (that compensates the subtraction made above):
         !
         energy(5:7)=energy(5:7)+tmp
         !
         ! Compute the contribution due to the ion-ion interactions between
         ! the displacement:
         !
         tmp=get_ii_e_one(param,coord,j,ion_serial,&
                          lj_e,lj_s,lj_assigned,unique_charge,&
                          charge,num_col)
         !
         ! Proceed if no collision has been detected:
         !
         if (num_col==0) then
            !
            ! Add to the corresponding energies the contribution of the j-th ion
            ! after the displacement (that compensates the subtraction made above):
            !
            energy(2:4)=energy(2:4)+tmp
            !
            ! Compute the contribution of the ion-electrode interactions:
            !
            energy(8)=energy(8)+get_ion_el_e(param,coord(:,p),unique_charge(charge(p)))
            !
            ! Compute the proposed total energy as a sum of the contributions
            ! calculated so far:
            !
            energy(1)=sum(energy(2:8))
            !
            ! Perform the Metropolis-Hastings check:
            !
            delta=energy(1)-energy_bak(1)
            !
            ! Accept implicitly all proposals for which 'delta' < 0. Do treat
            ! explicitly only the proposals for which 'delta' > 0.
            !
            if (delta>0.0) then
               !
               if (delta>8.0) then
                  !
                  ! If 'delta' > 8.0 the result of exp(-delta) is very small number,
                  ! usually very close to the floating point zero. In other words,
                  ! the chance for generating a uniformly distributed random number
                  ! in [0,1), that is less than exp(-delta) when 'delta' > 8.0 is
                  ! negligible. Skipping the exp function evaluation in this
                  ! particular case here makes the simulation faster.
                  !
                  flag=.true.
                  !
               else
                  !
                  ! Metropolis-Hastings criterion.
                  !
                  ! Generate a uniformly distributed random number in [0,1) by
                  ! means of the intrinsic random number generator:
                  !
                  call random_number(dummy)
                  !
                  ! and check if the proposal could be CONDITIONALLY accepted,
                  ! based on the result of 'exp(-delta)<=dummy'.
                  !
                  if (exp(-delta)<=dummy) then
                     !
                     ! That is a negative result. It says that the proposal
                     ! CANNOT be accepted CONDITIONALLY. It have to be
                     ! rejected.
                     !
                     flag=.true.
                     !
                  end if
                  !
               end if
               !
            end if
            !
         else
            !
            flag=.true.
            !
         end if
         !
      else
         !
         flag=.true.
         !
      end if
      !
      if (flag) then
         !
         pos(p)=pos_bak
         !
         coord(:,p)=coord_bak
         !
         energy=energy_bak(:)
         !
      else
         !
         ! Increment the variable that keeps tracking the number of successful
         ! proposals generated so far:
         !
         k=k+1
         !
         !$omp critical
         !
         call update_histogram(param,coord,unique_charge,charge,&
                               ion_serial,hist_p,hist_n)
         !
         !$omp end critical
         !
         crg_ion_left=0.0
         crg_ion_right=0.0
         !
         num_na_ions_left=0
         num_cl_ions_left=0
         !
         num_na_ions_right=0
         num_cl_ions_right=0
         !
         !$omp parallel do reduction(+:num_na_ions_left,num_cl_ions_left,&
         !$omp & num_na_ions_right,num_cl_ions_right,crg_ion_left,crg_ion_right)
         do l=1,ubound(ion_serial,1)
            !
            if (coord(3,ion_serial(l))<=param%z_limits(2)) then
               !
               if (unique_charge(charge(ion_serial(l)))>0.0) then
                  !
                  num_na_ions_left=num_na_ions_left+1
                  !
                  crg_ion_left=crg_ion_left+unique_charge(charge(ion_serial(l)))
                  !
               else
                  !
                  num_cl_ions_left=num_cl_ions_left+1
                  !
                  crg_ion_left=crg_ion_left+unique_charge(charge(ion_serial(l)))
                  !
               end if
               !
            else if (coord(3,ion_serial(l))>=param%z_limits(3)) then
               !
               if (unique_charge(charge(ion_serial(l)))>0.0) then
                  !
                  num_na_ions_right=num_na_ions_right+1
                  !
                  crg_ion_right=crg_ion_right+unique_charge(charge(ion_serial(l)))
                  !
               else
                  !
                  num_cl_ions_right=num_cl_ions_right+1
                  !
                  crg_ion_right=crg_ion_right+unique_charge(charge(ion_serial(l)))
                  !
         end if
         !
            end if
            !
         end do
         !$omp end parallel do
         !
         num_na_left=num_na_left+num_na_ions_left
         num_cl_left=num_cl_left+num_cl_ions_left
         !
         num_na_right=num_na_right+num_na_ions_right
         num_cl_right=num_cl_right+num_cl_ions_right
         !
         if (mod(k,param%freq)==0) then
            !
            ave(1)=dble(num_na_left)/k
            !
            ave(2)=dble(num_cl_left)/k
            !
            ave(3)=dble(num_na_right)/k
            !
            ave(4)=dble(num_cl_right)/k
            !
            ! After making 'freq' successful proposals, write down the current
            ! atomic coordinates, energies, and histograms.
            !
            write(step_num_str,"(I12.12)") i
            !
            write(frame_num_str,"(I12.12)") k
            !
            print *
            write(*,fmt='(A,I12,A,I12,A)')'   Report at MC step  ',i,' (out of ',param%num_steps,' requested)'
            print *
            write(*,fmt='(A,10x,A,3x,I12)')'   Frame step number    ',':',k
            print *
            write(*,fmt='(A,E14.7)') '   Total Potential Energy (in RT) : ',energy(1)
            print *
            print *,'Contributions to the Total Potential Energy (in RT):'
            print *
            write(*,fmt='(A,3(1x,E14.7))') '   E(ion-ion) [SR,LR,LJ]:',energy(2:4)
            write(*,fmt='(A,3(1x,E14.7))') '   E(ion-pro) [SR,LR,LJ]:',energy(5:7)
            write(*,fmt='(A,1(1x,E14.7))') '   E(ion-electrodes)    :',energy(8)
            print *
            print *,'Average number of ions inside the left sub-box:'
            print *
            write(*,fmt='(A4,E14.7,A4,E14.7)') ' NA:',ave(1),' CL:',ave(2)
            print *
            print *,'Average number of ions inside the right sub-box:'
            print *
            write(*,fmt='(A4,E14.7,A4,E14.7)') ' NA:',ave(3),' CL:',ave(4)
            print *
            print *,'---------------------------------------------------------------------'
            !
            !$omp critical
            !
            ! Create a group of data sets for describing each of the recorded simulation frames.
            ! The frame name used in the data sets is taking the step number (that is the value
            ! of 'k' converted into string). Inside the group there are 3 data sets.
            !
            call create_frame_group(param,frame_num_str,file_id,group_id)
            !
            ! This first data set contains the accumulation of positive charge per bin,
            ! normalized with respect to the total positive charge, already stored in the bins:
            !
            if (sum(hist_p%amount)/=0.0_C_DOUBLE) then
               call save_hist_as_dataset('hist_p',group_id,&
                                         hist_p%amount/sum(hist_p%amount)*(param%total_crg(2)*1.0_C_DOUBLE))
            else
               call save_hist_as_dataset('hist_p',group_id,hist_p%amount)
            end if
            !
            ! This second data set contains the accumulation of negative charge per bin,
            ! normalized with respect to the total negative charge, already stored in the bins:
            !
            if (sum(hist_n%amount)/=0.0_C_DOUBLE) then
               call save_hist_as_dataset('hist_n',group_id,&
                                         hist_n%amount/sum(hist_n%amount)*(param%total_crg(1)*1.0_C_DOUBLE))
            else
               call save_hist_as_dataset('hist_n',group_id,hist_n%amount)
            end if
            !
            ! Save the current number of Monte Carlo steps performed so far:
            !
            call save_actual_mc_step_as_dataset('num_mc_steps',group_id,[i*1_C_LONG])
            !
            ! The third data set contains the total energy and its contributions:
            !
            call save_energy_as_dataset('energy',group_id,energy)
            !
            ! Write down the average number of ions located inside each sub-volume: 
            !
            call save_ave_num_ions_as_dataset('num_ions',group_id,ave)
            !
            ! Close the group of sets:
            !
            call close_frame_group(param,frame_num_str,group_id)
            !
            ! Append the atomic coordinates to the XTC trajectory as a new frame:
            !
            call xtc_out%write(num_atoms,k,time*k,box,coord,1000.0)
            !
            !$omp end critical
            !
         end if
         !
      end if
      !
   end do
   !
   ! Close the output HDF5 file.
   !
   !$omp critical
   !
   call close_output_storage(param,file_id)
   !
   ! Close the XTC trajectory file.
   !
   call xtc_out % close
   !
   !$omp end critical
   !
   ! Exit the program by sending '0' as exit status:
   !
   call exit(0)

contains

   subroutine displacing_ion_ng(param,pos,pos_i)
   !
   ! This subroutine displaces a selected ion.
   !
   ! Interface variables:
   !
   type(param_t),intent(in)     :: param
   integer(C_INT),intent(inout) :: pos
   real(C_FLOAT),intent(inout)  :: pos_i(3)
   !
   ! Local variables:
   !
   integer(C_INT)               :: i
   real(C_FLOAT)                :: loc
   real(C_FLOAT)                :: disp(3)
   real(C_FLOAT)                :: dir(3)
   !
   ! Receive the displacement vector from the intrinsic
   ! random number generator:
   !
   call random_number(disp)
   !
   ! Call the intrinsic random number generator again
   ! and obtain a vector of three components. Use the
   ! value of each of them to obtain the direction of
   ! the displacement (forward or backward).
   !
   call random_number(dir)
   !
   do i=1,3
      !
      if (dir(i)<0.5) then
         !
         disp(i)=-disp(i)
         !
      end if
      !
   end do
   !
   ! Scale the displacement using the shortest size
   ! of the simulation box (note that and x and y
   ! sizes have to be equal).
   !
   pos_i=pos_i+disp*param%params_float(1)*param%box(1)
   !
   do i=1,2
      !
      ! Implement the PBC in x and y directions (keep
      ! the ions inside the box after the displacement).
      !
      if (pos_i(i)<0.0) then
         !
         pos_i(i)=pos_i(i)+param%box(i)
         !
      else if (pos_i(i)>=param%box(i)) then
         !
         pos_i(i)=pos_i(i)-param%box(i)
         !
      end if
      !
   end do
   !
   if (param%is_open) then
      !
      ! In this case the membrane is open so the ions can "jump"
      ! through it in both directions and change their hosting
      ! sub-volume.
      !
      if (pos_i(3)>param%z_limits(2).and.pos_i(3)<param%z_limits(3)) then
         !
         call random_number(loc)
         !
         if (loc<0.5) then
            !
            pos_i(3)=pos_i(3)-param%z_scale_l
            !
            pos=0
            !
         else
            !
            pos_i(3)=pos_i(3)+param%z_scale_r
            !
            pos=2
            !
         end if
         !
      else
         !
         if (pos_i(3)<param%z_limits(1)) then
            !
            pos_i(3)=pos_i(3)+param%z_scale_l
            !
         else if (pos_i(3)>param%z_limits(4)) then
            !
            pos_i(3)=pos_i(3)-param%z_scale_r
            !
         end if
         !
      end if
      !
   else
      !
      ! The membrane is closed and no ions can pass through.
      ! So keep the ion inside its original sub-volume.
      !
      if (pos==0) then
         !
         ! If after the displacement the ion is located
         ! outside the left sub-volume, bring it back.
         !
         if (pos_i(3)<param%z_limits(1)) then
            !
            pos_i(3)=pos_i(3)+param%z_scale_l
            !
         else if (pos_i(3)>param%z_limits(2)) then
            !
            pos_i(3)=pos_i(3)-param%z_scale_l
            !
         end if
         !
      else
         !
         ! If after the displacement the ion is located
         ! outside the right sub-volume, bring it back.
         !
         if (pos_i(3)<param%z_limits(3)) then
            !
            pos_i(3)=pos_i(3)+param%z_scale_r
            !
         else if (pos_i(3)>param%z_limits(4)) then
            !
            pos_i(3)=pos_i(3)-param%z_scale_r
            !
         end if
         !
      end if
      !
   end if
   !
   end subroutine displacing_ion_ng


   function rand_int(maxint) result(res)
   !
   ! Interface variables:
   !
   integer(C_INT),intent(in) :: maxint
   integer(C_INT)            :: res
   !
   ! Local variables:
   !
   real(C_FLOAT) :: rnd(1)
   !
   call random_number(rnd)
   !
   res=int(rnd(1)*maxint)+1
   !
   end function rand_int


end program main
