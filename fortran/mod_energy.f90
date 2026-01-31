module mod_energy
    !
    ! Energy and pair-potential routines for the Monte Carlo simulator (ion–ion,
    ! ion–protein, ion–electrode), plus HDF5 export of energy datasets.
    !
    ! Author : Veselin Kolev <vesso.kolev@gmail.com>, <kolev@usc.edu>
    ! Version: 2026013100
    ! Obsoletes: 2018121100
    ! License: GPLv2
    !
    ! ---------------------------------------------------------------------------
    ! Public interface (procedures used by main and other modules)
    ! ---------------------------------------------------------------------------
    !   get_ii_e_tot          : total ion–ion energy (startup/checks)
    !   get_ii_e_one          : ion–ion energy for one ion (per MC step)
    !   get_ip_e_tot          : total ion–protein energy (startup/checks)
    !   get_ip_e_one          : ion–protein energy for one ion (per MC step)
    !   get_iw_e_tot          : total ion–electrode energy (startup/checks)
    !   get_iw_e_one          : ion–electrode energy for one ion
    !   get_ion_el_e          : ion–electrode energy for a single position/charge
    !   save_energy_as_dataset : write energy array to HDF5 group
    ! ---------------------------------------------------------------------------
    !
    ! ---------------------------------------------------------------------------
    ! Private (internal helpers; not part of the module API)
    ! ---------------------------------------------------------------------------
    !   e_lr_one       : long-range (Ewald-like) one-body term
    !   get_pair_e     : single pair energy (Coulomb + LJ)
    !   dist_components: PBC-aware distance vector between two positions
    ! ---------------------------------------------------------------------------
    !
    use iso_c_binding,only:C_INT,C_FLOAT
    use mod_types
    use hdf5
    !
    implicit none
    !
    public :: get_ii_e_tot
    public :: get_ii_e_one
    public :: get_ip_e_tot
    public :: get_ip_e_one
    public :: get_iw_e_tot
    public :: get_iw_e_one
    public :: get_ion_el_e
    public :: save_energy_as_dataset
    !
    private :: e_lr_one
    private :: get_pair_e
    private :: dist_components
    !
contains


    function get_ii_e_tot(param,coord,ion_serial,&
                          lj_e,lj_s,lj_assigned,unique_charge,&
                          charge,num_col) result(res)
    !
    ! Interface variables:
    !
    type(param_t),intent(in)         :: param
    real(C_FLOAT),intent(in)         :: coord(:,:)
    integer(C_INT),intent(in),target :: ion_serial(:)
    real(C_FLOAT),intent(in)         :: lj_e(:)
    real(C_FLOAT),intent(in)         :: lj_s(:)
    integer(C_INT),intent(in)        :: lj_assigned(:)
    real(C_FLOAT),intent(in)         :: unique_charge(:)
    integer(C_INT),intent(in)        :: charge(:)
    integer(C_INT),intent(out)       :: num_col
    real(C_FLOAT)                    :: res(3)
    !
    ! Local variables:
    !
    integer(C_INT)                   :: i
    integer(C_INT)                   :: j
    integer(C_INT),pointer           :: p
    integer(C_INT),pointer           :: q
    real(C_FLOAT)                    :: u_ii_es
    real(C_FLOAT)                    :: u_ii_el
    real(C_FLOAT)                    :: u_ii_lj
    real(C_FLOAT)                    :: tmp(3)
    logical                          :: col
    !
    ! The variable 'num_col' counts the collisions found between the
    ! atoms in the system.
    !
    num_col=0
    !
    ! Initialize the values accumulating the energies:
    !
    u_ii_es=0.0
    u_ii_el=0.0
    u_ii_lj=0.0
    !
    !$omp parallel do private(p,q,tmp,col) reduction(+:u_ii_es) &
    !$omp reduction(+:u_ii_el) reduction(+:u_ii_lj) &
    !$omp reduction(+:num_col)
    !
    do i=1,param%num_ions-1
       !
       p=>null()
       !
       p=>ion_serial(i)
       !
       do j=i+1,param%num_ions
          !
          q=>null()
          !
          q=>ion_serial(j)
          !
          tmp=get_pair_e(param,&
                         coord(:,p),coord(:,q),&
                         lj_e(lj_assigned(p)),&
                         lj_e(lj_assigned(q)),&
                         lj_s(lj_assigned(p)),&
                         lj_s(lj_assigned(q)),&
                         unique_charge(charge(p)),&
                         unique_charge(charge(q)),&
                         .false.,col)
          !
          if (col) then
             !
             num_col=num_col+1
             !
          end if
          !
          u_ii_es=u_ii_es+tmp(1)
          u_ii_el=u_ii_el+tmp(2)
          u_ii_lj=u_ii_lj+tmp(3)
          !
       end do
       !
    end do
    !
    !$omp end parallel do
    !
    res(1)=u_ii_es
    res(2)=u_ii_el/param%box(1)
    res(3)=u_ii_lj
    !
    end function get_ii_e_tot


    function get_ii_e_one(param,coord,k,ion_serial,&
                          lj_e,lj_s,lj_assigned,unique_charge,&
                          charge,num_col) result(res)
    !
    ! The function computes the ion-ion pair interactions a given ion k is
    ! involved in. Single loop over other ions (O(N) instead of O(N^2)).
    !
    type(param_t),intent(in)         :: param
    real(C_FLOAT),intent(in)         :: coord(:,:)
    integer(C_INT),intent(in)        :: k
    integer(C_INT),intent(in),target :: ion_serial(:)
    real(C_FLOAT),intent(in)         :: lj_e(:)
    real(C_FLOAT),intent(in)         :: lj_s(:)
    integer(C_INT),intent(in)        :: lj_assigned(:)
    real(C_FLOAT),intent(in)         :: unique_charge(:)
    integer(C_INT),intent(in)        :: charge(:)
    integer(C_INT),intent(out)       :: num_col
    real(C_FLOAT)                    :: res(3)
    !
    integer(C_INT)                   :: j
    integer(C_INT),pointer           :: p
    integer(C_INT),pointer           :: q
    real(C_FLOAT)                    :: u_ii_es, u_ii_el, u_ii_lj
    real(C_FLOAT)                    :: tmp(3)
    logical                          :: col
    !
    num_col=0
    u_ii_es=0.0
    u_ii_el=0.0
    u_ii_lj=0.0
    p=>ion_serial(k)
    !
    !$omp parallel do private(q,tmp,col) reduction(+:u_ii_es,u_ii_el,u_ii_lj,num_col)
    do j=1,param%num_ions
       if (j==k) cycle
       q=>ion_serial(j)
       tmp=get_pair_e(param,&
                      coord(:,p),coord(:,q),&
                      lj_e(lj_assigned(p)),lj_e(lj_assigned(q)),&
                      lj_s(lj_assigned(p)),lj_s(lj_assigned(q)),&
                      unique_charge(charge(p)),unique_charge(charge(q)),&
                      .false.,col)
       if (col) num_col=num_col+1
       u_ii_es=u_ii_es+tmp(1)
       u_ii_el=u_ii_el+tmp(2)
       u_ii_lj=u_ii_lj+tmp(3)
    end do
    !$omp end parallel do
    !
    res(1)=u_ii_es
    res(2)=u_ii_el/param%box(1)
    res(3)=u_ii_lj
    end function get_ii_e_one


    function get_ip_e_tot(param,pos,coord,ion_serial,pro_serial,&
                          lj_e,lj_s,lj_assigned,unique_charge,&
                          charge,num_col) result(res)
    !
    ! Interface variables:
    !
    type(param_t),intent(in)         :: param
    integer(C_INT),intent(in)        :: pos(:)
    real(C_FLOAT),intent(in)         :: coord(:,:)
    integer(C_INT),intent(in),target :: ion_serial(:)
    integer(C_INT),intent(in),target :: pro_serial(:)
    real(C_FLOAT),intent(in)         :: lj_e(:)
    real(C_FLOAT),intent(in)         :: lj_s(:)
    integer(C_INT),intent(in)        :: lj_assigned(:)
    real(C_FLOAT),intent(in)         :: unique_charge(:)
    integer(C_INT),intent(in)        :: charge(:)
    integer(C_INT),intent(out)       :: num_col
    real(C_FLOAT)                    :: res(3)
    !
    ! Local variables:
    !
    integer(C_INT)                   :: i
    integer(C_INT)                   :: j
    integer(C_INT),pointer           :: p
    integer(C_INT),pointer           :: q
    real(C_FLOAT)                    :: u_ip_es
    real(C_FLOAT)                    :: u_ip_el
    real(C_FLOAT)                    :: u_ip_lj
    real(C_FLOAT)                    :: tmp(3)
    logical                          :: in_mem
    logical                          :: col
    !
    ! The variable 'num_col' counts the collisions found between the
    ! atoms in the system.
    !
    num_col=0
    !
    ! Initialize the values accumulating the energies:
    !
    u_ip_es=0.0
    u_ip_el=0.0
    u_ip_lj=0.0
    !
    !$omp parallel do private(p,q,tmp,in_mem,col) reduction(+:u_ip_es) &
    !$omp reduction(+:u_ip_el) reduction(+:u_ip_lj) &
    !$omp reduction(+:num_col)
    !
    do i=1,param%num_ions
       !
       p=>null()
       !
       p=>ion_serial(i)
       !
       do j=1,param%num_pros
          !
          q=>null()
          !
          q=>pro_serial(j)
          !
          if (pos(p)==1.or.pos(q)==1) then
             !
             ! If any of the atoms is located inside the membrane, then set
             ! 'in_mem' to .true..
             !
             in_mem=.true.
             !
          else
             !
             in_mem=.false.
             !
          end if
          !
          tmp=get_pair_e(param,&
                         coord(:,p),coord(:,q),&
                         lj_e(lj_assigned(p)),lj_e(lj_assigned(q)),&
                         lj_s(lj_assigned(p)),lj_s(lj_assigned(q)),&
                         unique_charge(charge(p)),unique_charge(charge(q)),&
                         in_mem,col)
          !
          if (col) then
             !
             num_col=num_col+1
             !
          end if
          !
          u_ip_es=u_ip_es+tmp(1)
          u_ip_el=u_ip_el+tmp(2)
          u_ip_lj=u_ip_lj+tmp(3)
          !
       end do
       !
    end do
    !
    !$omp end parallel do
    !
    res(1)=u_ip_es
    res(2)=u_ip_el/param%box(1)
    res(3)=u_ip_lj
    !
    end function get_ip_e_tot


    function get_ip_e_one(param,pos,coord,i,ion_serial,pro_serial,&
                          lj_e,lj_s,lj_assigned,unique_charge,&
                          charge,num_col) result(res)
    !
    ! Interface variables:
    !
    type(param_t),intent(in)         :: param
    integer(C_INT),intent(in)        :: pos(:)
    real(C_FLOAT),intent(in)         :: coord(:,:)
    integer(C_INT),intent(in)        :: i
    integer(C_INT),intent(in),target :: ion_serial(:)
    integer(C_INT),intent(in),target :: pro_serial(:)
    real(C_FLOAT),intent(in)         :: lj_e(:)
    real(C_FLOAT),intent(in)         :: lj_s(:)
    integer(C_INT),intent(in)        :: lj_assigned(:)
    real(C_FLOAT),intent(in)         :: unique_charge(:)
    integer(C_INT),intent(in)        :: charge(:)
    integer(C_INT),intent(out)       :: num_col
    real(C_FLOAT)                    :: res(3)
    !
    ! Local variables:
    !
    integer(C_INT)                   :: j
    integer(C_INT),pointer           :: p
    integer(C_INT),pointer           :: q
    real(C_FLOAT)                    :: u_ip_es
    real(C_FLOAT)                    :: u_ip_el
    real(C_FLOAT)                    :: u_ip_lj
    real(C_FLOAT)                    :: tmp(3)
    logical                          :: in_mem
    logical                          :: col
    !
    ! The variable 'num_col' counts the collisions found between the
    ! atoms in the system.
    !
    num_col=0
    !
    ! Initialize the values accumulating the energies:
    !
    u_ip_es=0.0
    u_ip_el=0.0
    u_ip_lj=0.0
    !
    p=>null()
    !
    p=>ion_serial(i)
    !
    !$omp parallel do private(q,tmp,in_mem,col) reduction(+:u_ip_es) &
    !$omp reduction(+:u_ip_el) reduction(+:u_ip_lj) &
    !$omp reduction(+:num_col)
    !
    do j=1,param%num_pros
       !
       q=>null()
       !
       q=>pro_serial(j)
       !
       if (pos(p)==1.or.pos(q)==1) then
          !
          ! If any of the atoms is located inside the membrane, then set
          ! 'in_mem' to .true..
          !
          in_mem=.true.
          !
       else
          !
          in_mem=.false.
          !
       end if
       !
       tmp=get_pair_e(param,&
                      coord(:,p),coord(:,q),&
                      lj_e(lj_assigned(p)),&
                      lj_e(lj_assigned(q)),&
                      lj_s(lj_assigned(p)),&
                      lj_s(lj_assigned(q)),&
                      unique_charge(charge(p)),&
                      unique_charge(charge(q)),&
                      in_mem,col)
       !
       if (col) then
          !
          num_col=num_col+1
          !
       end if
       !
       u_ip_es=u_ip_es+tmp(1)
       u_ip_el=u_ip_el+tmp(2)
       u_ip_lj=u_ip_lj+tmp(3)
       !
    end do
    !
    !$omp end parallel do
    !
    res(1)=u_ip_es
    res(2)=u_ip_el/param%box(1)
    res(3)=u_ip_lj
    !
    end function get_ip_e_one


    function get_iw_e_tot(param,coord,ion_serial,&
                          unique_charge,charge) result(res)
    !
    ! Interface variables:
    !
    type(param_t),intent(in)         :: param
    real(C_FLOAT),intent(in)         :: coord(:,:)
    integer(C_INT),intent(in),target :: ion_serial(:)
    real(C_FLOAT),intent(in)         :: unique_charge(:)
    integer(C_INT),intent(in)        :: charge(:)
    real(C_FLOAT)                    :: res
    !
    ! Local variables:
    !
    integer(C_INT),pointer           :: p
    integer(C_INT)                   :: i
    !
    res=0.0
    !
    !$omp parallel do private(p) reduction(+:res)
    !
    do i=1,param%num_ions
       !
       p=>null()
       !
       p=>ion_serial(i)
       !
       res=res+get_ion_el_e(param,coord(:,p),unique_charge(charge(p)))
       !
    end do
    !
    !$omp end parallel do
    !
    end function get_iw_e_tot


    function get_iw_e_one(param,coord,i,ion_serial,&
                          unique_charge,charge) result(res)
    !
    ! Interface variables:
    !
    type(param_t),intent(in)         :: param
    real(C_FLOAT),intent(in)         :: coord(:,:)
    integer(C_INT),intent(in)        :: i
    integer(C_INT),intent(in),target :: ion_serial(:)
    real(C_FLOAT),intent(in)         :: unique_charge(:)
    integer(C_INT),intent(in)        :: charge(:)
    real(C_FLOAT)                    :: res
    !
    ! Local variables:
    !
    integer(C_INT),pointer           :: p
    !
    res=0.0
    !
    p=>null()
    !
    p=>ion_serial(i)
    !
    res=get_ion_el_e(param,coord(:,p),unique_charge(charge(p)))
    !
    end function get_iw_e_one


    function get_pair_e(param,pos_i,pos_j,lj_e_i,lj_e_j,lj_s_i,&
                        lj_s_j,charge_i,charge_j,in_mem,col) result(res)
    !
    ! Interface variables:
    !
    type(param_t),intent(in)  :: param
    real(C_FLOAT),intent(in)  :: pos_i(3)
    real(C_FLOAT),intent(in)  :: pos_j(3)
    real(C_FLOAT),intent(in)  :: lj_e_i
    real(C_FLOAT),intent(in)  :: lj_e_j
    real(C_FLOAT),intent(in)  :: lj_s_i
    real(C_FLOAT),intent(in)  :: lj_s_j
    real(C_FLOAT),intent(in)  :: charge_i
    real(C_FLOAT),intent(in)  :: charge_j
    logical,intent(in)        :: in_mem
    logical,intent(out)       :: col
    real(C_FLOAT)             :: res(3)
    !
    ! Local variables:
    !
    real(C_FLOAT)             :: d
    real(C_FLOAT)             :: d_e
    real(C_FLOAT)             :: d_s
    real(C_FLOAT)             :: d_d
    real(C_FLOAT)             :: delta(3)
    !
    ! At the beginning let us assume that there is no collision between the
    ! atoms with serial numbers 'i' and 'j' (this hypothesis will undergo an
    ! adjustment later below):
    !
    col=.false.
    !
    ! The vector 'delta' holds components (in x, y, z) of the distance
    ! between the atoms i and j. It is used to compute the square of the
    ! square distance between the atoms, 'd'. The square of the distance is
    ! adopted instead of the distance itself, to reduce the CPU cost. Hence:
    !
    ! d = r(i,j) ** 2
    !
    delta=dist_components(param,pos_i,pos_j)
    !
    d=sum(delta**2)
    !
    if (d>param%params_float(2)) then
       !
       ! The code below is executed only if the square of the distance
       ! between the i-th and j-th atoms is bigger than the input parameter
       ! 'param%params_float(2)'. That parameter is the square of the
       ! minimum critical pair distance between atoms i and j, below which
       ! they collide.
       !
       if (d<param%params_float(3)) then
          !
          ! If the linear distance between two atoms is less than the
          ! value assigned to the parameter 'param%params_float(3)', it
          ! is profitable and realistic to compute the 12-6 LJ pair
          ! potential between those atoms, using the formula:
          !
          ! U(i,j) = epsilon(i,j) * 
          !          ((sigma(i,j)/r(i,j))**12 - (sigma(i,j)/r(i,j))**6)
          !
          ! The expression below (see "d_s") computes sigma as the arithmetic
          ! mean:
          !
          ! sigma(i,j) = (sigma(i) + sigma(j)) / 2
          !
          ! NOTE: In the input all sigma(i) values are already divided by
          !       2 so there is no need to perform a division again when
          !       computing the "d_s" value below:
          !
          d_s=lj_s_i+lj_s_j
          !
          ! The expression below (see "d_e") computes 12-6 LJ epsilon as the
          ! geometric mean:
          !
          ! epsilon(i,j) = sqrt(4 * epsilon(i)) * sqrt(4 * epsilon(j))
          !
          ! NOTE: The function "sqrt" is already applied to all epsilon(i),
          !       as well as every epsilon(i) is multiplied by "sqrt(2)".
          !       Therefore, when computing "d_e" below there is no need
          !       to multiply the result by 4 and invoking "sqrt" again.
          !       That kind of simplification increases the speed.
          !
          ! NOTE: The 12-6 LJ potential is defined here as a dimensionless
          !       one. And therefore epsilon(i) does not have a physical
          !       dimension too. One should multiply the result by RT to
          !       turn in into physical dimensions.
          !
          d_e=lj_e_i*lj_e_j
          !
          ! Let us compute the term (sigma(i,j))/r(i,j))**6 separately to
          ! increase the speed of the computations, and then adding the
          ! obtained number to "d_d". First, assign sigma(i,j)**6 to 'd_d':
          !
          d_d=d_s**6
          !
          ! then divide the result by d**3 = r(i,j)**6 (that obsoletes
          ! calling 'sqrt'):
          !
          d_d=d_d/d**3
          !
          ! Finally, add the conribution U(i,j) to the total 12-6 LJ
          ! potential and note, that the 12-6 LJ potential is defined
          ! here as a dimensionless one.
          !
          res(3)=d_e*(d_d**2-d_d)
          !
       else
          !
          res(3)=0.0
          !
       end if
       !
       ! Use the variable 'd_d' again to store the computed product q_i * q_j:
       !
       d_d=charge_i*charge_j
       !
       ! Compute the direct pair distance, involved in the estimation of the
       ! direct (short-range) Coulomb interactions:
       !
       d=sqrt(d)
       !
       if (in_mem.and.d_d/=0.0) then
          !
          ! If one of the two atoms (ions) is located inside the membrane, the
          ! dielectric permittivity of the medium need to be reduced (in that
          ! case it is not defensible anymore to adopt the permittivity of bulk
          ! water). The reduced (distance-dependent) dielectric permittivity
          ! can be introduced into the code by adopting eq. 18 in:
          !
          ! Schutz, C., Warshel, A. PROTEINS: Structure, Function, and Genetics
          !    44:400-417 (2001)
          !
          ! It reads:
          !
          ! eps = 1 + param%eps0 * (1.0 - exp( - param%eps_decr * d))
          !
          ! Here, 'param%eps0' and 'param%eps_decr' are both input parameters.
          !
          ! Reuse the variables 'd_e' and 'd_s' (anyway, they are already declared
          ! inside the body of this function and free for reinitialisation at this
          ! point). Down below, 'd_e' stores the reduced distance (reduced with
          ! respect to the distance-dependent dielectric permittivity). Also there,
          ! 'd_s' contains the reduction of param%eps with respect to the
          ! distance between the atoms.
          !
          d_e=d*param%eps_decr
          !
          if (d_e>8.0) then
             !
             ! If the argument of the 'exp' function is less than -8.0 it is
             ! pointless to invoke the function for the proximity of its result to
             ! the floating point zero. That helps to reduce the CPU cost of the
             ! computations.
             !
             d_s=1.0+param%eps0
             !
          else
             !
             d_s=1.0+param%eps0*(1.0-exp(-d_e))
             !
          end if
          !
          ! Note that 'charge_i' and 'charge_j' are not the relative charges of
          ! the ions/atoms. Those are charges with dimension 'sqrt(distance)'
          ! and each of them is derived as:
          !
          ! charge_i = charge_i_0*sqrt(f/R/T/param%eps)
          !
          ! where:
          !
          !  -> charge_i_0 is the relative charge of the ion/atom (+1.0 for Na
          !     and -1.0 for CL, for instance)
          !
          !  -> f = 138935.45838031892 J.nm/mol (this contant helps to compute
          !     the Coulomb interaction as:
          !
          !     U(i,j) = f * charge_i_0 * charge_j_0 / r
          !
          !  -> R = 8.3144598 J/mol/K
          !
          !  -> T is the thermodynamic temperature (in K, usually 298.15K)
          !
          !  -> param%eps is the relative dielectric permittivity of the water
          !     (usually a value close to 80 and it is an input parameter).
          !
          ! To involve the distance-dependent dielectric permittivity from
          ! above, one need to re-compute 'd_d' as:
          !
          d_d=d_d*param%eps/d_s
          !
       end if
       !
       ! Compute the total Coulomb pair potential as a sum of the direct (short
       ! range) and indirect (long range) interactiobns. Note that the physical
       ! dimension of the charges used in this subroutine is in sqrt(length) units,
       ! because the potential here does not have physical dimension. To
       ! assign a dimension to the potential, its value have to be multiplied
       ! by RT.
       !
       ! Bellow:
       !
       ! - res(1) - stores the direct (short-range) interaction potential.
       !
       ! - res(2) - stores the non-direct (long-range, over the periodic images)
       !            interaction
       !
       res(1)=0.0
       !
       res(2)=0.0
       !
       ! It is worth to compute any of those potentials only if d_d != 0.0!
       !
       if (d_d/=0.0) then
           !
           res(1)=d_d/d
           !
           res(2)=e_lr_one(param,d_d,delta(3),param%box(1))
           !
       end if
       !
    else
       !
       ! If a collision is found, set 'col' to .true. and nullify all
       ! contributions to the total potential:
       !
       col=.true.
       !
       res=0.0
       !
    end if
    !
    end function get_pair_e


    function get_ion_el_e(param,pos_i,charge_i) result(res)
    !
    ! Computes the energy of interaction between a charged atom
    ! and charged plane (the result is in RT units - multiply it
    ! by RT to get the energy in absolute units).
    !
    ! The function is taken from eq. 11 in:
    !
    ! http://dx.doi.org/10.1063/1.477342
    !
    ! Down below:
    !
    ! (1) pos_i is the position of the charged atom within the
    !     simulation box volume. It is presumed in advance that
    !     the left electrode is at z = 0 and the right one is
    !     at z = param%box(3). Those electrodes shape the box
    !     volume in z. Therefore the possible position of the
    !     charged atom have to be in 0 < pos_i(3) < param%box(3)
    !     to match the format of eq. 11 (see DOI above).
    !
    ! (2) charge_i is the charge on the atom. Note that the
    !     charges of the left and right electrodes are given
    !     below as param%charge_on_el(1) and param%charge_on_el(2).
    !
    ! Interface variables:
    !
    type(param_t),intent(in) :: param
    real(C_FLOAT),intent(in) :: pos_i(3)
    real(C_FLOAT),intent(in) :: charge_i
    real(C_FLOAT)            :: res
    !
    ! Local variables:
    !
    real(C_FLOAT)            :: z
    !
    z=abs(pos_i(3))
    !
    res=charge_i*(param%charge_on_el(1)*z+&
                  param%charge_on_el(2)*(param%box(3)-z))
    !
    end function get_ion_el_e


    function e_lr_one(param,Q,z,L) result(res)
    !
    ! This function combines eqs. 1, 4, 5, and 7 from:
    !
    ! http://dx.doi.org/10.1063/1.477342
    !
    ! to compute the long range interactions between pair of charged
    ! atoms.
    !
    ! It is private to this module and its goal is to be a helper for
    ! computing the long-range ion-ion interactions in case of PBC and
    ! confined system.
    !
    ! Important notes:
    !
    !    (1) The value of z is the absolute value of the distance
    !        between the ions in the direction parallel to the normal
    !        vector of the electrodes (or walls) which confine the
    !        system.
    !
    !    (2) Q is the product of the charges q_i and q_j
    !
    !    (3) The intersection of the box perpendicular to z-axis is
    !        L x L
    !
    ! WARNING! Do not forget to dividide the result of this function by
    !          param%box(1) when computing the sum of all pair contributions!
    !
    ! Interface variables:
    !
    type(param_t),intent(in) :: param
    real(C_FLOAT),intent(in) :: Q
    real(C_FLOAT),intent(in) :: z
    real(C_FLOAT),intent(in) :: L
    real(C_FLOAT) :: res
    !
    ! Local variables:
    !
    real(C_FLOAT)            :: z_div_L_sqr
    real(C_FLOAT)            :: gamma_
    real(C_FLOAT)            :: r1
    real(C_FLOAT)            :: r2
    !
    z_div_L_sqr=(z/L)**2
    !
    r1=sqrt(0.50+z_div_L_sqr)
    !
    r2=sqrt(0.25+z_div_L_sqr)
    !
    gamma_=param%m_4_div_L*z
    !
    res=-Q*(4*log((0.5+r1)/r2)+gamma_*atan(gamma_*r1))
    !
    end function e_lr_one


    function dist_components(param,pos_i,pos_j) result(res)
    !
    ! Computes the components of the distance vector connecting
    ! 3D vectors 'pos_i' and 'pos_j', with respect to PBC and the
    ! sumulation box size. Here the PBC are respected only in
    ! x and y directions.
    !
    ! Interface parameters:
    !
    type(param_t),intent(in) :: param
    real(C_FLOAT),intent(in) :: pos_i(3)
    real(C_FLOAT),intent(in) :: pos_j(3)
    real(C_FLOAT) :: res(3)
    !
    ! Local variables:
    !
    integer(C_INT) :: i
    !
    res=abs(pos_i-pos_j)
    !
    ! Ciompute the distance with respect to PBC only in x an y (if you wanna
    ! include by any chance the z-direction, set i to change from 1 to 3):
    !
    do i=1,2
       !
       if (res(i)>=param%box_h(i)) then
          !
          ! If the distance in the diven direction is greater than the half of
          ! the box length in that direction, subtract the distance from the
          ! box length:
          !
          res(i)=param%box(i)-res(i)
          !
       end if
       !
    end do
    !
    end function dist_components


    subroutine save_energy_as_dataset(dset_name,group_id,energy)
    !
    ! Stores the potential energy as HDF5 data set. The HDF5 groups
    ! and data sets appending to the output HDF5 storage are handled
    ! primarily by the subroutines in the modules 'mod_hdf5.f90'.
    !
    ! Interface variables:
    !
    character(len=*),intent(in) :: dset_name
    integer(HID_T),intent(in)   :: group_id
    real(C_FLOAT),intent(in)    :: energy(:)
    !
    ! Local variables:
    !
    integer(C_INT)              :: error
    integer(HID_T)              :: dset_id
    integer(HID_T)              :: dspace_id
    integer(HSIZE_T)            :: data_dims(1)
    !
    ! Create the data space to save the energies.
    !
    data_dims=ubound(energy,1)
    !
    call h5screate_simple_f(1,data_dims,dspace_id,error)
    !
    ! Create the dataset with default properties.
    !
    call h5dcreate_f(group_id,trim(adjustl(dset_name)),H5T_NATIVE_REAL,&
                     dspace_id,dset_id,error)
    !
    ! Write the dataset.
    !
    call h5dwrite_f(dset_id,H5T_NATIVE_REAL,energy,data_dims,error)
    !
    ! Close the access to the data set:
    !
    call h5dclose_f(dset_id,error)
    !
    ! Dispose the data space:
    !
    call h5sclose_f(dspace_id,error)
    !
    end subroutine save_energy_as_dataset


end module mod_energy
