#:mute
#:include "../mod_gpu_directives.fpp"
#:endmute

#:if COORD == 'cartfunky'

  
#:def coord_vars() 
  character*20                   :: coordinates
  logical                        :: init_from_g4 = .false.  ! We don't provide the four-metric

  ! Constant 3+1 metric of 'cartfunky', set in &coord_list (read by
  ! init_coord). The defaults are flat space in Cartesian coordinates.
  !> Lapse alpha
  double precision, public :: coord_alpha = 1.0d0
  !> Contravariant shift vector beta^i
  double precision, public :: coord_beta1 = 0.0d0
  double precision, public :: coord_beta2 = 0.0d0
  double precision, public :: coord_beta3 = 0.0d0
  !> Diagonal of the spatial metric gamma_ii (the off-diagonal elements are zero)
  double precision, public :: coord_g11 = 1.0d0
  double precision, public :: coord_g22 = 1.0d0
  double precision, public :: coord_g33 = 1.0d0
  ${GPU_DECLARE_CREATE('coord_alpha, coord_beta1, coord_beta2, coord_beta3')}$
  ${GPU_DECLARE_CREATE('coord_g11, coord_g22, coord_g33')}$

    
#:enddef



#:def coord_funcs()

  subroutine init_coord()
    use mod_global_parameters, only: par_files

    call read_coord_params(par_files)

  end subroutine init_coord
  !=============================================================================
  !> Read &coord_list from the par files and copy the metric to the device.
  !> Parameters not given keep their defaults (flat space).
  subroutine read_coord_params(files)
    use mod_global_parameters, only: unitpar
    character(len=*), intent(in) :: files(:)
    integer                      :: n

    namelist /coord_list/ coord_alpha, coord_beta1, coord_beta2, coord_beta3, &
       coord_g11, coord_g22, coord_g33

    do n = 1, size(files)
       open(unitpar, file=trim(files(n)), status="old")
       read(unitpar, coord_list, end=111)
111    close(unitpar)
    end do

    if (coord_alpha <= 0.0d0) call mpistop("coord_list: coord_alpha must be positive")
    if (coord_g11 <= 0.0d0 .or. coord_g22 <= 0.0d0 .or. coord_g33 <= 0.0d0) &
       call mpistop("coord_list: coord_g11, coord_g22, coord_g33 must be positive")

    ${GPU_UPDATE_DEVICE('coord_alpha, coord_beta1, coord_beta2, coord_beta3')}$
    ${GPU_UPDATE_DEVICE('coord_g11, coord_g22, coord_g33')}$

  end subroutine read_coord_params


  !=============================================================================

   subroutine get_sqrtgamma_analytic(x1,x2,x3,sqrtgamma,is_analytic)
    ${GPU_ROUTINE_SEQ()}$

    ! You can specify sqrtgamma here.
    ! If you don't want to, set is_analytic = .false.
    ! In that case, get_sqrtgamma() will calculate from the metric,
    ! which can be a major slowdown.
    ! init_metric() will set sqrtgamma_is_analytic from the return-value
    ! of "is_analytic".  

    double precision, intent(in)                     :: x1,x2,x3
    double precision, intent(out)                    :: sqrtgamma
    logical, optional                                :: is_analytic
    !-----------------------------------------------------------------------------

    if(present(is_analytic)) is_analytic = .false.

  end subroutine get_sqrtgamma_analytic
  !=============================================================================
   subroutine get_alpha(x1,x2,x3,alpha,iszero,dalphadj_iszero,dalphadj,jdir)
    ${GPU_ROUTINE_SEQ()}$

    ! get the lapse.  Optional parameter is true if lapse is
    ! identically zero (does not really make sense)
    ! Optional parameters jdir and dalphadj request derivatives
    ! \partial_j \alpha ; j=jdir
    double precision, intent(in)                     :: x1,x2,x3
    integer, optional, intent(in)                    :: jdir
    double precision, intent(out)                    :: alpha
    logical, optional, intent(out)                   :: iszero,&
        dalphadj_iszero
    double precision, optional, intent(out)          :: dalphadj
    ! .. local ..
    !-----------------------------------------------------------------------------
    if(present(dalphadj) .and. .not. present(jdir) .or. present&
       (dalphadj_iszero) .and. .not. present(jdir)) call mpistop("get_alpha: &
       derivatives requested without direction or output-slot given.")


    alpha = coord_alpha

    if(present(iszero)) iszero = .false.
    if (present(dalphadj_iszero)) dalphadj_iszero = .true.
    if (present(dalphadj)) dalphadj = 0.0d0

  end subroutine get_alpha
  !=============================================================================
   subroutine get_beta(idir,x1,x2,x3,beta,iszero,dbetaidj_iszero,dbetaidj,jdir)
    ${GPU_ROUTINE_SEQ()}$


    ! get the (contravariant!!) shift vector.
    ! The optional argument iszero is true if shift-component is 
    ! identically zero.
    ! if requested, dbetaidj is the derivative of the contravariant shift.
    ! \partial_j \beta^i ; i=idir, j=jdir
    integer, intent(in)                      :: idir
    double precision, intent(in)             :: x1,x2,x3
    integer, optional, intent(in)            :: jdir
    double precision, intent(out)            :: beta
    logical, optional, intent(out)           :: iszero, dbetaidj_iszero
    double precision, optional, intent(out)  :: dbetaidj
    ! .. local ..
    !-----------------------------------------------------------------------------
    if(present(dbetaidj) .and. .not. present(jdir) .or. present&
       (dbetaidj_iszero) .and. .not. present(jdir)) call mpistop("get_beta: &
       derivatives requested &without direction or output-slot given.")

    select case (idir)
    case (1)
       beta = coord_beta1
    case (2)
       beta = coord_beta2
    case default
       beta = coord_beta3
    end select

    if(present(iszero)) iszero = .false.
    ! \partial_j \beta^i
    if (present(dbetaidj)) dbetaidj = 0.0d0
    if (present(dbetaidj_iszero)) dbetaidj_iszero = .true.

  end subroutine get_beta
  !=============================================================================
pure subroutine get_g_component(iin,jin,x1,x2,x3,g,iszero,dgdk_iszero,dgdk,kdir)
    ${GPU_ROUTINE_SEQ()}$

    ! This is at the heart of the scheme: Set the (spatial) metric components here
    ! and only here...
    ! Indices of the metric are down (covariant) g_{ij}
    ! The optional argument iszero is true if the element is identically zero
    ! The optional arguments dgdk and kdir request derivatives of the metric
    ! \partial_k g_{ij} ; i=iin, j=jin, k=kdir
    ! The optional argument dgdk_iszero
    integer, intent(in)                      :: iin,jin
    integer, optional, intent(in)            :: kdir
    double precision, intent(in)             :: x1,x2,x3
    double precision, intent(out)            :: g
    logical, optional, intent(out)           :: iszero, dgdk_iszero
    double precision, optional, intent(out)  :: dgdk
    ! .. local ..
    integer                                  :: i,j
    !-----------------------------------------------------------------------------
    !if(present(dgdk) .and. .not. present(kdir) .or. present(dgdk_iszero) &
    !   .and. .not. present(kdir)) call mpistop("get_g_component: derivatives &
    !  requested without &direction or output-slot given.")

    ! metric is symmetric: swap indices if needed:
    ! User needs only to provide values for i<=j (upper triangle).  
    if (iin>jin) then
       i=jin; j=iin
    else
       i=iin; j=jin
    end if

    ! Diagonal unity
    if (i==j) then
       if(present(iszero)) iszero = .false.

       select case (i)
       case (1)
          g = coord_g11
       case (2)
          g = coord_g22
       case default
          g = coord_g33
       end select
 
    else
       if(present(iszero)) iszero = .true.

       g = 0.0d0

    end if


    if (present(dgdk)) dgdk = 0.0d0
    if(present(dgdk_iszero)) dgdk_iszero = .true.
    if (present(kdir)) continue

  end subroutine get_g_component
#:enddef

#:endif

