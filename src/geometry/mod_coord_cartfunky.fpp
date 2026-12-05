#:mute
#:include "../mod_gpu_directives.fpp"
#:endmute

#:if COORD == 'cartfunky'

  
#:def coord_vars() 
  character*20, parameter              :: coord="cartfunky"
  logical                        :: init_from_g4 = .false.  ! We don't provide the four-metric

  ! Migrating to have coordinate-specific constants here.

   integer, parameter                   :: ncoordpar = 7
   double precision, public                    :: coordpar(ncoordpar) 
   ${GPU_DECLARE_CREATE('coordpar')}$


    integer,parameter, public                    :: beta1_=1, beta2_=2, beta3_=3, &
       g11_=4, g22_=5, g33_=6, alpha_=7
    ${GPU_DECLARE_COPYIN('beta1_,beta2_,beta3_,g11_,g22_,g33_,alpha_')}$
#:enddef

!   subroutine coord_params_read(files)
!     character(len=*), intent(in) :: files(:)
!     integer                      :: n

!     namelist /coord_list/  beta1, beta2, beta3, g11, g22, g33, alpha

!     do n = 1, size(files)
!        open(unitpar, file=trim(files(n)), status="old")
!        read(unitpar, usr_list, end=111)
! 111    close(unitpar)
!     end do

   !  coordpar(beta1_) = beta1
   !  coordpar(beta2_) = beta2
   !  coordpar(beta3_) = beta3
   !  coordpar(g11_) = g11
   !  coordpar(g22_) = g22
   !  coordpar(g33_) = g33
   !  coordpar(alpha_) = alpha
!   end subroutine coord_params_read

#:def coord_funcs()

  subroutine init_coord()

   coordpar(beta1_) = beta1
   coordpar(beta2_) = beta2
   coordpar(beta3_) = beta3
   coordpar(g11_) = g11
   coordpar(g22_) = g22
   coordpar(g33_) = g33
   coordpar(alpha_) = alpha
   ${GPU_UPDATE_DEVICE('coordpar')}$

  end subroutine init_coord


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


    alpha = coordpar(alpha_)

    if(present(iszero)) iszero = .false.
    if (present(dalphadj_iszero)) dalphadj_iszero = .true.
    if (present(dalphadj)) dalphadj = zero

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

    beta = coordpar(idir)

    if(present(iszero)) iszero = .false.
    ! \partial_j \beta^i
    if (present(dbetaidj)) dbetaidj = 0.0d0
    if (present(dbetaidj_iszero)) dbetaidj_iszero = .true.

  end subroutine get_beta
  !=============================================================================
  subroutine get_g_component(iin,jin,x1,x2,x3,g,iszero,dgdk_iszero,dgdk,kdir)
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
    if(present(dgdk) .and. .not. present(kdir) .or. present(dgdk_iszero) &
       .and. .not. present(kdir)) call mpistop("get_g_component: derivatives &
       requested without &direction or output-slot given.")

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

       g = coordpar(beta3_+i)
 
    else
       if(present(iszero)) iszero = .true.

       g = 0.0d0

    end if


    if (present(dgdk)) dgdk = 0.0d0
    if(present(dgdk_iszero)) dgdk_iszero = .true.

  end subroutine get_g_component
#:enddef

#:endif

