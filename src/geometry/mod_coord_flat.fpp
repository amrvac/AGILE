#:mute
#:include "../mod_gpu_directives.fpp"
#:endmute

#:if COORD == 'flat'

! Flat geometry as default for grmhd
! Currently just a copy of cartfunky
  

!Flat coordinates are the default, shouldnt need any variables
#:def coord_vars() 
  
    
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



  end subroutine read_coord_params


  !=============================================================================

   subroutine get_sqrtgamma_analytic(x,sqrtgamma,is_analytic)
    ${GPU_ROUTINE_SEQ()}$

    ! You can specify sqrtgamma here.
    ! If you don't want to, set is_analytic = .false.
    ! In that case, get_sqrtgamma() will calculate from the metric,
    ! which can be a major slowdown.
    ! init_metric() will set sqrtgamma_is_analytic from the return-value
    ! of "is_analytic".  

    double precision, intent(in)                     :: x(3)
    double precision, intent(out)                    :: sqrtgamma
    logical, optional                                :: is_analytic
    !-----------------------------------------------------------------------------

    if(present(is_analytic)) is_analytic = .false.

  end subroutine get_sqrtgamma_analytic
  !=============================================================================
   subroutine get_alpha(x,alpha,iszero,dalphadj_iszero,dalphadj,jdir)
    ${GPU_ROUTINE_SEQ()}$

    ! get the lapse.  Optional parameter is true if lapse is
    ! identically zero (does not really make sense)
    ! Optional parameters jdir and dalphadj request derivatives
    ! \partial_j \alpha ; j=jdir
    double precision, intent(in)                     :: x(3)
    integer, optional, intent(in)                    :: jdir
    double precision, intent(out)                    :: alpha
    logical, optional, intent(out)                   :: iszero,&
        dalphadj_iszero
    double precision, optional, intent(out)          :: dalphadj
    ! .. local ..
    !-----------------------------------------------------------------------------
    


    alpha = 1.0d0

    if(present(iszero)) iszero = .false.
    if (present(dalphadj_iszero)) dalphadj_iszero = .true.
    if (present(dalphadj)) dalphadj = 0.0d0

  end subroutine get_alpha
  !=============================================================================
   subroutine get_beta(idir,x,beta,iszero,dbetaidj_iszero,dbetaidj,jdir)
    ${GPU_ROUTINE_SEQ()}$


    ! get the (contravariant!!) shift vector.
    ! The optional argument iszero is true if shift-component is 
    ! identically zero.
    ! if requested, dbetaidj is the derivative of the contravariant shift.
    ! \partial_j \beta^i ; i=idir, j=jdir
    integer, intent(in)                      :: idir
    double precision, intent(in)             :: x(3)
    integer, optional, intent(in)            :: jdir
    double precision, intent(out)            :: beta
    logical, optional, intent(out)           :: iszero, dbetaidj_iszero
    double precision, optional, intent(out)  :: dbetaidj
    ! .. local ..
    !-----------------------------------------------------------------------------
    

    beta =0.0d0

    if(present(iszero)) iszero = .true.
    ! \partial_j \beta^i
    if (present(dbetaidj)) dbetaidj = 0.0d0
    if (present(dbetaidj_iszero)) dbetaidj_iszero = .true.

  end subroutine get_beta
  !=============================================================================
  #:if GEOM == 'Cartesian'
   pure subroutine get_g_component(iin,jin,x,g,iszero,dgdk_iszero,dgdk,kdir)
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
      double precision, intent(in)             :: x(3)
      double precision, intent(out)            :: g
      logical, optional, intent(out)           :: iszero, dgdk_iszero
      double precision, optional, intent(out)  :: dgdk
      ! .. local ..
      integer                                  :: i,j
      !-----------------------------------------------------------------------------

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

         g=1.0d0
   
      else
         if(present(iszero)) iszero = .true.

         g = 0.0d0

      end if


      if (present(dgdk)) dgdk = 0.0d0
      if(present(dgdk_iszero)) dgdk_iszero = .true.
      if (present(kdir)) continue

   end subroutine get_g_component
  #:elif GEOM == 'cylindrical'
      pure subroutine get_g_component(iin,jin,x,g,iszero,dgdk_iszero,dgdk,kdir)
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
      double precision, intent(in)             :: x(3)
      double precision, intent(out)            :: g
      logical, optional, intent(out)           :: iszero, dgdk_iszero
      double precision, optional, intent(out)  :: dgdk
      ! .. local ..
      integer                                  :: i,j
      !-----------------------------------------------------------------------------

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

         if (i==3) then
            g=x(1)**2
         else
            g=1.0d0 
         end if
         
      else
         if(present(iszero)) iszero = .true.

         g = 0.0d0

      end if

      if (present(dgdk)) dgdk = 0.0d0
      if (present(dgdk_iszero)) dgdk_iszero = .true.
      if (present(kdir) .and. (present(dgdk_iszero) .or. present(dgdk))) then
         if (i==3 .and. j==3 .and. kdir==1) then
            if (present(dgdk)) dgdk = 2.0d0*x(1)
            if(present(dgdk_iszero)) dgdk_iszero = .false.
         end if
      end if



   end subroutine get_g_component

   #:elif GEOM == 'spherical'
      pure subroutine get_g_component(iin,jin,x,g,iszero,dgdk_iszero,dgdk,kdir)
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
      double precision, intent(in)             :: x(3)
      double precision, intent(out)            :: g
      logical, optional, intent(out)           :: iszero, dgdk_iszero
      double precision, optional, intent(out)  :: dgdk
      ! .. local ..
      integer                                  :: i,j
      !-----------------------------------------------------------------------------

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

         if (i==1) then
            g=1.0d0 
            
         else if (i==2) then
            g=x(1)**2
         else 
            g=x(1)**2*sin(x(2))**2
            
         end if
         
      else
         if(present(iszero)) iszero = .true.

         g = 0.0d0

      end if

      if (present(dgdk)) dgdk = 0.0d0
      if (present(dgdk_iszero)) dgdk_iszero = .true.
      if (present(kdir) .and. (present(dgdk_iszero) .or. present(dgdk))) then
         if (i==2 .and. j==2 .and. kdir==1) then
            if (present(dgdk)) dgdk = 2.0d0*x(1)
            if (present(dgdk_iszero)) dgdk_iszero = .false.

         else if (i==3 .and. j==3 .and. kdir==1) then
            if (present(dgdk)) dgdk = 2.0d0*x(1)*sin(x(2))**2
            if (present(dgdk_iszero)) dgdk_iszero = .false.

         else if (i==3 .and. j==3 .and. kdir==2) then
            if (present(dgdk)) dgdk = 2.0d0*x(1)*sin(x(2))*cos(x(2))
            if (present(dgdk_iszero)) dgdk_iszero = .false.

         end if
      end if



   end subroutine get_g_component



  #:endif



#:enddef

#:endif



