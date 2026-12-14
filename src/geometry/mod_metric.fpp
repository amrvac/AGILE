
#:mute
#:include "../mod_gpu_directives.fpp"
#:include "mod_coord_templates.fpp"
#:endmute


!=============================================================================
!
! Metric and geometry for general covariant coordinates.
! To use, set the 'typecoord' keyword to a string containting 'covariant'.  
! The metric is initialised by providing values for alpha, shift-beta and 
! the spatial part of the metric.
! 
! For the dynamics, the metric is assumed to be of the form
! ds^2 = (-\alpha^2+\beta_i \beta^i)dt^2 + 2 \beta_i dt dx^i + \gamma_{ij} dx^i dx^j
! where \beta_i = \gamma_{ij}beta^j.  
! See e.g. the book of Alcubierre, Introduction to 3+1 Numerical Relativity (2008)
! Chapter 2.2
!
! The Valencia forumation is used for the evolution with first class citizens:
! Spatial metric \gamma_{ij}
! Lapse function \alpha
! Contravariant shift vector \beta^i
! and their spatial partial derivatives.  
! 
! It is also possible to initialise the four-metric first and the code will
! automatically obtain lapse alpha and shift beta which are needed for the
! dynamical evolution.
! To do so, set init_from_g4 = .true. in your corresponding mod_coord_ file.
! 
! In the rest of the code, the metric is available via the pointer myM
! or via the geometry datastructure.
! 
! For the definition of the datastructure see 'mod_physicaldata.t'.
! 2014-03-23 by Oliver Porth
! 
!=============================================================================
module mod_metric
  use mod_comm_lib, only: mpistop
  use mod_global_parameters
  implicit none

  integer                      :: nnonzero_metric !number of non-zero elements in four-metric
  integer                         :: nnonzero_beta !number of non-zero elements in contravariant shift
  integer                         :: nnonzero_dalphadj !number of non-zero elements in lapse-derivatives  
  integer                         :: nnonzero_dbetaidj !number of non-zero elements in shift-derivatives  
  integer                         :: nnonzero_dgdk !number of non-zero elements in metric-derivatives
  logical ,dimension(0:3,0:3) :: g_is_zero       ! four-metric
  logical ,dimension(1:3)       :: beta_is_zero !contravariant part, not in metric
  logical ,dimension(1:3,1:3,1:3) :: dgdk_is_zero !partial derivatives of three-metric
  logical ,dimension(1:3)       :: dalphadj_is_zero !partial derivatives of lapse
  logical ,dimension(1:3,1:3) :: dbetaidj_is_zero !partial derivatives of shift 
  logical                         :: space_is_diagonal,&
      sqrtgamma_is_analytic



  !=============================================================================
  ! Metric components for Cartesian coordinates -coord=cart
  ! This file is included by the preprocessor in mod_metric.t
  ! It will be part of the module mod_metric.
  !  
  ! Oliver Porth
  ! 28.06.2016
  !=============================================================================
  
   @:coord_vars()

contains
!=============================================================================

  @:coord_funcs()

  !=============================================================================
  !> Spatial metric gamma_ij at a point as a full symmetric 3x3 matrix.
  subroutine get_gamma_matrix(x,g)
    ${GPU_ROUTINE_SEQ()}$
    double precision, intent(in)  :: x(3)
    double precision, intent(out) :: g(3,3)
    ! .. local ..
    integer                       :: i,j
    !-----------------------------------------------------------------------------

    do j=1,3
       do i=1,j
          call get_g_component(i,j,x,g(i,j))
          g(j,i) = g(i,j)
       end do
    end do

  end subroutine get_gamma_matrix
  !=============================================================================
  !> Inverse and determinant of a symmetric 3x3 matrix, via the adjugate.
  !> No pivoting, no work arrays and no failure path, so it is device-safe.
  !> A singular matrix gives Inf/NaN rather than stopping.
  pure subroutine invert_sym3(g,ginv,det)
    ${GPU_ROUTINE_SEQ()}$
    double precision, intent(in)  :: g(3,3)
    double precision, intent(out) :: ginv(3,3), det
    ! .. local ..
    double precision              :: c11,c12,c13,c22,c23,c33, idet
    !-----------------------------------------------------------------------------

    ! cofactors (the matrix is symmetric, so the adjugate is too)
    c11 = g(2,2)*g(3,3) - g(2,3)*g(2,3)
    c12 = g(1,3)*g(2,3) - g(1,2)*g(3,3)
    c13 = g(1,2)*g(2,3) - g(1,3)*g(2,2)
    c22 = g(1,1)*g(3,3) - g(1,3)*g(1,3)
    c23 = g(1,2)*g(1,3) - g(1,1)*g(2,3)
    c33 = g(1,1)*g(2,2) - g(1,2)*g(1,2)

    det  = g(1,1)*c11 + g(1,2)*c12 + g(1,3)*c13
    idet = 1.0d0/det

    ginv(1,1) = c11*idet
    ginv(2,2) = c22*idet
    ginv(3,3) = c33*idet
    ginv(1,2) = c12*idet
    ginv(2,1) = ginv(1,2)
    ginv(1,3) = c13*idet
    ginv(3,1) = ginv(1,3)
    ginv(2,3) = c23*idet
    ginv(3,2) = ginv(2,3)

  end subroutine invert_sym3
  !=============================================================================
  !> Full inverse spatial metric gamma^ij and, optionally, sqrt(gamma) at a
  !> point.
  subroutine get_gammainv_matrix(x,ginv,sqrtgamma)
    ${GPU_ROUTINE_SEQ()}$
    double precision, intent(in)            :: x(3)
    double precision, intent(out)           :: ginv(3,3)
    double precision, optional, intent(out) :: sqrtgamma
    ! .. local ..
    double precision                        :: g(3,3), det
    !-----------------------------------------------------------------------------

    call get_gamma_matrix(x,g)
    call invert_sym3(g,ginv,det)
    if (present(sqrtgamma)) sqrtgamma = sqrt(det)

  end subroutine get_gammainv_matrix
  !=============================================================================
  subroutine get_sqrtgamma_numerical(x,sqrtgamma)
         ${GPU_ROUTINE_SEQ()}$
         double precision, intent(in)            :: x(3)
         double precision,  intent(out) :: sqrtgamma
         double precision                       :: g(3,3)
         double precision              :: c11,c12,c13

         call get_gamma_matrix(x, g)


         c11 = g(2,2)*g(3,3) - g(2,3)*g(2,3)
         c12 = g(1,3)*g(2,3) - g(1,2)*g(3,3)
         c13 = g(1,2)*g(2,3) - g(1,3)*g(2,2)

         sqrtgamma =  g(1,1)*c11 + g(1,2)*c12 + g(1,3)*c13

         sqrtgamma = sqrt(sqrtgamma)

         end subroutine get_sqrtgamma_numerical


   subroutine get_sqrtgamma(x, sqrtgamma)
      ${GPU_ROUTINE_SEQ()}$
      double precision, intent(in)  :: x(3)
      double precision, intent(out) :: sqrtgamma

      if (sqrtgamma_is_analytic) then
         call get_sqrtgamma_analytic(x,sqrtgamma)
      else
         call get_sqrtgamma_numerical(x,sqrtgamma)
      end if

   end subroutine get_sqrtgamma

  subroutine get_gammainv_component_numerical(iin,jin,x,ginv,iszero,&
     dginvdk_iszero,dginvdk,kdir)
    ${GPU_ROUTINE_SEQ()}$
    ! One component gamma^{iin,jin} of the inverse spatial metric and, on
    ! request, its derivative d_k gamma^{ij} (k = kdir, which must then be
    ! given).

    integer, intent(in)                      :: iin,jin
    integer, optional, intent(in)            :: kdir
    double precision, intent(in)             :: x(3)
    double precision, intent(out)            :: ginv
    logical, optional, intent(out)           :: iszero, dginvdk_iszero
    double precision, optional, intent(out)  :: dginvdk
    ! .. local ..
    double precision                         :: gi(3,3), dummy, dg
    integer                                  :: l, m
    !-----------------------------------------------------------------------------

    call get_gammainv_matrix(x,gi)
    ginv = gi(iin,jin)

    if (present(iszero)) iszero = .false. !At least we cant tell with certainty
    if (present(dginvdk_iszero)) dginvdk_iszero = .false. !At least we cant tell with certainty

   !  if (present(dginvdk)) then
   !     ! d_k gamma^{ij} = - gamma^{il} (d_k gamma_{lm}) gamma^{mj}
   !     dginvdk = 0.0d0
   !     do m=1,3
   !        do l=1,3
   !           call get_g_component(l,m,x1,x2,x3,dummy,dgdk=dg,kdir=kdir)
   !           dginvdk = dginvdk - gi(iin,l)*dg*gi(m,jin)
   !        end do
   !     end do
   !  end if

  end subroutine get_gammainv_component_numerical
  !=============================================================================

  subroutine init_metric()
    
    ! .. local ..
    integer                            :: i,j,k,inonzero
    double precision                   :: dummy
    double precision                   :: x(3)
    !-----------------------------------------------------------------------------
   
    x=[0.0d0, 0.0d0, 0.0d0]

    ! Initialize the auxiliary subroutines (better strategy):
    call init_coord()

    ! Check if we want to use analytic expression for determinant:
    call get_sqrtgamma_analytic(x,dummy,&
       is_analytic=sqrtgamma_is_analytic)
    
    ! Check which components from the spatial part are identical zero:
    do j=1,3
       do i=1,3
          call get_g_component(i,j,x,dummy,iszero&
             =g_is_zero(i,j))
       end do
    end do

    ! Time component 00 cannot be zero:
    g_is_zero(0,0) = .false.

    ! Contravariant shifts:
    inonzero = 0
    do i=1,3
       call get_beta(i,x,dummy,beta_is_zero(i))
       if (.not.beta_is_zero(i)) inonzero = inonzero+1
    end do
    nnonzero_beta = inonzero

    ! Time-space components elements of metric
    ! Check if lowering beta would still result in zero:
    do i=1,3
       g_is_zero(0,i) = .true.
       do j=1,3
          if ( .not.(g_is_zero(i,j) .or. beta_is_zero(j)) ) then
             g_is_zero(0,i) = .false.
          end if
       end do
       g_is_zero(i,0) = g_is_zero(0,i)
    end do
       

    ! Check if space is diagonal and set the flag
    ! also count the number of non-zero elements
    space_is_diagonal = .true.
    inonzero = 0
    do j=0,3
       do i=0,3
          if (.not.g_is_zero(i,j)) inonzero = inonzero + 1
          if (i.eq.j .or. i.eq.0 .or. j.eq.0) cycle
          space_is_diagonal = space_is_diagonal .and. g_is_zero(i,j)
       end do
    end do
    nnonzero_metric = inonzero
    
    ! Derivatives of lapse:
    inonzero = 0
    do j=1,3
       call get_alpha(x,dummy,dalphadj_iszero&
          =dalphadj_is_zero(j),jdir=j)
       if (.not. dalphadj_is_zero(j)) inonzero = inonzero + 1
    end do
    nnonzero_dalphadj = inonzero
    
    ! Derivatives of shift:
    inonzero = 0
    do j=1,3
       do i=1,3
          call get_beta(i,x,dummy,dbetaidj_iszero&
             =dbetaidj_is_zero(i,j),jdir=j)
          if (.not. dbetaidj_is_zero(i,j)) inonzero = inonzero + 1
       end do
    end do
    nnonzero_dbetaidj = inonzero
    
    ! Derivatives of three-metric:
    inonzero = 0
    do k=1,3
       do j=1,3
          do i=1,3
             call get_g_component(i,j,x,dummy,&
                dgdk_iszero=dgdk_is_zero(i,j,k),kdir=k)
             if (.not. dgdk_is_zero(i,j,k)) inonzero = inonzero + 1
          end do
       end do
    end do
    nnonzero_dgdk = inonzero
        
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!! Done collecting information on spacetime !!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   !  if (mype==0) print*,'-----------------------------------------------------------------------------'
   !  if (mype==0) write(*,*) 'Initialised Meta-info on metric:'
   !  if (mype==0) print*,'-----------------------------------------'
   !  if (mype==0) write(*,*) 'Using ', trim(coordinates), ' coordinates'
   !  if (mype==0 .and. space_is_diagonal) write(*,*) 'Space is diagonal'
   !  if (mype==0 .and. .not.space_is_diagonal) write(*,*) &
   !     'Space is non-diagonal'
   !  if (mype==0) write(*,*) 'Sqrt(gamma) is analytic:', &
   !     sqrtgamma_is_analytic
   
   !  ! print the shape of the metric to screen:
   !  if (mype==0) then
   !     print*,'-----------------------------------------'
   !     write(*,*) 'These metric elements are zero:'
   !     do i=0,3
   !        write(*,*) g_is_zero(i,:)
   !     end do
   !     write(*,*) 'Number of non-zero elements:', nnonzero_metric
   !  end if
    
   !  ! print the shape of the contravariant shift to screen:
   !  if (mype==0) then
   !     print*,'-----------------------------------------'
   !     write(*,*) 'These shift-components are zero:'
   !     write(*,*) beta_is_zero(:)
   !     write(*,*) 'Number of non-zero elements:', nnonzero_beta
   !  end if

   !  ! print the shape of the metric derivatives to screen:
   !  if (mype==0) then
   !     print*,'-----------------------------------------'
   !     write(*,*) 'These components of the metric derivative DgijDk are zero:'
   !     do k=1,3
   !     print*,'-----------'
   !     write(*,*) 'k=',k
   !        do i=1,3
   !           write(*,*) dgdk_is_zero(i,:,k)
   !        end do
   !     end do
   !     print*,'-----------'
   !     write(*,*) 'Number of non-zero elements:', nnonzero_dgdk
   !  end if

   !  ! print the shape of the shift derivatives:
   !  if (mype==0) then
   !     print*,'-----------------------------------------'
   !     write(*,*) 'These elements of shift derivatives dbetaidj are zero:'
   !     do i=1,3
   !        write(*,*) dbetaidj_is_zero(i,:)
   !     end do
   !     write(*,*) 'Number of non-zero elements:', nnonzero_dbetaidj
   !  end if

   !  if (mype==0) then
   !     print*,'-----------------------------------------'
   !     write(*,*) 'These elements of the lapse derivative dalphadj are zero:'
   !     write(*,*) dalphadj_is_zero(:)
   !     write(*,*) 'Number of non-zero elements:', nnonzero_dalphadj
   !  end if

   !  if (mype==0) print*,'-----------------------------------------------------------------------------'
    
  end subroutine init_metric
  !=============================================================================
  
  subroutine raise3_point(x,d,u)
   ${GPU_ROUTINE_SEQ()}$
    ! Takes a covariant three-vector at coordinate x^D with ndir components d (stands for down)
    ! and returns the contravariant one u with ndir components (u stands for up)
    ! This is for pointwise-values!

    double precision, dimension(1:3), intent(in)    :: d, x
    double precision, dimension(1:3), intent(out)   :: u

    ! .. local ..
    double precision, dimension(1:3,1:3)            :: gammainv
    integer                                 :: i, j
    !-----------------------------------------------------------------------------

    call get_gammainv_matrix(x,gammainv)

    ! raise:

    if (space_is_diagonal) then
       
       do i=1,3
          u(i) = gammainv(i,i) * d(i)
       end do

    else

       u = 0.0d0
       do i=1,3
          do j=1,3
             u(i) = u(i) + gammainv(i,j) * d(j)
          end do
       end do

    end if
 
  end subroutine raise3_point


 pure  subroutine lower3_point(x,u,d)
         ${GPU_ROUTINE_SEQ()}$
        ! Takes a contravariant three-vector at coordinate x^D with ndir components u (stands for up)
        ! and returns the covariant one d with ndir components (d stands for down)
        ! This is for pointwise-values!

        double precision, dimension(1:3), intent(in)    :: u, x
        double precision, dimension(1:3), intent(out)   :: d

        ! .. local ..
        double precision                                :: g
        integer                                         :: i, j
        !-----------------------------------------------------------------------------


        d=0.0d0

        !diagonal component
        
        do i=1,3
            call get_g_component(i,i,x,g)
            d(i) = g * u(i)
        end do

        if (.not. space_is_diagonal) then
            if (.not. g_is_zero(1,2)) then
                call get_g_component(1,2, x, g)
                d(1) = d(1) + g*u(2)
                d(2) = d(2) + g*u(1)
            endif
            if (.not. g_is_zero(1,3)) then
                call get_g_component(1,3, x, g)
                d(1) = d(1) + g*u(3)
                d(3) = d(3) + g*u(1)

            endif
            if (.not. g_is_zero(2,3)) then
                call get_g_component(2,3, x, g)
                d(2) = d(2) + g*u(3)
                d(3) = d(3) + g*u(2)
            endif
        end if

    end subroutine lower3_point



 pure subroutine square3u(x,u,u2)
    ${GPU_ROUTINE_SEQ()}$
    ! Optimised square b^2=b^i b_i for contravariant input
    ! three-vectors u


    double precision, intent(in)             :: x(3)
    double precision, intent(in)             :: u(3)
    double precision, intent(out)            :: u2
    ! .. local ..
    integer                                  :: i
    double precision                         :: g
    !-----------------------------------------------------------------------------

    u2 = 0.0d0
    
    ! Diagonal terms:
    do i = 1, 3
      call get_g_component(i,i,x, g)
      u2 = u2 + u(i)**2 * g
    end do
    
    if (.not. space_is_diagonal) then
      ! Offdiagonal entries:
      if (.not. g_is_zero(1,2)) then
            call get_g_component(1,2, x, g)
            u2 = u2 + 2.0d0 * g * u(1)*u(2)
      endif
      
      if (.not. g_is_zero(1,3)) then
            call get_g_component(1,3, x, g)
            u2 = u2 + 2.0d0 * g * u(1)*u(3)
      endif
      
      if (.not. g_is_zero(2,3)) then
            call get_g_component(2,3, x, g)
            u2 = u2 + 2.0d0 * g * u(2)*u(3)
      endif
   end if 
    
    
  end subroutine square3u


  subroutine int_line(idims,x,dx, integral)
    ! integrates along idims axis to find cell size using 
    ! Simpsons rule. The cell extends over (x-dx/2, x+dx/2)
    
    integer, intent(in)                      :: idims
    double precision, dimension(3), intent(in)       :: x, dx
    double precision, intent(out)                    :: integral
    !double precision                                 :: func

    ! .. local ..
    integer                :: is1
    logical, save          :: initialize=.true.
    double precision               :: tmp 
    double precision               :: xloc(3)
    double precision               :: s1(-1:1)
    !-----------------------------------------------------------------------------

    if (initialize) then 
       ! fill matrices for Simpsons rule:
       
        s1= (/1.0d0,4.0d0,1.0d0/)
       
       initialize = .false.
    end if



   integral = 0.0d0
   xloc = x
  
   do is1 = -1,1
      xloc(idims) = x(idims)+dx(idims)/2.0d0*dble(is1)
      call get_g_component(idims,idims,xloc,tmp)
      tmp = sqrt(tmp)
      integral = integral + tmp*s1(is1)
   end do

   integral = integral * dx(idims)/6.0d0

  end subroutine int_line

  subroutine int_surface(idims,x,dx,  integral)
    ! integrates the cell-surface using 
    ! Simpsons rule. The cell extends over (x-dx/2, x+dx/2)
    
    integer, intent(in)                      :: idims
    double precision, dimension(3), intent(in)       :: x, dx
    double precision, intent(out)                    :: integral
    !double precision                                 :: func

    ! .. local ..
    integer                :: is1,is2,is3, ix1,ix2,ix3
    logical, save          :: initialize=.true.
    double precision       :: tmp
    double precision       :: xloc(3)
    double precision, save :: s(-1:1,-1:1)
    double precision :: stmp(-1:1)
    integer                :: i(3)
    !-----------------------------------------------------------------------------

    if (initialize) then 
       ! fill matrices for Simpsons rule:
       
        stmp = (/1.0d0,4.0d0,1.0d0/)
       do is2=-1,1
          do is1=-1,1
             s(is1,is2)=stmp(is1)*stmp(is2)
          end do
       end do
       
       initialize = .false.
    end if

    select case (idims)
      case(1) 
         i = [1,2,3] 
      case (2)
         i = [2,1,3]
      case (3)
         i = [3,1,2]
    end select

   integral = 0.0d0
   xloc(i(1)) = x(i(1))
   do is2 = -1,1
      xloc(i(2)) = x(i(2))+dx(i(2))/2.0d0*dble(is2)
      do is3 = -1,1
         xloc(i(3)) = x(i(3))+dx(i(3))/2.0d0*dble(is3)
         call get_sqrtgamma(xloc,tmp)
         integral = integral + tmp*s(is2,is3)
      end do
   end do
   integral = integral * dx(i(2))*dx(i(3))/36.0d0

  end subroutine int_surface

  subroutine int_volume(x,dx,integral)
    ! integrates the cell-volume using
    ! Simpsons rule.  The cell extends over (x-dx/2, x+dx/2)

    double precision, dimension(3), intent(in)              :: x, dx
    double precision,  intent(out)                          :: integral
    !double precision                                        :: func
    ! .. local ..
    integer                                         :: is1,is2,is3
    double precision                                        :: tmp
    double precision,save                                   :: s1D(-1:1)  
     double precision,save                                  ::  s2D(-1:1,-1:1), s(-1:1,-1:1,-1:1)
    logical, save                                   :: initialize=.true.
    double precision                                        :: xloc(3)
    !-----------------------------------------------------------------------------
    if (initialize) then
       ! fill matrices for Simpsons rule:
       s1D = (/1.0d0,4.0d0,1.0d0/)
       
       
       do is2=-1,1
          do is1=-1,1
             
             s2D(is1,is2)=s1D(is1)*s1D(is2)
             
          end do
       end do
      
       do is3=-1,1
         do is2=-1,1
            do is1=-1,1
                     s(is1,is2,is3)=s2D(is1,is2)*s1D(is3)
            end do
         end do
       end do
      
       initialize = .false.
    end if

    !--------------------------------
    ! Now integrate the function over the volume
    ! Thus obtain an approximation for
    ! I=\int\int\int sqrt(gamma)*func dx dy dz
    !--------------------------------



    integral = 0.0d0

   do is3=-1,1
    xloc(3)=x(3) + dx(3)*dble(is3)/2.0d0
      do is2=-1,1
        xloc(2)=x(2) + dx(2)*dble(is2)/2.0d0
         do is1=-1,1
            xloc(1)=x(1) + dx(1)*dble(is1)/2.0d0
            call get_sqrtgamma(xloc, tmp)
            integral = integral + tmp*s(is1,is2,is3)
         end do 
      end do 
   end do 

    integral = integral *  dx(1)*dx(2)*dx(3)/6.0d0**3 


    
  end subroutine int_volume

   subroutine int_barycentre(idims,x,dx,integral)
    ! integrates x over the cell-volume for the volume barycentre using
    ! Simpsons rule.  The cell extends over (x-dx/2, x+dx/2)

    double precision, dimension(3), intent(in)              :: x, dx
    integer, intent(in)                                     ::idims
    double precision,  intent(out)                          :: integral

    ! .. local ..
    integer                                         :: is1,is2,is3
    double precision                                        :: tmp
    double precision,save                                   :: s1D(-1:1)  
     double precision,save                                  ::  s2D(-1:1,-1:1), s(-1:1,-1:1,-1:1)
    logical, save                                   :: initialize=.true.
    double precision                                        :: xloc(3)
    !-----------------------------------------------------------------------------
    if (initialize) then
       ! fill matrices for Simpsons rule:
       s1D = (/1.0d0,4.0d0,1.0d0/)
       
       
       do is2=-1,1
          do is1=-1,1
             
             s2D(is1,is2)=s1D(is1)*s1D(is2)
             
          end do
       end do
      
       do is3=-1,1
         do is2=-1,1
            do is1=-1,1
                     s(is1,is2,is3)=s2D(is1,is2)*s1D(is3)
            end do
         end do
       end do
      
       initialize = .false.
    end if

    !--------------------------------
    ! Now integrate the function over the volume
    ! Thus obtain an approximation for
    ! I=\int\int\int sqrt(gamma)*func dx dy dz
    !--------------------------------



    integral = 0.0d0

   do is3=-1,1
    xloc(3)=x(3) + dx(3)*dble(is3)/2.0d0
      do is2=-1,1
        xloc(2)=x(2) + dx(2)*dble(is2)/2.0d0
         do is1=-1,1
            xloc(1)=x(1) + dx(1)*dble(is1)/2.0d0
            call get_sqrtgamma(xloc, tmp)
            integral = integral + tmp*s(is1,is2,is3)*xloc(idims)
         end do 
      end do 
   end do 

    integral = integral *  dx(1)*dx(2)*dx(3)/6.0d0**3 


    
  end subroutine int_barycentre




end module mod_metric