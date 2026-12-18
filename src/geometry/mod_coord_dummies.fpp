#:mute
#:include "../mod_gpu_directives.fpp"
#:endmute


#:def init_coord()

  subroutine init_coord()
    use mod_global_parameters, only: par_files

    call read_coord_params(par_files)

  end subroutine init_coord
#:enddef


#:def read_coord_params()

  
  subroutine read_coord_params(files)
    use mod_global_parameters, only: unitpar
    character(len=*), intent(in) :: files(:)
    integer                      :: n

    print*,"This mod_coord file does not read parameters and will use the defaults from the mod_coord file"

  end subroutine read_coord_params
#:enddef

#:def get_alpha()

   subroutine get_alpha(x,alpha,iszero,dalphadj_iszero,dalphadj,jdir)
    use mod_comm_lib, only: mpistop

    ! dummy procedure, get_alpha must be defined so calls mpistop

    double precision, intent(in)                     :: x(3)
    integer, optional, intent(in)                    :: jdir
    double precision, intent(out)                    :: alpha
    logical, optional, intent(out)                   :: iszero,&
        dalphadj_iszero
    double precision, optional, intent(out)          :: dalphadj
    ! .. local ..
    !-----------------------------------------------------------------------------
    
    call mpistop("get_alpha must be defined inside mod_coord file")

  end subroutine get_alpha
#:enddef

#:def get_beta()

   subroutine get_beta(idir,x,beta,iszero,dbetaidj_iszero,dbetaidj,jdir)
    ${GPU_ROUTINE_SEQ()}$


   ! dummy procedure, get_beta must be defined so calls mpistop

    integer, intent(in)                      :: idir
    double precision, intent(in)             :: x(3)
    integer, optional, intent(in)            :: jdir
    double precision, intent(out)            :: beta
    logical, optional, intent(out)           :: iszero, dbetaidj_iszero
    double precision, optional, intent(out)  :: dbetaidj
    ! .. local ..
    !-----------------------------------------------------------------------------
    
   call mpistop("get_beta must be defined inside mod_coord file")
    

  end subroutine get_beta
#:enddef


#:def get_g_component()


   pure subroutine get_g_component(iin,jin,x,g,iszero,dgdk_iszero,dgdk,kdir)
      ${GPU_ROUTINE_SEQ()}$

     ! dummy procedure, et_g_component must be defined so calls mpistop
      integer, intent(in)                      :: iin,jin
      integer, optional, intent(in)            :: kdir
      double precision, intent(in)             :: x(3)
      double precision, intent(out)            :: g
      logical, optional, intent(out)           :: iszero, dgdk_iszero
      double precision, optional, intent(out)  :: dgdk
      ! .. local ..


     call mpistop("get_g_component must be defined inside mod_coord file")

   end subroutine get_g_component

#:enddef

#:def get_sqrtgamma()
 ! gets determinant of gamma numerically
 ! can be overridden by analytical function from mod_coord file 
 ! Shouldn't provide much speed up for diagonal metrics
 subroutine get_sqrtgamma(x,sqrtgamma)
    ${GPU_ROUTINE_SEQ()}$
    double precision, intent(in)            :: x(3)
    double precision,  intent(out) :: sqrtgamma
    double precision                       :: g(3,3)
    double precision              :: c11,c12,c13, g_ii
    integer                       :: i

    if (space_is_diagonal) then
        sqrtgamma=1.0d0
        do i=1,3
          call get_g_component(i,i,x,g_ii)
          sqrtgamma = sqrtgamma*g_ii
        end do

    else 
        call get_gamma_matrix(x, g)
        c11 = g(2,2)*g(3,3) - g(2,3)*g(2,3)
        c12 = g(1,3)*g(2,3) - g(1,2)*g(3,3)
        c13 = g(1,2)*g(2,3) - g(1,3)*g(2,2)

        sqrtgamma =  g(1,1)*c11 + g(1,2)*c12 + g(1,3)*c13
    end if
    
    sqrtgamma = sqrt(sqrtgamma)

  end subroutine get_sqrtgamma
#:enddef



! Numerical inverse of gamma
! Can be overridden by analytical function from mod_coord file
! Shouldn't provide much speed up for diagonal metrics
#:def get_gammainv_matrix()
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
  subroutine get_gammainv_matrix(x,g_inv)
    ${GPU_ROUTINE_SEQ()}$
    double precision, intent(in)            :: x(3)
    double precision, intent(out)           :: g_inv(3,3)
    
    ! .. local ..
    double precision                        :: g(3,3), det, g_ii
    integer                                 :: i
    !-----------------------------------------------------------------------------

    if (space_is_diagonal) then
      g_inv = 0.0d0
      do i=1,3
         call get_g_component(i,i,x,g_ii)
         g_inv(i,i) = 1/g_ii
      end do
   else
      call get_gamma_matrix(x,g)
      call invert_sym3(g,g_inv,det)
   end if

  end subroutine get_gammainv_matrix
#:enddef




