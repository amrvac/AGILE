#:include "mod_gpu_directives.fpp"
!> Tests of mhd_b0_split.
!> setup = 'ot': Orszag-Tang vortex with B0 = bsplit*B_OT + buni
!> setup = 'rope': force-free Gold-Hoyle rope as B0, B1 = 0; must stay at rest
module mod_usr
  use mod_agile
  use mod_physics

  implicit none

  double precision :: rho0, p0, b0
  double precision :: bsplit = 0.0d0, buni(3) = 0.0d0
  !> 'ot' or 'rope', from &usr_list
  character(len=20) :: setup = 'ot'
  logical          :: is_rope = .false.
  !> axial field and twist of the rope, and the bound on |m| in check_rest
  double precision :: rope_b = 1.0d0, rope_q = 10.0d0, rest_tol = 1.0d-10
  ${GPU_DECLARE_CREATE('b0, bsplit, buni, is_rope, rope_b, rope_q')}$
  ! Host-side copies of B-field w-indices, saved before device update
  integer :: ib1, ib2, ib3, im1

contains

  subroutine params_read_usr(files)
    implicit none
    character(len=*), dimension(:), intent(in) :: files
    integer :: n
    namelist /usr_list/&
      rho0, p0, b0, bsplit, buni, setup, rope_b, rope_q, rest_tol
    do n = 1, size(files)
      open(unitpar, file=trim(files(n)), status='old')
      read(unitpar, usr_list, end=111)
111   close(unitpar)
    end do
  end subroutine params_read_usr

  subroutine usr_init()

    usr_init_one_grid => initonegrid_usr
    usr_aux_output    => specialvar_output
    usr_add_aux_names => specialvarnames_output
    usr_init_vector_potential => initvecpot_usr

    call set_coordinate_system("Cartesian_3D")

    call phys_activate()

    ! Default parameters
    rho0 = 25.0_dp / (36.0_dp * dpi)
    p0   =  5.0_dp / (12.0_dp * dpi)
    b0   =  1.0_dp / sqrt(4.0_dp * dpi)

    ! User might overwrite
    call params_read_usr(par_files)
    select case (setup)
    case ('ot')
       is_rope = .false.
    case ('rope')
       is_rope = .true.
       usr_process_global => check_rest
    case default
       call mpistop("b0_split: setup is 'ot' or 'rope'")
    end select
    ${GPU_UPDATE_DEVICE('b0, bsplit, buni, is_rope, rope_b, rope_q')}$
    
    ! Save B-field indices on host (mag becomes device-only after phys_activate)
    ib1 = mag(1); ib2 = mag(2); ib3 = mag(3); im1 = mom(1)

    if (mype == 0) then
      write(*,'(A)')        ' ========================================'
      write(*,'(A)')        '  Orszag-Tang MHD vortex (3D)'
      write(*,'(A,ES12.5)') '    rho0 = ', rho0
      write(*,'(A,ES12.5)') '    p0   = ', p0
      write(*,'(A,ES12.5)') '    b0   = ', b0
      write(*,'(A)')        ' ========================================'
    end if

  end subroutine usr_init


  subroutine initonegrid_usr(ixGmin1,ixGmin2,ixGmin3,ixGmax1,ixGmax2,ixGmax3,&
     ixmin1,ixmin2,ixmin3,ixmax1,ixmax2,ixmax3,w,x)
    integer, intent(in)             :: ixGmin1,ixGmin2,ixGmin3,ixGmax1,ixGmax2,&
       ixGmax3, ixmin1,ixmin2,ixmin3,ixmax1,ixmax2,ixmax3
    double precision, intent(in)    :: x(ixGmin1:ixGmax1,ixGmin2:ixGmax2,&
       ixGmin3:ixGmax3,1:ndim)
    double precision, intent(inout) :: w(ixGmin1:ixGmax1,ixGmin2:ixGmax2,&
       ixGmin3:ixGmax3,1:nw)

    w(ixmin1:ixmax1,ixmin2:ixmax2,ixmin3:ixmax3,rho_) = rho0

    w(ixmin1:ixmax1,ixmin2:ixmax2,ixmin3:ixmax3,mom(1)) = &
       -sin(2.0_dp * dpi * x(ixmin1:ixmax1,ixmin2:ixmax2,ixmin3:ixmax3,2))

    w(ixmin1:ixmax1,ixmin2:ixmax2,ixmin3:ixmax3,mom(2)) = &
        sin(2.0_dp * dpi * x(ixmin1:ixmax1,ixmin2:ixmax2,ixmin3:ixmax3,1))

    w(ixmin1:ixmax1,ixmin2:ixmax2,ixmin3:ixmax3,mom(3)) = zero

    w(ixmin1:ixmax1,ixmin2:ixmax2,ixmin3:ixmax3,p_) = p0

    ! B1 = B_OT - B0
    w(ixmin1:ixmax1,ixmin2:ixmax2,ixmin3:ixmax3,mag(1)) = -(1.0_dp - bsplit) * &
       b0 * sin(2.0_dp * dpi * x(ixmin1:ixmax1,ixmin2:ixmax2,ixmin3:ixmax3,2)) - buni(1)
    w(ixmin1:ixmax1,ixmin2:ixmax2,ixmin3:ixmax3,mag(2)) = (1.0_dp - bsplit) * &
        b0 * sin(4.0_dp * dpi * x(ixmin1:ixmax1,ixmin2:ixmax2,ixmin3:ixmax3,1)) - buni(2)
    w(ixmin1:ixmax1,ixmin2:ixmax2,ixmin3:ixmax3,mag(3)) = -buni(3)

    if (is_rope) then
       w(ixmin1:ixmax1,ixmin2:ixmax2,ixmin3:ixmax3,mom(1)) = zero
       w(ixmin1:ixmax1,ixmin2:ixmax2,ixmin3:ixmax3,mom(2)) = zero
       w(ixmin1:ixmax1,ixmin2:ixmax2,ixmin3:ixmax3,mag(1)) = zero
       w(ixmin1:ixmax1,ixmin2:ixmax2,ixmin3:ixmax3,mag(2)) = zero
       w(ixmin1:ixmax1,ixmin2:ixmax2,ixmin3:ixmax3,mag(3)) = zero
    end if

    call phys_to_conserved(ixGmin1,ixGmin2,ixGmin3,ixGmax1,ixGmax2,ixGmax3,&
       ixmin1,ixmin2,ixmin3,ixmax1,ixmax2,ixmax3,w,x)

  end subroutine initonegrid_usr

  !> The static variables of mhd_b0_split: B0 and J0 = curl B0
  pure subroutine usr_set_nwextra(x, wextra)
    ${GPU_ROUTINE_SEQ()}$
    double precision, intent(in)  :: x(1:ndim)
    double precision, intent(out) :: wextra(:)

    call usr_b0_field(x, wextra(1:3))
    call usr_j0_field(x, wextra(4:6))
  end subroutine usr_set_nwextra

  pure subroutine usr_b0_field(x, b0f)
    ${GPU_ROUTINE_SEQ()}$
    double precision, intent(in)  :: x(1:ndim)
    double precision, intent(out) :: b0f(3)

    double precision              :: fac

    if (is_rope) then
       fac = rope_b / (1.0_dp + rope_q**2 * ((x(1) - 0.5_dp)**2 + (x(2) - 0.5_dp)**2))
       b0f(1) = -fac * rope_q * (x(2) - 0.5_dp)
       b0f(2) =  fac * rope_q * (x(1) - 0.5_dp)
       b0f(3) =  fac
    else
       b0f(1) = -bsplit * b0 * sin(2.0_dp * dpi * x(2)) + buni(1)
       b0f(2) =  bsplit * b0 * sin(4.0_dp * dpi * x(1)) + buni(2)
       b0f(3) =  buni(3)
    end if
  end subroutine usr_b0_field

  !> curl B0
  pure subroutine usr_j0_field(x, j0f)
    ${GPU_ROUTINE_SEQ()}$
    double precision, intent(in)  :: x(1:ndim)
    double precision, intent(out) :: j0f(3)

    double precision              :: alpha

    if (is_rope) then
       ! force-free: J0 = alpha B0
       call usr_b0_field(x, j0f)
       alpha = 2.0_dp * rope_q / (1.0_dp + rope_q**2 * ((x(1) - 0.5_dp)**2 + &
            (x(2) - 0.5_dp)**2))
       j0f = alpha * j0f
    else
       j0f(1) = 0.0_dp
       j0f(2) = 0.0_dp
       j0f(3) = bsplit * b0 * 2.0_dp * dpi * (2.0_dp * cos(4.0_dp * dpi * x(1)) + &
            cos(2.0_dp * dpi * x(2)))
    end if
  end subroutine usr_j0_field

  !> At time_max: stop unless the gas is still at rest
  subroutine check_rest(iit, qt)
    integer, intent(in)          :: iit
    double precision, intent(in) :: qt
    double precision             :: mx, mxg
    integer                      :: iigrid, igrid
    logical, save                :: done = .false.

    if (done .or. qt < time_max) return
    done = .true.

    ${GPU_UPDATE_HOST('bg(1)%w')}$

    mx = 0.0d0
    do iigrid = 1, igridstail
       igrid = igrids(iigrid)
       mx = max(mx, maxval(abs(ps(igrid)%w(ixMlo1:ixMhi1,ixMlo2:ixMhi2,&
          ixMlo3:ixMhi3,im1:im1+2))))
    end do
    call MPI_ALLREDUCE(mx, mxg, 1, MPI_DOUBLE_PRECISION, MPI_MAX, icomm, &
       ierrmpi)

    if (mype == 0) write(unitterm,'(a,es11.4,a,es9.2,a)') &
       ' b0_split: max |momentum| ', mxg, '  (bound ', rest_tol, ')'
    if (mxg > rest_tol) call mpistop('b0_split: the rope did not stay at rest')
    if (mype == 0) write(unitterm,'(a)') ' b0_split: check passed'

  end subroutine check_rest

  ! Initialise the vectorpotential on the corners - used with staggered grid
  subroutine initvecpot_usr(ixImin1,ixImin2,ixImin3,ixImax1,ixImax2,ixImax3,&
     ixCmin1,ixCmin2,ixCmin3,ixCmax1,ixCmax2,ixCmax3, xC, A, idir)
    integer, intent(in)                :: ixImin1,ixImin2,ixImin3,ixImax1,&
       ixImax2,ixImax3, ixCmin1,ixCmin2,ixCmin3,ixCmax1,ixCmax2,ixCmax3, idir
    double precision, intent(in)       :: xC(ixImin1:ixImax1,ixImin2:ixImax2,&
       ixImin3:ixImax3,1:ndim)
    double precision, intent(out)      :: A(ixImin1:ixImax1,ixImin2:ixImax2,&
       ixImin3:ixImax3)

    if (idir == 3) then
      A(ixCmin1:ixCmax1,ixCmin2:ixCmax2,ixCmin3:ixCmax3) = &
         b0 * half / dpi * (half * cos(4.0_dp * dpi * &
         xC(ixCmin1:ixCmax1,ixCmin2:ixCmax2,ixCmin3:ixCmax3,1)) + &
         cos(2.0_dp * dpi * xC(ixCmin1:ixCmax1,ixCmin2:ixCmax2,ixCmin3:ixCmax3,2)))
    else
      A(ixCmin1:ixCmax1,ixCmin2:ixCmax2,ixCmin3:ixCmax3) = zero
    end if

  end subroutine initvecpot_usr


  subroutine specialvar_output(ixImin1,ixImin2,ixImin3,ixImax1,ixImax2,&
     ixImax3,ixOmin1,ixOmin2,ixOmin3,ixOmax1,ixOmax2,ixOmax3,w,x,normconv)
    use mod_functions_bfield
    integer, intent(in)          :: ixImin1,ixImin2,ixImin3,ixImax1,ixImax2,&
       ixImax3,ixOmin1,ixOmin2,ixOmin3,ixOmax1,ixOmax2,ixOmax3
    double precision, intent(in) :: x(ixImin1:ixImax1,ixImin2:ixImax2,&
       ixImin3:ixImax3,1:ndim)
    double precision             :: w(ixImin1:ixImax1,ixImin2:ixImax2,&
       ixImin3:ixImax3,nw+nwauxio)
    double precision             :: normconv(0:nw+nwauxio)

    double precision :: divb(ixImin1:ixImax1,ixImin2:ixImax2,ixImin3:ixImax3)

    call get_divb(w,ixImin1,ixImin2,ixImin3,ixImax1,ixImax2,ixImax3,&
       ixOmin1,ixOmin2,ixOmin3,ixOmax1,ixOmax2,ixOmax3,divb)
    w(ixOmin1:ixOmax1,ixOmin2:ixOmax2,ixOmin3:ixOmax3,nw+1) = &
       divb(ixOmin1:ixOmax1,ixOmin2:ixOmax2,ixOmin3:ixOmax3)

  end subroutine specialvar_output


  subroutine specialvarnames_output(varnames)
    character(len=*) :: varnames
    varnames = 'divb'
  end subroutine specialvarnames_output

end module mod_usr
