#:mute
#:include "mod_gpu_directives.fpp"
#:endmute

!> Splitting off a background field on curvilinear meshes; shared by
!> b0_split_cylindrical and b0_split_spherical.
!>
!> setup = 'blob': a gust of wind in a uniform field plus a local twisted
!> blob, B = b_unif + curl(G a), G = exp(-d^2/blob_w^2), which is not force
!> free and has every component of B, J and v. B0 is the fraction bsplit of
!> the field, so any bsplit is the same problem; bsplit = 0 is the unsplit one.
!> setup = 'rope': a force-free Gold-Hoyle rope as B0 in uniform gas, which
!> has to stay at rest.
!> All fields are written in Cartesian components, J as their true curl.
module mod_usr
  use mod_agile
  use mod_physics

  implicit none

  double precision  :: rho0 = 1.0d0, p0 = 1.0d0
  double precision  :: b_unif(3) = [0.3d0, -0.4d0, 0.5d0]
  double precision  :: blob_a(3) = [0.10d0, 0.06d0, -0.08d0], blob_w = 0.25d0
  double precision  :: v_gust(3) = [0.4d0, 0.3d0, -0.5d0]
  double precision  :: xc(3) = 0.0d0
  double precision  :: bsplit = 0.0d0
  double precision  :: rope_b = 2.0d0, rope_q = 2.0d0
  double precision  :: rest_tol = 1.0d-10
  character(len=20) :: setup = 'blob'
  logical           :: is_rope = .false.
  ${GPU_DECLARE_CREATE('rho0, p0, b_unif, blob_a, blob_w, v_gust, xc, bsplit, rope_b, rope_q, is_rope')}$

contains

  subroutine usr_init()
    use mod_comm_lib, only: mpistop
    integer :: n

    namelist /usr_list/ setup, bsplit, xc, rest_tol

    do n = 1, size(par_files)
       open(unitpar, file=trim(par_files(n)), status='old')
       read(unitpar, usr_list, end=111)
111    close(unitpar)
    end do

    usr_init_one_grid => initonegrid_usr
    select case (trim(setup))
    case ('blob')
       is_rope = .false.
    case ('rope')
       is_rope = .true.
       usr_process_global => check_rest
    case default
       call mpistop("b0_split: setup is 'blob' or 'rope'")
    end select
    ${GPU_UPDATE_DEVICE('rho0, p0, b_unif, blob_a, blob_w, v_gust, xc, bsplit, rope_b, rope_q, is_rope')}$

    call phys_activate()
  end subroutine usr_init

  !> Cartesian position, and the local unit vectors as the columns of e
  pure subroutine cart_basis(x, xcart, e)
    ${GPU_ROUTINE_SEQ()}$
    double precision, intent(in)  :: x(1:ndim)
    double precision, intent(out) :: xcart(3), e(3,3)

#:if GEOM == 'cylindrical'
    xcart  = [x(1)*cos(x(3)), x(1)*sin(x(3)), x(2)]
    e(:,1) = [cos(x(3)), sin(x(3)), 0.0d0]
    e(:,2) = [0.0d0, 0.0d0, 1.0d0]
    e(:,3) = [-sin(x(3)), cos(x(3)), 0.0d0]
#:else
    e(:,1) = [sin(x(2))*cos(x(3)), sin(x(2))*sin(x(3)), cos(x(2))]
    e(:,2) = [cos(x(2))*cos(x(3)), cos(x(2))*sin(x(3)), -sin(x(2))]
    e(:,3) = [-sin(x(3)), cos(x(3)), 0.0d0]
    xcart  = x(1)*e(:,1)
#:endif
  end subroutine cart_basis

  !> Total field, its curl and the velocity at x, in local components
  pure subroutine fields(x, b, j, v)
    ${GPU_ROUTINE_SEQ()}$
    double precision, intent(in)  :: x(1:ndim)
    double precision, intent(out) :: b(3), j(3), v(3)

    double precision :: xcart(3), e(3,3), d(3), g, d2, da, w2, bc(3), jc(3), vc(3)
    integer          :: i

    call cart_basis(x, xcart, e)
    d = xcart - xc
    if (is_rope) then
       g  = rope_b / (1.0d0 + rope_q**2*(d(1)**2 + d(2)**2))
       bc(1) = -g*rope_q*d(2)
       bc(2) =  g*rope_q*d(1)
       bc(3) =  g
       jc = 2.0d0*g*rope_q/rope_b * bc
       vc = 0.0d0
    else
       w2 = blob_w**2
       d2 = d(1)**2 + d(2)**2 + d(3)**2
       da = d(1)*blob_a(1) + d(2)*blob_a(2) + d(3)*blob_a(3)
       g  = exp(-d2/w2)
       bc(1) = b_unif(1) - 2.0d0*g/w2*(d(2)*blob_a(3) - d(3)*blob_a(2))
       bc(2) = b_unif(2) - 2.0d0*g/w2*(d(3)*blob_a(1) - d(1)*blob_a(3))
       bc(3) = b_unif(3) - 2.0d0*g/w2*(d(1)*blob_a(2) - d(2)*blob_a(1))
       jc = 4.0d0*g/w2*(blob_a*(1.0d0 - d2/w2) + da*d/w2)
       vc = v_gust*g
    end if
    do i = 1, 3
       b(i) = e(1,i)*bc(1) + e(2,i)*bc(2) + e(3,i)*bc(3)
       j(i) = e(1,i)*jc(1) + e(2,i)*jc(2) + e(3,i)*jc(3)
       v(i) = e(1,i)*vc(1) + e(2,i)*vc(2) + e(3,i)*vc(3)
    end do
  end subroutine fields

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
    double precision              :: b(3), j(3), v(3)

    call fields(x, b, j, v)
    b0f = b
    if (.not. is_rope) b0f = bsplit*b
  end subroutine usr_b0_field

  pure subroutine usr_j0_field(x, j0f)
    ${GPU_ROUTINE_SEQ()}$
    double precision, intent(in)  :: x(1:ndim)
    double precision, intent(out) :: j0f(3)
    double precision              :: b(3), j(3), v(3)

    call fields(x, b, j, v)
    j0f = j
    if (.not. is_rope) j0f = bsplit*j
  end subroutine usr_j0_field

  !> Initial conserved state at x
  pure subroutine state_at(x, u)
    ${GPU_ROUTINE_SEQ()}$
    double precision, intent(in)  :: x(1:ndim)
    double precision, intent(out) :: u(1:nw_phys)
    double precision              :: b(3), j(3), v(3)

    call fields(x, b, j, v)
    b = (1.0d0 - bsplit)*b
    if (is_rope) b = 0.0d0
    u              = 0.0d0
    u(iw_rho)      = rho0
    u(iw_mom(1:3)) = rho0*v
    u(iw_mag(1:3)) = b
    u(iw_e)        = p0*inv_gamma_1 + 0.5d0*rho0*(v(1)**2 + v(2)**2 + v(3)**2) &
                     + 0.5d0*(b(1)**2 + b(2)**2 + b(3)**2)
  end subroutine state_at

  subroutine initonegrid_usr(ixGmin1,ixGmin2,ixGmin3,ixGmax1,ixGmax2,ixGmax3,&
     ixmin1,ixmin2,ixmin3,ixmax1,ixmax2,ixmax3,w,x)
    integer, intent(in)             :: ixGmin1,ixGmin2,ixGmin3,ixGmax1,ixGmax2,&
       ixGmax3, ixmin1,ixmin2,ixmin3,ixmax1,ixmax2,ixmax3
    double precision, intent(in)    :: x(ixGmin1:ixGmax1,ixGmin2:ixGmax2,&
       ixGmin3:ixGmax3,1:ndim)
    double precision, intent(inout) :: w(ixGmin1:ixGmax1,ixGmin2:ixGmax2,&
       ixGmin3:ixGmax3,1:nw)
    double precision                :: u(1:nw_phys)
    integer                         :: ix1, ix2, ix3

    do ix3 = ixmin3, ixmax3
       do ix2 = ixmin2, ixmax2
          do ix1 = ixmin1, ixmax1
             call state_at(x(ix1,ix2,ix3,1:ndim), u)
             w(ix1,ix2,ix3,1:nw_flux) = u(1:nw_flux)
          end do
       end do
    end do
  end subroutine initonegrid_usr

  !> Every open boundary holds the initial state
  subroutine specialbound_usr(qt, ixImin1,ixImin2,ixImin3,ixImax1,ixImax2,&
     ixImax3, ixOmin1,ixOmin2,ixOmin3,ixOmax1,ixOmax2,ixOmax3, iB, w, x)
    use mod_global_parameters
    ${GPU_ROUTINE_VECTOR()}$
    integer, intent(in)             :: ixImin1,ixImin2,ixImin3,ixImax1,ixImax2,&
       ixImax3, ixOmin1,ixOmin2,ixOmin3,ixOmax1,ixOmax2,ixOmax3, iB
    double precision, intent(in)    :: qt
    double precision, intent(in)    :: x(ixImin1:ixImax1,ixImin2:ixImax2,&
       ixImin3:ixImax3,1:ndim)
    double precision, intent(inout) :: w(ixImin1:ixImax1,ixImin2:ixImax2,&
       ixImin3:ixImax3,1:nw)
    double precision                :: u(1:nw_phys), x_loc(1:ndim)
    integer                         :: ix1, ix2, ix3

#ifndef _OPENMP
    ${GPU_LOOP_VECTOR("collapse(3) private(u, x_loc)")}$
#endif
    do ix3 = ixOmin3, ixOmax3
       do ix2 = ixOmin2, ixOmax2
          do ix1 = ixOmin1, ixOmax1
             x_loc(1:ndim) = x(ix1,ix2,ix3,1:ndim)
             call state_at(x_loc, u)
             w(ix1,ix2,ix3,1:nw_flux) = u(1:nw_flux)
          end do
       end do
    end do
  end subroutine specialbound_usr

  !> At time_max: stop unless the gas is still at rest
  subroutine check_rest(iit, qt)
    use mod_comm_lib, only: mpistop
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
          ixMlo3:ixMhi3,2:4))))
    end do
    call MPI_ALLREDUCE(mx, mxg, 1, MPI_DOUBLE_PRECISION, MPI_MAX, icomm, ierrmpi)

    if (mype == 0) write(*,'(a,es11.4,a,es9.2,a)') &
       ' b0_split: max |momentum| ', mxg, '  (bound ', rest_tol, ')'
    if (mxg > rest_tol) call mpistop('b0_split: the rope did not stay at rest')
    if (mype == 0) write(*,'(a)') ' b0_split: check passed'
  end subroutine check_rest

end module mod_usr
