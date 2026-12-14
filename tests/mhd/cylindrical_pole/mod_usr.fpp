#:mute
#:include "mod_gpu_directives.fpp"
#:endmute

!> Uniform Cartesian MHD flow on a cylindrical mesh through the axis.
!>
!> A constant density, constant pressure gas moving with a constant Cartesian
!> velocity, threaded by a uniform Cartesian magnetic field, is an exact steady
!> solution. Written in cylindrical components the radial and azimuthal parts of
!> both vectors are non-trivial functions of phi, so keeping this state uniform
!> exercises every curvilinear flux, and the induction equation and the GLM psi
!> besides.
!>
!> This is a pole case: the domain deliberately runs onto the singular axis,
!> where the ghost cells come from the block half a revolution away in phi
!> rather than from a boundary condition. Note that the volume averages in the
!> log are almost blind to whether that copy is right - a cell at the axis has
!> vanishing volume, the face on the axis has zero area, and the TVD limiter
!> clips what is left - so the real test here is check_pole_ghosts below, which
!> compares the ghost cells themselves against the exact solution.
!>
!> This case is also what pins down the sign of the radial components at the
!> cylindrical axis, where upstream MPI-AMRVAC and this fork disagree - see
!> "The polar axis" in CLAUDE.md.
!>
!> setup = 'diffusion' (diffusion.par, mhd_resistivity) is resistive decay
!> through the axis instead: gas at rest threaded by eps_b times the uniform
!> field b0 plus two modes that decay as exp(-eta k**2 t), the Lundquist field
!> B_z = J0(k r), B_phi = J1(k r) and the azimuthal mode B = grad(A) x z-hat,
!> A = J1(k r) cos(phi). Between them they exercise every curvature term of
!> curl B and of the vector Laplacian; the uniform part has neither and must
!> stay put. At eps_b = 1e-3 against p = 1 the Lorentz force changes the
!> field only at relative order 1e-6, so this is resistive decay alone, and
!> the boundaries hold the analytic solution at the current time.
module mod_usr
  use mod_agile
  use mod_physics

  implicit none

  !> ambient state. These are deliberately plain variables rather than
  !> parameters: specialbound_usr runs on the device, and a parameter has no
  !> storage to copy there.
  double precision :: rho0 = 1.0d0
  double precision :: p0   = 1.0d0
  !> the uniform velocity, in Cartesian components
  double precision :: v0(3) = [1.0d0, 0.5d0, -0.3d0]
  !> the uniform magnetic field, in Cartesian components
  double precision :: b0(3) = [0.2d0, -0.4d0, 0.1d0]
  !> 'uniform' or 'diffusion', from &usr_list
  character(len=20) :: setup = 'uniform'
  logical          :: is_diffusion = .false.
  !> field amplitude (eps_b, from &usr_list: small for a comparison with the
  !> analytic decay, larger in diffusion.par so the log resolves the decay), wave number (first zero of J1) and resistivity of the
  !> 'diffusion' setup
  double precision :: eps_b = 1.0d-3
  double precision :: kdiff = 3.8317059702075123d0
  double precision :: eta_d = 0.0d0
  ${GPU_DECLARE_COPYIN('rho0, p0, v0, b0, is_diffusion, eps_b, kdiff, eta_d')}$

contains

  subroutine usr_init()
    use mod_comm_lib, only: mpistop

    ! set_coordinate_system is no longer required: the coordinate system comes
    ! from `geometry` in &meshlist. Calling it explicitly is still valid.

    call params_read_user(par_files)
    select case (trim(setup))
    case ('uniform')
       is_diffusion = .false.
    case ('diffusion')
       is_diffusion = .true.
       v0 = 0.0d0
    case default
       call mpistop("&usr_list setup must be 'uniform' or 'diffusion'")
    end select

    usr_init_one_grid => initonegrid_usr
    usr_special_bc    => specialbound_usr
    usr_process_grid  => check_pole_ghosts

    call phys_activate()

    eta_d = mhd_eta
    ${GPU_UPDATE_DEVICE('is_diffusion, v0, eta_d, eps_b')}$

  end subroutine usr_init

  subroutine params_read_user(files)
    use mod_global_parameters, only: unitpar
    character(len=*), dimension(:), intent(in) :: files
    integer :: n
    namelist /usr_list/ setup, eps_b

    do n = 1, size(files)
       open(unitpar, file=trim(files(n)), status='old')
       read(unitpar, usr_list, end=111)
111    close(unitpar)
    end do

  end subroutine params_read_user

  !> J0(x) and J1(x) by their power series, to full precision for |x| < 6;
  !> written out because the bessel_j0/j1 intrinsics are not available in
  !> every compiler's device code
  pure subroutine bessel01(x, j0, j1)
    ${GPU_ROUTINE_SEQ()}$
    double precision, intent(in)  :: x
    double precision, intent(out) :: j0, j1
    double precision              :: t0, t1, q
    integer                       :: m

    q  = -0.25d0*x*x
    t0 = 1.0d0; t1 = 0.5d0*x
    j0 = t0; j1 = t1
    do m = 1, 30
       t0 = t0*q/dble(m*m)
       t1 = t1*q/dble(m*(m+1))
       j0 = j0 + t0
       j1 = j1 + t1
    end do

  end subroutine bessel01

  !> the magnetic field at x and time t, in (r, z, phi) components: b0, or for
  !> 'diffusion' eps_b times b0 plus the two decaying modes. Valid at a signed
  !> r too (ghost cells across the axis): J0 and J1(k r)/r are even, J1 odd,
  !> which is what the pole copy's sign flips produce.
  pure subroutine field_at(x, t, b)
    ! as to_cylindrical_vector, which it calls
#ifdef _OPENMP
    ${GPU_ROUTINE_VECTOR()}$
#else
    ${GPU_ROUTINE_SEQ()}$
#endif
    double precision, intent(in)  :: x(1:ndim), t
    double precision, intent(out) :: b(1:3)
    double precision              :: kr, j0, j1, decay

    call to_cylindrical_vector(x, b0, b)
    if (.not. is_diffusion) return

    kr = kdiff*x(1)
    call bessel01(kr, j0, j1)
    decay = exp(-eta_d*kdiff**2*t)
    ! Lundquist: B_z = J0, B_phi = J1; azimuthal mode, A = J1(kr) cos(phi):
    ! B_r = (1/r) dA/dphi = -J1 sin(phi)/r, B_phi = -dA/dr = -k J1'(kr) cos(phi)
    b(1) = eps_b*(b(1) - decay*j1/x(1)*sin(x(3)))
    b(2) = eps_b*(b(2) + decay*j0)
    b(3) = eps_b*(b(3) + decay*(j1 - kdiff*(j0 - j1/kr)*cos(x(3))))

  end subroutine field_at

  !> cylindrical (r, z, phi) components at x of a Cartesian vector vec0. Used
  !> for both the velocity and the magnetic field, since this is just a
  !> change of basis. A subroutine rather than an array-valued function,
  !> because a function result needs a temporary that not every OpenACC
  !> compiler handles inside a device routine.
  pure subroutine to_cylindrical_vector(x, vec0, vec)
    ! Vector parallelization is disabled for OpenMP in specialbound_usr, so this routine should
    ! work at the vector level in that case
#ifdef _OPENMP
    ${GPU_ROUTINE_VECTOR()}$
#else
    ${GPU_ROUTINE_SEQ()}$
#endif
    double precision, intent(in)  :: x(1:ndim)
    double precision, intent(in)  :: vec0(1:3)
    double precision, intent(out) :: vec(1:3)
    double precision              :: sinp, cosp

    sinp = sin(x(3)); cosp = cos(x(3))

    vec(1) =  vec0(1)*cosp + vec0(2)*sinp
    vec(2) =  vec0(3)
    vec(3) = -vec0(1)*sinp + vec0(2)*cosp

  end subroutine to_cylindrical_vector

  subroutine initonegrid_usr(ixGmin1,ixGmin2,ixGmin3,ixGmax1,ixGmax2,ixGmax3,&
     ixmin1,ixmin2,ixmin3,ixmax1,ixmax2,ixmax3,w,x)
    integer, intent(in)             :: ixGmin1,ixGmin2,ixGmin3,ixGmax1,ixGmax2,&
       ixGmax3, ixmin1,ixmin2,ixmin3,ixmax1,ixmax2,ixmax3
    double precision, intent(in)    :: x(ixGmin1:ixGmax1,ixGmin2:ixGmax2,&
       ixGmin3:ixGmax3,1:ndim)
    double precision, intent(inout) :: w(ixGmin1:ixGmax1,ixGmin2:ixGmax2,&
       ixGmin3:ixGmax3,1:nw)
    ! .. local ..
    double precision                :: v(1:3), b(1:3)
    double precision                :: x_loc(1:ndim)
    integer                         :: ix1, ix2, ix3

    do ix3 = ixmin3, ixmax3
       do ix2 = ixmin2, ixmax2
          do ix1 = ixmin1, ixmax1
             x_loc(1:ndim) = x(ix1,ix2,ix3,1:ndim)
             call to_cylindrical_vector(x_loc, v0, v)
             call field_at(x_loc, 0.0d0, b)
             w(ix1,ix2,ix3,rho_)   = rho0
             w(ix1,ix2,ix3,p_)     = p0
             w(ix1,ix2,ix3,mom(1)) = v(1)
             w(ix1,ix2,ix3,mom(2)) = v(2)
             w(ix1,ix2,ix3,mom(3)) = v(3)
             w(ix1,ix2,ix3,mag(1)) = b(1)
             w(ix1,ix2,ix3,mag(2)) = b(2)
             w(ix1,ix2,ix3,mag(3)) = b(3)
             w(ix1,ix2,ix3,psi_)   = 0.0d0
          end do
       end do
    end do

    call phys_to_conserved(ixGmin1,ixGmin2,ixGmin3,ixGmax1,ixGmax2,ixGmax3,&
       ixmin1,ixmin2,ixmin3,ixmax1,ixmax2,ixmax3,w,x)

  end subroutine initonegrid_usr

  !> keep the exact solution in the ghost cells, so that only the interior
  !> discretisation is under test
  subroutine specialbound_usr(qt, ixImin1,ixImin2,ixImin3,ixImax1,ixImax2,&
     ixImax3, ixOmin1,ixOmin2,ixOmin3,ixOmax1,ixOmax2,ixOmax3, iB, w, x)
    use mod_global_parameters
    ${GPU_ROUTINE_VECTOR()}$
    integer, intent(in)             :: ixImin1,ixImin2,ixImin3,ixImax1,ixImax2,&
       ixImax3
    integer, intent(in)             :: ixOmin1,ixOmin2,ixOmin3,ixOmax1,ixOmax2,&
       ixOmax3
    integer, intent(in)             :: iB
    double precision, intent(in)    :: qt
    double precision, intent(in)    :: x(ixImin1:ixImax1,ixImin2:ixImax2,&
       ixImin3:ixImax3,1:ndim)
    double precision, intent(inout) :: w(ixImin1:ixImax1,ixImin2:ixImax2,&
       ixImin3:ixImax3,1:nw)
    ! .. local ..
    double precision                :: v(1:3), b(1:3)
    double precision                :: x_loc(1:ndim)
    integer                         :: ix1, ix2, ix3

    ! collapse(3) is fine here even though the body calls to_spherical_vector:
    ! the nvfortran OpenACC miscompile that hit the hd pole cases needs BOTH a
    ! call AND a runtime-sized private automatic array in the collapsed body
    ! (hd's wpt(1:nw)). mhd's privates (v, b, x_loc) are all compile-time
    ! sized, so there is nothing to miscompile. See CLAUDE.md ("Bug-hunting
    ! notes") and issue #154.
#ifndef _OPENMP
    ! Vector-level parallelization within a subroutine does not work with OpenMP.
    ! TBD if this routine can be made seq (i.e. cell-based).
    ${GPU_LOOP_VECTOR("collapse(3) private(v, b, x_loc)")}$
#endif
    do ix3 = ixOmin3, ixOmax3
       do ix2 = ixOmin2, ixOmax2
          do ix1 = ixOmin1, ixOmax1

             x_loc(1:ndim) = x(ix1,ix2,ix3,1:ndim)
             call to_cylindrical_vector(x_loc, v0, v)
             call field_at(x_loc, qt, b)

             w(ix1,ix2,ix3,iw_rho)    = rho0
             w(ix1,ix2,ix3,iw_mom(1)) = rho0 * v(1)
             w(ix1,ix2,ix3,iw_mom(2)) = rho0 * v(2)
             w(ix1,ix2,ix3,iw_mom(3)) = rho0 * v(3)
             w(ix1,ix2,ix3,iw_mag(1)) = b(1)
             w(ix1,ix2,ix3,iw_mag(2)) = b(2)
             w(ix1,ix2,ix3,iw_mag(3)) = b(3)
             w(ix1,ix2,ix3,psi_)      = 0.0d0
             w(ix1,ix2,ix3,iw_e)      = p0 * inv_gamma_1 + &
                0.5d0 * rho0 * sum(v(1:3)**2) + 0.5d0 * sum(b(1:3)**2)

          end do
       end do
    end do

  end subroutine specialbound_usr

  !> Analytic conserved state at x, valid at any coordinates - the ghost cells
  !> beyond the axis included, whose stored theta (or r, in cylindrical) is
  !> negative.  That those still come out right is not a coincidence: the
  !> mirror and the per-component sign the pole copy applies are exactly the
  !> change of basis between a point and its partner half a revolution away,
  !> so writing the uniform Cartesian field in the ghost cell's own
  !> coordinates reproduces what the copy has to have put there.
  pure subroutine analytic_state(x_loc, wpt)
    double precision, intent(in)  :: x_loc(1:ndim)
    double precision, intent(out) :: wpt(1:nw)
    double precision              :: v(1:3), b(1:3)

    call to_cylindrical_vector(x_loc, v0, v)
    call field_at(x_loc, 0.0d0, b)
    wpt(1:nw)      = 0.0d0
    wpt(iw_rho)    = rho0
    wpt(iw_mom(1)) = rho0 * v(1)
    wpt(iw_mom(2)) = rho0 * v(2)
    wpt(iw_mom(3)) = rho0 * v(3)
    wpt(iw_mag(1)) = b(1)
    wpt(iw_mag(2)) = b(2)
    wpt(iw_mag(3)) = b(3)
    wpt(iw_e)      = p0 * inv_gamma_1 + 0.5d0 * rho0 * sum(v(1:3)**2) &
                     + 0.5d0 * sum(b(1:3)**2)

  end subroutine analytic_state

  !> Assert that the ghost cells across the axis carry the exact solution.
  !>
  !> This is the only sharp check of the pole copy the case can make.  The
  !> volume averages the log reports cannot see it: a cell at the axis has
  !> vanishing volume, and the face lying on the axis has zero area, so the
  !> flux that would carry a wrong ghost value into the interior is multiplied
  !> by zero, and the jump a wrong sign leaves behind is clipped by the TVD
  !> limiter.  Reversing every sign at the pole moves mean(w) only in the
  !> fifth digit.  The ghost cells themselves are wrong by O(1) at once.
  !>
  !> Only meaningful at it = 0, where the interior is still exactly the
  !> analytic state, so the pole copy of it has to reproduce the analytic
  !> state in the ghost cells to round-off.  Silence means the check passed.
  subroutine check_pole_ghosts(igrid,level,ixImin1,ixImin2,ixImin3,ixImax1,&
     ixImax2,ixImax3,ixOmin1,ixOmin2,ixOmin3,ixOmax1,ixOmax2,ixOmax3,qt,w,x)
    use mod_global_parameters
    integer, intent(in)             :: igrid,level,ixImin1,ixImin2,ixImin3,&
       ixImax1,ixImax2,ixImax3,ixOmin1,ixOmin2,ixOmin3,ixOmax1,ixOmax2,ixOmax3
    double precision, intent(in)    :: qt,x(ixImin1:ixImax1,ixImin2:ixImax2,&
       ixImin3:ixImax3,1:ndim)
    double precision, intent(inout) :: w(ixImin1:ixImax1,ixImin2:ixImax2,&
       ixImin3:ixImax3,1:nw)
    ! .. local ..
    double precision :: wpt(1:nw), x_loc(1:ndim), err
    integer          :: ix1, ix2, ix3

    if (it /= 0) return
    ! the cylindrical axis is the r = 0 face only
    if (neighbor_pole(-1,0,0,igrid) == 0) return
    ! process() runs before the solution is pulled back for output, so the
    ! host copy of w is stale unless we fetch this block ourselves
    ${GPU_UPDATE_HOST('ps(igrid)%w')}$

    ! transverse loops run over the whole block (ixI), not just its interior
    ! (ixO), so the pole layer's edges and corners are covered - in
    ! particular the cells where the axis meets the z physical boundary
    err = 0.0d0
    do ix3 = ixImin3, ixImax3
       do ix2 = ixImin2, ixImax2
          do ix1 = ixImin1, ixOmin1-1
             x_loc(1:ndim) = x(ix1,ix2,ix3,1:ndim)
             call analytic_state(x_loc, wpt)
             err = max(err, maxval(abs(w(ix1,ix2,ix3,&
                1:nwflux) - wpt(1:nwflux))))
          end do
       end do
    end do

    if (err > 1.0d-10) then
       write(*,*) 'pole ghost cells deviate from the exact solution by', err
       call mpistop('pole ghost-cell check failed')
    end if

  end subroutine check_pole_ghosts

end module mod_usr
