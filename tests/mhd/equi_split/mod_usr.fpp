#:mute
#:include "mod_gpu_directives.fpp"
#:endmute

!> Splitting off a magnetohydrostatic atmosphere; shared by equi_split,
!> equi_split_cylindrical, equi_split_spherical and equi_split_thermal.
!>
!> The background is stratified along the oblique direction n, s = n.(x - xc),
!> with gravity -grav n and a field that turns with height:
!>   p = pa exp(-s/H),  B = ba exp(-s/2H) (cos(qs) e1 + sin(qs) e2),
!>   rho = (pa + ba^2/2)/(grav H) exp(-s/H),
!> so that grad p, rho g and J x B all matter.
!> setup = 'blob': a gust of wind plus blobs of density, pressure and twisted
!> field in it. rho0 and p0 are the fraction fsplit of the background and B0
!> is sqrt(fsplit) of it, in balance for any fsplit, so every fsplit is the
!> same problem; fsplit = 0 is the unsplit one.
!> setup = 'rest': the background alone, which has to stay at rest.
!> tvar > 0 makes g, and with it the temperature, vary as 1 + tvar sin(4 s);
!> bturn = F replaces the field by a uniform one along n, so that the
!> temperature varies along it.
!> All fields are written in Cartesian components, J as their true curl.
module mod_usr
  use mod_agile
  use mod_physics

  implicit none

  double precision, parameter :: nhat(3) = [1.0d0, 2.0d0, 2.0d0]/3.0d0
  double precision, parameter :: e1(3)   = [2.0d0, 1.0d0, -2.0d0]/3.0d0
  double precision, parameter :: e2(3)   = [-2.0d0, 2.0d0, -1.0d0]/3.0d0
  double precision  :: pa = 1.0d0, ba = 1.0d0, hscale = 0.5d0, grav = 1.0d0, qturn = 2.0d0
  double precision  :: blob_a(3) = [0.10d0, 0.06d0, -0.08d0], blob_w = 0.25d0
  double precision  :: blob_rho = 0.8d0, blob_p = 0.5d0
  double precision  :: v_gust(3) = [0.4d0, 0.3d0, -0.5d0]
  double precision  :: xc(3) = 0.0d0
  double precision  :: fsplit = 1.0d0
  double precision  :: rest_tol = 1.0d-11
  character(len=20) :: setup = 'blob'
  logical           :: is_rest = .false., bturn = .true.
  double precision  :: tvar = 0.0d0
  ${GPU_DECLARE_CREATE('pa, ba, hscale, grav, qturn, blob_a, blob_w, blob_rho, blob_p, v_gust, xc, fsplit, is_rest, bturn, tvar')}$

contains

  subroutine usr_init()
    use mod_comm_lib, only: mpistop
    integer :: n

    namelist /usr_list/ setup, fsplit, xc, rest_tol, tvar, bturn

    do n = 1, size(par_files)
       open(unitpar, file=trim(par_files(n)), status='old')
       read(unitpar, usr_list, end=111)
111    close(unitpar)
    end do

    usr_init_one_grid  => initonegrid_usr
    usr_process_global => final_state
    select case (trim(setup))
    case ('blob')
       is_rest = .false.
    case ('rest')
       is_rest = .true.
    case default
       call mpistop("equi_split: setup is 'blob' or 'rest'")
    end select
    ${GPU_UPDATE_DEVICE('pa, ba, hscale, grav, qturn, blob_a, blob_w, blob_rho, blob_p, v_gust, xc, fsplit, is_rest, bturn, tvar')}$

#:if defined('COOLING')
    unit_length        = 1.0d9
    unit_temperature   = 1.0d6
    unit_numberdensity = 1.0d8
#:endif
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
#:elif GEOM == 'spherical'
    e(:,1) = [sin(x(2))*cos(x(3)), sin(x(2))*sin(x(3)), cos(x(2))]
    e(:,2) = [cos(x(2))*cos(x(3)), cos(x(2))*sin(x(3)), -sin(x(2))]
    e(:,3) = [-sin(x(3)), cos(x(3)), 0.0d0]
    xcart  = x(1)*e(:,1)
#:else
    xcart  = x
    e(:,1) = [1.0d0, 0.0d0, 0.0d0]
    e(:,2) = [0.0d0, 1.0d0, 0.0d0]
    e(:,3) = [0.0d0, 0.0d0, 1.0d0]
#:endif
  end subroutine cart_basis

  !> Background at x, in local components
  pure subroutine background(x, rho, p, b, j)
    ${GPU_ROUTINE_SEQ()}$
    double precision, intent(in)  :: x(1:ndim)
    double precision, intent(out) :: rho, p, b(3), j(3)

    double precision :: xcart(3), e(3,3), s, es, c1, c2, d1, d2, bc(3), jc(3)
    integer          :: i

    call cart_basis(x, xcart, e)
    s   = nhat(1)*(xcart(1) - xc(1)) + nhat(2)*(xcart(2) - xc(2)) &
          + nhat(3)*(xcart(3) - xc(3))
    es  = exp(-s/hscale)
    p   = pa*es
    rho = pa/(grav*(1.0d0 + tvar*sin(4.0d0*s))*hscale)*es
    if (bturn) rho = rho*(pa + 0.5d0*ba**2)/pa
    c1  = ba*sqrt(es)*cos(qturn*s)
    c2  = ba*sqrt(es)*sin(qturn*s)
    d1  = -0.5d0*c1/hscale - qturn*c2
    d2  = -0.5d0*c2/hscale + qturn*c1
    do i = 1, 3
       bc(i) = c1*e1(i) + c2*e2(i)
       ! J = n x dB/ds, with n x e1 = e2 and n x e2 = -e1
       jc(i) = d1*e2(i) - d2*e1(i)
       if (.not. bturn) then
          bc(i) = ba*nhat(i)
          jc(i) = 0.0d0
       end if
    end do
    do i = 1, 3
       b(i) = e(1,i)*bc(1) + e(2,i)*bc(2) + e(3,i)*bc(3)
       j(i) = e(1,i)*jc(1) + e(2,i)*jc(2) + e(3,i)*jc(3)
    end do
  end subroutine background

  pure subroutine usr_b0_field(x, b0f)
    ${GPU_ROUTINE_SEQ()}$
    double precision, intent(in)  :: x(1:ndim)
    double precision, intent(out) :: b0f(3)
    double precision              :: rho, p, b(3), j(3)

    call background(x, rho, p, b, j)
    b0f = sqrt(fsplit)*b
  end subroutine usr_b0_field

  pure subroutine usr_j0_field(x, j0f)
    ${GPU_ROUTINE_SEQ()}$
    double precision, intent(in)  :: x(1:ndim)
    double precision, intent(out) :: j0f(3)
    double precision              :: rho, p, b(3), j(3)

    call background(x, rho, p, b, j)
    j0f = sqrt(fsplit)*j
  end subroutine usr_j0_field

  pure subroutine usr_equilibrium(x, rho0, p0)
    ${GPU_ROUTINE_SEQ()}$
    double precision, intent(in)  :: x(1:ndim)
    double precision, intent(out) :: rho0, p0
    double precision              :: b(3), j(3)

    call background(x, rho0, p0, b, j)
    rho0 = fsplit*rho0
    p0   = fsplit*p0
  end subroutine usr_equilibrium

  pure real(dp) function gravity_field(wCT, x, idim) result(field)
    ${GPU_ROUTINE_SEQ()}$
    real(dp), intent(in) :: wCT(nw_phys)
    real(dp), intent(in) :: x(1:ndim)
    integer, value, intent(in) :: idim
    double precision     :: xcart(3), e(3,3), s

    call cart_basis(x, xcart, e)
    s = nhat(1)*(xcart(1) - xc(1)) + nhat(2)*(xcart(2) - xc(2)) &
        + nhat(3)*(xcart(3) - xc(3))
    field = -grav*(1.0d0 + tvar*sin(4.0d0*s))*(e(1,idim)*nhat(1) + e(2,idim)*nhat(2) + e(3,idim)*nhat(3))
  end function gravity_field

  !> Initial state at x as the grid holds it: deviations from the split part
  pure subroutine state_at(x, u)
    ${GPU_ROUTINE_SEQ()}$
    double precision, intent(in)  :: x(1:ndim)
    double precision, intent(out) :: u(1:nw_phys)
    double precision              :: rho, p, b(3), j(3), v(3), vc(3), bc(3)
    double precision              :: xcart(3), e(3,3), d(3), g, w2, rho1, p1
    integer                       :: i

    call background(x, rho, p, b, j)
    rho1 = (1.0d0 - fsplit)*rho
    p1   = (1.0d0 - fsplit)*p
    b    = (1.0d0 - sqrt(fsplit))*b
    v    = 0.0d0
    if (.not. is_rest) then
       call cart_basis(x, xcart, e)
       d  = xcart - xc
       w2 = blob_w**2
       g  = exp(-(d(1)**2 + d(2)**2 + d(3)**2)/w2)
       bc(1) = -2.0d0*g/w2*(d(2)*blob_a(3) - d(3)*blob_a(2))
       bc(2) = -2.0d0*g/w2*(d(3)*blob_a(1) - d(1)*blob_a(3))
       bc(3) = -2.0d0*g/w2*(d(1)*blob_a(2) - d(2)*blob_a(1))
       vc = v_gust*g
       do i = 1, 3
          b(i) = b(i) + e(1,i)*bc(1) + e(2,i)*bc(2) + e(3,i)*bc(3)
          v(i) = e(1,i)*vc(1) + e(2,i)*vc(2) + e(3,i)*vc(3)
       end do
       rho1 = rho1 + blob_rho*g
       rho  = rho + blob_rho*g
       p1   = p1 + blob_p*g
    end if

    u              = 0.0d0
    u(iw_rho)      = rho1
    u(iw_mom(1:3)) = rho*v
    u(iw_mag(1:3)) = b
    u(iw_e)        = p1*inv_gamma_1 + 0.5d0*rho*(v(1)**2 + v(2)**2 + v(3)**2) &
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

  !> At time_max: the mean squares of the full state, which do not depend on
  !> fsplit up to the discretisation error; at rest, stop if the gas moved
  subroutine final_state(iit, qt)
    use mod_comm_lib, only: mpistop
    integer, intent(in)          :: iit
    double precision, intent(in) :: qt
    double precision             :: mx, mxg, sm(9), smg(9), u(nw_phys), rho, p, b(3), dv
    integer                      :: iigrid, igrid, ix1, ix2, ix3
    logical, save                :: done = .false.

    if (done .or. qt < time_max) return
    done = .true.

    ${GPU_UPDATE_HOST('bg(1)%w')}$
#:if GEOM != 'Cartesian'
    ${GPU_UPDATE_HOST('bgeo%dvolume')}$
#:endif
    mx = 0.0d0
    sm = 0.0d0
    do iigrid = 1, igridstail
       igrid = igrids(iigrid)
       do ix3 = ixMlo3, ixMhi3
          do ix2 = ixMlo2, ixMhi2
             do ix1 = ixMlo1, ixMhi1
                u   = bg(1)%w(ix1,ix2,ix3,1:nw_phys,igrid)
#:if GEOM == 'Cartesian'
                dv  = rnode(rpdx1_,igrid)*rnode(rpdx2_,igrid)*rnode(rpdx3_,igrid)
#:else
                dv  = bgeo%dvolume(ix1,ix2,ix3,igrid)
#:endif
                rho = u(iw_rho) + u(rho0_)
                p   = gamma_1*(u(iw_e) - 0.5d0*sum(u(iw_mom(1:3))**2)/rho &
                      - 0.5d0*sum(u(iw_mag(1:3))**2)) + u(p0_)
                b   = u(iw_mag(1:3)) + u(b0_:b0_+2)
                sm  = sm + dv*[1.0d0, rho**2, p**2, u(iw_mom(1:3))**2, b**2]
                mx  = max(mx, maxval(abs(u(iw_mom(1:3)))))
             end do
          end do
       end do
    end do
    call MPI_ALLREDUCE(mx, mxg, 1, MPI_DOUBLE_PRECISION, MPI_MAX, icomm, ierrmpi)
    call MPI_ALLREDUCE(sm, smg, 9, MPI_DOUBLE_PRECISION, MPI_SUM, icomm, ierrmpi)

    if (mype == 0) write(*,'(a,8es20.12)') ' equi_split: <rho^2> <p^2> <m^2> <B^2> ', &
       smg(2:9)/smg(1)
    if (.not. is_rest) return
    if (mype == 0) write(*,'(a,es11.4,a,es9.2,a)') &
       ' equi_split: max |momentum| ', mxg, '  (bound ', rest_tol, ')'
    if (mxg > rest_tol) call mpistop('equi_split: the atmosphere did not stay at rest')
    if (mype == 0) write(*,'(a)') ' equi_split: check passed'
  end subroutine final_state

end module mod_usr
