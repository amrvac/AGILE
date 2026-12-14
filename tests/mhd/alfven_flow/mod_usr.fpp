#:mute
#:include "mod_gpu_directives.fpp"
#:endmute

!> An Alfven wave carried by a fast uniform flow in a periodic box: the test
!> for the GLM face states of B_n and psi (modify_face_states in the mhd
!> templates; Dedner et al. 2002, Eq. 42, upstream MPI-AMRVAC's
!> mhd_modify_wLR).
!>
!> rho = p = 1, v = (u0, 0, 0) and B = va (cos theta_b, sin theta_b, 0)
!> carry a linear Alfven wave with wave vector k = 2 pi wave_k:
!>   dv = dv_amp e cos(k.x),  dB = -sqrt(rho) dv,  e = k x B/|k x B|.
!> The defaults give beta 1.6, B at 45 degrees to the flow and
!> u0 = 3 va = 3.36, about twice the fast speed along x. With
!> k/2pi = (6, 0, 4) the wave varies along z, where B has no component, so
!> the normal field of the z-faces swings through zero with the wave.
!>
!> The flow makes c_h = cmax_global 4.9, against a fast speed of 1.7 along z.
!> If B_n and psi take an LLF flux at that local speed instead of their GLM
!> face values, HLLD grows a mode 2.5 cells long along z: at t = 0.3 the
!> density is off by 3.8e-2 and its grid-scale content along z (the rms of
!> its second difference) is 3.0e-2, against 2.2e-4 and 1.2e-5 with them,
!> as in upstream MPI-AMRVAC. check_box stops the run at time_max, before
!> its last log line, so that the test fails, when either exceeds
!> max_drho_tol or d2z_tol.
module mod_usr
  use mod_agile
  use mod_physics

  implicit none

  !> flow speed along x
  double precision :: u0 = 3.36d0
  !> Alfven speed |B|/sqrt(rho)
  double precision :: va = 1.12d0
  !> angle of B to x, in the x-y plane (degrees)
  double precision :: theta_b = 45.0d0
  !> wave vector over 2 pi; the box must hold whole wavelengths
  double precision :: wave_k(3) = [6.0d0, 0.0d0, 4.0d0]
  !> |dv| of the wave
  double precision :: dv_amp = 0.033d0
  !> bounds checked at time_max: max |rho - 1| and the rms of
  !> rho(k+1) - 2 rho(k) + rho(k-1) along z
  double precision :: max_drho_tol = 1.0d-3
  double precision :: d2z_tol = 1.0d-4

contains

  !> Read the &usr_list namelist from every par file given on the command line
  subroutine params_read_user(files)
    use mod_global_parameters, only: unitpar
    character(len=*), dimension(:), intent(in) :: files
    integer :: n
    namelist /usr_list/ u0, va, theta_b, wave_k, dv_amp, max_drho_tol, d2z_tol

    do n = 1, size(files)
       open(unitpar, file=trim(files(n)), status='old')
       read(unitpar, usr_list, end=111)
111    close(unitpar)
    end do

  end subroutine params_read_user

  subroutine usr_init()

    call params_read_user(par_files)
    usr_init_one_grid  => initonegrid_usr
    usr_process_global => check_box

    call phys_activate()

  end subroutine usr_init

  !> Primitive state (rho, v1, v2, v3, p, b1, b2, b3) at x
  subroutine state_prim(x, q)
    double precision, intent(in)  :: x(3)
    double precision, intent(out) :: q(8)
    ! .. local ..
    double precision :: th, b0(3), k(3), e(3), c

    th = theta_b*dpi/180.0d0
    b0 = va*[cos(th), sin(th), 0.0d0]
    k  = 2.0d0*dpi*wave_k
    e  = [k(2)*b0(3) - k(3)*b0(2), k(3)*b0(1) - k(1)*b0(3), &
          k(1)*b0(2) - k(2)*b0(1)]
    e  = e/sqrt(sum(e**2))
    c  = dv_amp*cos(sum(k*x))
    q(1)   = 1.0d0
    q(2:4) = [u0, 0.0d0, 0.0d0] + c*e
    q(5)   = 1.0d0
    q(6:8) = b0 - c*e

  end subroutine state_prim

  subroutine initonegrid_usr(ixGmin1,ixGmin2,ixGmin3,ixGmax1,ixGmax2,ixGmax3,&
     ixmin1,ixmin2,ixmin3,ixmax1,ixmax2,ixmax3,w,x)
    integer, intent(in)             :: ixGmin1,ixGmin2,ixGmin3,ixGmax1,ixGmax2,&
       ixGmax3, ixmin1,ixmin2,ixmin3,ixmax1,ixmax2,ixmax3
    double precision, intent(in)    :: x(ixGmin1:ixGmax1,ixGmin2:ixGmax2,&
       ixGmin3:ixGmax3,1:ndim)
    double precision, intent(inout) :: w(ixGmin1:ixGmax1,ixGmin2:ixGmax2,&
       ixGmin3:ixGmax3,1:nw)
    ! .. local ..
    double precision :: q(8)
    integer          :: ix1, ix2, ix3

    do ix3 = ixmin3, ixmax3
       do ix2 = ixmin2, ixmax2
          do ix1 = ixmin1, ixmax1
             call state_prim(x(ix1,ix2,ix3,1:3), q)
             w(ix1,ix2,ix3,:)      = 0.0d0
             w(ix1,ix2,ix3,rho_)   = q(1)
             w(ix1,ix2,ix3,mom(1)) = q(1)*q(2)
             w(ix1,ix2,ix3,mom(2)) = q(1)*q(3)
             w(ix1,ix2,ix3,mom(3)) = q(1)*q(4)
             w(ix1,ix2,ix3,mag(1)) = q(6)
             w(ix1,ix2,ix3,mag(2)) = q(7)
             w(ix1,ix2,ix3,mag(3)) = q(8)
             w(ix1,ix2,ix3,e_)     = q(5)/(mhd_gamma - 1.0d0) &
                + 0.5d0*q(1)*sum(q(2:4)**2) + 0.5d0*sum(q(6:8)**2)
          end do
       end do
    end do

  end subroutine initonegrid_usr

  !> At time_max: the largest density deviation and the grid-scale content
  !> of the density along z (second differences inside each block, so no
  !> ghost cell is read). Stops the run if either is above its bound.
  subroutine check_box(iit, qt)
    use mod_comm_lib, only: mpistop
    integer, intent(in)          :: iit
    double precision, intent(in) :: qt
    ! .. local ..
    double precision :: loc(2), glob(2), mx, mxg, d2, rms_d2
    integer          :: iigrid, igrid, ix1, ix2, ix3
    logical, save    :: done = .false.

    if (done .or. qt < time_max) return
    done = .true.

    ${GPU_UPDATE_HOST('bg(1)%w')}$

    loc = 0.0d0
    mx  = 0.0d0
    do iigrid = 1, igridstail
       igrid = igrids(iigrid)
       associate(w => ps(igrid)%w)
       do ix3 = ixMlo3, ixMhi3
          do ix2 = ixMlo2, ixMhi2
             do ix1 = ixMlo1, ixMhi1
                mx = max(mx, abs(w(ix1,ix2,ix3,rho_) - 1.0d0))
                if (ix3 > ixMlo3 .and. ix3 < ixMhi3) then
                   d2 = w(ix1,ix2,ix3+1,rho_) - 2.0d0*w(ix1,ix2,ix3,rho_) &
                      + w(ix1,ix2,ix3-1,rho_)
                   loc(1) = loc(1) + d2**2
                   loc(2) = loc(2) + 1.0d0
                end if
             end do
          end do
       end do
       end associate
    end do
    call MPI_ALLREDUCE(loc, glob, 2, MPI_DOUBLE_PRECISION, MPI_SUM, icomm, &
       ierrmpi)
    call MPI_ALLREDUCE(mx, mxg, 1, MPI_DOUBLE_PRECISION, MPI_MAX, icomm, &
       ierrmpi)
    rms_d2 = sqrt(glob(1)/glob(2))

    if (mype == 0) then
       write(unitterm,'(a,es11.4)') ' alfven_flow: at t = ', qt
       write(unitterm,'(a,es11.4,a,es9.2,a)') '   max |rho - 1|           ', &
          mxg, '  (bound ', max_drho_tol, ')'
       write(unitterm,'(a,es11.4,a,es9.2,a)') '   rms d2(rho) along z     ', &
          rms_d2, '  (bound ', d2z_tol, ')'
    end if
    if (mxg > max_drho_tol .or. rms_d2 > d2z_tol) call mpistop( &
       'alfven_flow: the density grew a grid-scale mode along z; the GLM &
       &face states of B_n and psi (modify_face_states) are missing or wrong')
    if (mype == 0) write(unitterm,'(a)') ' alfven_flow: check passed'

  end subroutine check_box

end module mod_usr
