#:mute
#:include "../mod_gpu_directives.fpp"
#:endmute

!> Start-up check of the background split off by mhd_b0_split, mhd_equi_split
!> and mhd_equi_thermal
module mod_check_background

#:if defined('B0SPLIT')
  use mod_global_parameters
  use mod_comm_lib, only: mpistop
  implicit none
  private

  public :: check_background

  double precision, parameter :: tol = 1.0d-5

contains

  !> Stop unless J0 = curl B0, div B0 = 0 and, with mhd_equi_split, the
  !> background is in force balance
  subroutine check_background()
    integer          :: iigrid, igrid, ix1, ix2, ix3
    double precision :: x(3), dxc(3), err_curl, err_div, err_force, p_min
    double precision :: max_curl, max_div, max_force, min_p, err(3)

    if (any(flux_method == fs_hllc .or. flux_method == fs_hlld)) call mpistop(&
         "mhd_b0_split: flux_scheme must be tvdlf or hll")

    max_curl  = 0.0d0
    max_div   = 0.0d0
    max_force = 0.0d0
    min_p     = huge(1.0d0)
    ${GPU_PARALLEL_LOOP_GANG("private(igrid) reduction(max:max_curl,max_div,max_force) reduction(min:min_p)")}$
    do iigrid = 1, igridstail
       igrid = igrids(iigrid)
       ${GPU_LOOP_VECTOR("collapse(3) reduction(max:max_curl,max_div,max_force) reduction(min:min_p) private(x, dxc, err_curl, err_div, err_force, p_min)")}$
       do ix3 = ixMlo3, ixMhi3
          do ix2 = ixMlo2, ixMhi2
             do ix1 = ixMlo1, ixMhi1
                x(1)   = bgeo%x(ix1,ix2,ix3,1,igrid)
                x(2)   = bgeo%x(ix1,ix2,ix3,2,igrid)
                x(3)   = bgeo%x(ix1,ix2,ix3,3,igrid)
                dxc(1) = bgeo%x(ix1+1,ix2,ix3,1,igrid) - x(1)
                dxc(2) = bgeo%x(ix1,ix2+1,ix3,2,igrid) - x(2)
                dxc(3) = bgeo%x(ix1,ix2,ix3+1,3,igrid) - x(3)
                call background_errors(x, dxc, err_curl, err_div, err_force, p_min)
                max_curl  = max(max_curl, err_curl)
                max_div   = max(max_div, err_div)
                max_force = max(max_force, err_force)
                min_p     = min(min_p, p_min)
             end do
          end do
       end do
    end do

    call MPI_ALLREDUCE([max_curl, max_div, max_force], err, 3, MPI_DOUBLE_PRECISION, &
         MPI_MAX, icomm, ierrmpi)
    if (mype == 0) write(*,'(2(a,es9.2))') &
         ' B0 splitting: relative error of J0 = curl B0: ', err(1), ', of div B0 = 0: ', err(2)
    if (err(1) > tol) call mpistop("mhd_b0_split: usr_j0_field is not the curl of usr_b0_field")
    if (err(2) > tol) call mpistop("mhd_b0_split: usr_b0_field is not divergence free")

#:if defined('EQUISPLIT')
    if (mype == 0) write(*,'(a,es9.2)') &
         ' Equilibrium splitting: relative error of -grad p0 + rho0 g + J0 x B0 = 0: ', err(3)
    if (err(3) > tol) call mpistop("mhd_equi_split: the equilibrium is not in force balance")
#:endif

#:if defined('EQUITHERMAL')
    if (min_p <= 0.0d0) call mpistop("mhd_equi_thermal: rho0 and p0 must be positive")
#:if not defined('COOLING') and not defined('HYPERTC')
    if (mype == 0) write(*,'(a)') &
         ' WARNING: mhd_equi_thermal has no effect without cooling or conduction'
#:endif
#:endif

  end subroutine check_background

  !> Errors at x relative to the largest term; p_min = min(rho0, p0)
  subroutine background_errors(x, dxc, err_curl, err_div, err_force, p_min)
    use mod_usr, only: usr_j0_field
    ${GPU_ROUTINE_SEQ()}$
    double precision, intent(in)  :: x(3), dxc(3)
    double precision, intent(out) :: err_curl, err_div, err_force, p_min
    double precision              :: b0(3), j0(3), rho0, p0, db(3,3), dp(3), dl(3)
    double precision              :: curl(3), div, grav(3), jxb(3), largest, cot_r

    call background_at(x, b0, rho0, p0)
    call usr_j0_field(x, j0)
    call background_gradient(x, dxc, dl, db, dp)
    p_min = min(rho0, p0)

    largest = maxval(abs(db))
#:if GEOM == 'cylindrical'
    ! (r, z, phi)
    curl(1) = db(2,3) - db(3,2)
    curl(2) = db(3,1) + b0(3)/x(1) - db(1,3)
    curl(3) = db(1,2) - db(2,1)
    div     = db(1,1) + b0(1)/x(1) + db(2,2) + db(3,3)
    largest = max(largest, maxval(abs(b0))/x(1))
#:elif GEOM == 'spherical'
    cot_r   = cos(x(2))/(x(1)*sin(x(2)))
    curl(1) = db(3,2) + cot_r*b0(3) - db(2,3)
    curl(2) = db(1,3) - db(3,1) - b0(3)/x(1)
    curl(3) = db(2,1) + b0(2)/x(1) - db(1,2)
    div     = db(1,1) + 2.0d0*b0(1)/x(1) + db(2,2) + cot_r*b0(2) + db(3,3)
    largest = max(largest, maxval(abs(b0))*max(1.0d0/x(1), abs(cot_r)))
#:else
    curl(1) = db(3,2) - db(2,3)
    curl(2) = db(1,3) - db(3,1)
    curl(3) = db(2,1) - db(1,2)
    div     = db(1,1) + db(2,2) + db(3,3)
#:endif
    ! 1e-6 B0/dl: round-off of the differences
    largest  = max(largest, maxval(abs(j0))) + 1.0d-6*maxval(abs(b0))/minval(dl) + tiny(1.0d0)
    err_curl = maxval(abs(curl - j0))/largest
    err_div  = abs(div)/largest

    jxb(1) = j0(2)*b0(3) - j0(3)*b0(2)
    jxb(2) = j0(3)*b0(1) - j0(1)*b0(3)
    jxb(3) = j0(1)*b0(2) - j0(2)*b0(1)
#:if GEOM == 'cylindrical'
    ! (r, z, phi) is left-handed
    jxb = -jxb
#:endif
    call gravity_at(x, grav)
    largest   = max(maxval(abs(dp)), maxval(abs(rho0*grav)), maxval(abs(jxb)), &
         1.0d-6*p0/minval(dl), tiny(1.0d0))
    err_force = maxval(abs(-dp + rho0*grav + jxb))/largest

  end subroutine background_errors

  !> db(i,k) = d(B0_i)/dl_k and dp(k) = d(p0)/dl_k, with dl the cell size as a
  !> length: fourth-order differences over 1 % of a cell
  subroutine background_gradient(x, dxc, dl, db, dp)
    ${GPU_ROUTINE_SEQ()}$
    double precision, intent(in)  :: x(3), dxc(3)
    double precision, intent(out) :: dl(3), db(3,3), dp(3)
    double precision, parameter   :: weight(4) = [1.0d0, -8.0d0, 8.0d0, -1.0d0]/12.0d0
    double precision, parameter   :: shift(4)  = [-2.0d0, -1.0d0, 1.0d0, 2.0d0]
    double precision              :: xs(3), b0(3), rho0, p0
    integer                       :: k, n

    dl = abs(dxc)
#:if GEOM == 'cylindrical'
    dl(3) = dl(3)*x(1)
#:elif GEOM == 'spherical'
    dl(2) = dl(2)*x(1)
    dl(3) = dl(3)*x(1)*sin(x(2))
#:endif

    db = 0.0d0
    dp = 0.0d0
    do k = 1, 3
       do n = 1, 4
          ! set in full every time: nvfortran -Minline miscompiles a reused xs
          xs(1) = x(1) + merge(1.0d-2*shift(n)*abs(dxc(1)), 0.0d0, k == 1)
          xs(2) = x(2) + merge(1.0d-2*shift(n)*abs(dxc(2)), 0.0d0, k == 2)
          xs(3) = x(3) + merge(1.0d-2*shift(n)*abs(dxc(3)), 0.0d0, k == 3)
          call background_at(xs, b0, rho0, p0)
          db(1:3,k) = db(1:3,k) + weight(n)*b0(1:3)/(1.0d-2*dl(k))
          dp(k)     = dp(k) + weight(n)*p0/(1.0d-2*dl(k))
       end do
    end do

  end subroutine background_gradient

  subroutine background_at(x, b0, rho0, p0)
    use mod_usr, only: usr_b0_field#{if defined('EQUISPLIT')}#, usr_equilibrium#{endif}#
    ${GPU_ROUTINE_SEQ()}$
    double precision, intent(in)  :: x(3)
    double precision, intent(out) :: b0(3), rho0, p0

    rho0 = 0.0d0
    p0   = 0.0d0
    call usr_b0_field(x, b0)
#:if defined('EQUISPLIT')
    call usr_equilibrium(x, rho0, p0)
#:endif

  end subroutine background_at

  subroutine gravity_at(x, grav)
#:if defined('GRAVITY')
    use mod_usr, only: gravity_field
    use mod_physics_vars, only: nw_phys
#:endif
    ${GPU_ROUTINE_SEQ()}$
    double precision, intent(in)  :: x(3)
    double precision, intent(out) :: grav(3)
#:if defined('GRAVITY')
    double precision              :: w(nw_phys)
    integer                       :: idim

    w = 0.0d0
    do idim = 1, 3
       grav(idim) = gravity_field(w, x, idim)
    end do
#:else

    grav = 0.0d0
#:endif

  end subroutine gravity_at
#:endif

end module mod_check_background
