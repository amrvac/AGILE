#:mute
#:include "../mod_gpu_directives.fpp"
#:endmute

!> Start-up check of a split-off background (mhd_b0_split): the code stops
!> unless J0 = curl B0 and div B0 = 0. Without splitting there is nothing to
!> check.
module mod_check_background
  use mod_global_parameters
  use mod_comm_lib, only: mpistop
  implicit none
  private

  public :: check_background

#:if defined('B0SPLIT')
  double precision, parameter :: tol = 1.0d-5
#:endif

contains

#:if not defined('B0SPLIT')
  subroutine check_background()
  end subroutine check_background
#:else
  subroutine check_background()
    integer          :: iigrid, igrid, ix1, ix2, ix3
    double precision :: x(3), dxc(3), err_curl, err_div
    double precision :: max_curl, max_div, err(2)

    if (any(flux_method == fs_hllc .or. flux_method == fs_hlld)) call mpistop(&
         "mhd_b0_split: flux_scheme must be tvdlf or hll")
#:if defined('MHD_ENERGY_ONLY')
    call mpistop("mhd_b0_split is not compatible with mhd_energy_only")
#:endif

    max_curl = 0.0d0
    max_div  = 0.0d0
    ${GPU_PARALLEL_LOOP_GANG("private(igrid) reduction(max:max_curl,max_div)")}$
    do iigrid = 1, igridstail
       igrid = igrids(iigrid)
       ${GPU_LOOP_VECTOR("collapse(3) reduction(max:max_curl,max_div) private(x, dxc, err_curl, err_div)")}$
       do ix3 = ixMlo3, ixMhi3
          do ix2 = ixMlo2, ixMhi2
             do ix1 = ixMlo1, ixMhi1
                x(1)   = bgeo%x(ix1,ix2,ix3,1,igrid)
                x(2)   = bgeo%x(ix1,ix2,ix3,2,igrid)
                x(3)   = bgeo%x(ix1,ix2,ix3,3,igrid)
                dxc(1) = bgeo%x(ix1+1,ix2,ix3,1,igrid) - x(1)
                dxc(2) = bgeo%x(ix1,ix2+1,ix3,2,igrid) - x(2)
                dxc(3) = bgeo%x(ix1,ix2,ix3+1,3,igrid) - x(3)
                call background_errors(x, dxc, err_curl, err_div)
                max_curl = max(max_curl, err_curl)
                max_div  = max(max_div, err_div)
             end do
          end do
       end do
    end do

    call MPI_ALLREDUCE([max_curl, max_div], err, 2, MPI_DOUBLE_PRECISION, &
         MPI_MAX, icomm, ierrmpi)
    if (mype == 0) write(*,'(2(a,es9.2))') &
         ' B0 splitting: relative error of J0 = curl B0: ', err(1), ', of div B0 = 0: ', err(2)
    if (err(1) > tol) call mpistop("mhd_b0_split: J0 is not the curl of B0 in usr_set_nwextra")
    if (err(2) > tol) call mpistop("mhd_b0_split: B0 in usr_set_nwextra is not divergence free")

  end subroutine check_background

  !> Errors of curl B0 = J0 and div B0 = 0 at x, relative to the largest term
  subroutine background_errors(x, dxc, err_curl, err_div)
    use mod_usr, only: usr_set_nwextra
    ${GPU_ROUTINE_SEQ()}$
    double precision, intent(in)  :: x(3), dxc(3)
    double precision, intent(out) :: err_curl, err_div
    double precision              :: bj(6), b0(3), j0(3), db(3,3), dl(3)
    double precision              :: curl(3), div, largest, cot_r, b0max
    integer                       :: i, k

    call usr_set_nwextra(x, bj)
    do i = 1, 3
       b0(i) = bj(i)
       j0(i) = bj(3+i)
    end do
    call background_gradient(x, dxc, dl, db)

    b0max   = max(abs(b0(1)), abs(b0(2)), abs(b0(3)))
    largest = 0.0d0
    do k = 1, 3
       do i = 1, 3
          largest = max(largest, abs(db(i,k)))
       end do
    end do
#:if GEOM == 'cylindrical'
    ! (r, z, phi)
    curl(1) = db(2,3) - db(3,2)
    curl(2) = db(3,1) + b0(3)/x(1) - db(1,3)
    curl(3) = db(1,2) - db(2,1)
    div     = db(1,1) + b0(1)/x(1) + db(2,2) + db(3,3)
    largest = max(largest, b0max/x(1))
#:elif GEOM == 'spherical'
    cot_r   = cos(x(2))/(x(1)*sin(x(2)))
    curl(1) = db(3,2) + cot_r*b0(3) - db(2,3)
    curl(2) = db(1,3) - db(3,1) - b0(3)/x(1)
    curl(3) = db(2,1) + b0(2)/x(1) - db(1,2)
    div     = db(1,1) + 2.0d0*b0(1)/x(1) + db(2,2) + cot_r*b0(2) + db(3,3)
    largest = max(largest, b0max*max(1.0d0/x(1), abs(cot_r)))
#:else
    curl(1) = db(3,2) - db(2,3)
    curl(2) = db(1,3) - db(3,1)
    curl(3) = db(2,1) - db(1,2)
    div     = db(1,1) + db(2,2) + db(3,3)
#:endif
    ! 1e-6 B0/dl: round-off of the differences
    largest  = max(largest, abs(j0(1)), abs(j0(2)), abs(j0(3))) &
         + 1.0d-6*b0max/min(dl(1), dl(2), dl(3)) + tiny(1.0d0)
    err_curl = max(abs(curl(1) - j0(1)), abs(curl(2) - j0(2)), abs(curl(3) - j0(3)))/largest
    err_div  = abs(div)/largest

  end subroutine background_errors

  !> db(i,k) = d(B0_i)/dl_k, with dl the cell size as a length: fourth-order
  !> differences over 1 % of a cell
  subroutine background_gradient(x, dxc, dl, db)
    use mod_usr, only: usr_set_nwextra
    ${GPU_ROUTINE_SEQ()}$
    double precision, intent(in)  :: x(3), dxc(3)
    double precision, intent(out) :: dl(3), db(3,3)
    double precision, parameter   :: weight(4) = [1.0d0, -8.0d0, 8.0d0, -1.0d0]/12.0d0
    double precision, parameter   :: shift(4)  = [-2.0d0, -1.0d0, 1.0d0, 2.0d0]
    double precision              :: xs(3), bj(6)
    integer                       :: i, k, n

    do k = 1, 3
       dl(k) = abs(dxc(k))
    end do
#:if GEOM == 'cylindrical'
    dl(3) = dl(3)*x(1)
#:elif GEOM == 'spherical'
    dl(2) = dl(2)*x(1)
    dl(3) = dl(3)*x(1)*sin(x(2))
#:endif

    do k = 1, 3
       do i = 1, 3
          db(i,k) = 0.0d0
       end do
       do n = 1, 4
          ! set in full every time: nvfortran -Minline miscompiles a reused xs
          xs(1) = x(1) + merge(1.0d-2*shift(n)*abs(dxc(1)), 0.0d0, k == 1)
          xs(2) = x(2) + merge(1.0d-2*shift(n)*abs(dxc(2)), 0.0d0, k == 2)
          xs(3) = x(3) + merge(1.0d-2*shift(n)*abs(dxc(3)), 0.0d0, k == 3)
          call usr_set_nwextra(xs, bj)
          do i = 1, 3
             db(i,k) = db(i,k) + weight(n)*bj(i)/(1.0d-2*dl(k))
          end do
       end do
    end do

  end subroutine background_gradient
#:endif

end module mod_check_background
