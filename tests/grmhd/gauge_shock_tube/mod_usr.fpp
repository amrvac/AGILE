!> Shock tube with gauge effects (Porth et al. 2017, BHAC paper, Sect. 3.1).
!>
!> One Riemann problem (Eq. 79, adiabatic index 2) run in flat spacetime with
!> six constant 3+1 gauges (Table 3), set in &coord_list:
!>
!>   case  alpha  beta^x  (gamma_11, gamma_22, gamma_33)
!>    A     1      0       (1, 1, 1)
!>    B     2      0       (1, 1, 1)
!>    C     1      0.4     (1, 1, 1)
!>    D     1      0       (4, 1, 1)
!>    E     1      0       (1, 4, 1)
!>    F     2      0.4     (4, 9, 1)
!>
!> With T = alpha t and X^i = sqrt(gamma_ii) (x^i + beta^i t) the metric is
!> Minkowski, and the Eulerian observers are at rest there. So every case is
!> case A seen in other coordinates: Eulerian (orthonormal-frame) quantities
!> agree at the same (T, X), with v^i = v_hat^i/sqrt(gamma_ii) and
!> B^i = B_hat^i/sqrt(gamma_ii) for the coordinate components. The initial
!> data below are the Minkowski-frame state mapped this way, and the par
!> files choose the domain so that it is X in [-1/2, 1/2] at t = 0.
module mod_usr
  use mod_agile
  use mod_physics

  implicit none

contains

  subroutine usr_init()

    usr_init_one_grid => initonegrid_usr

    call phys_activate()

  end subroutine usr_init

  subroutine initonegrid_usr(ixGmin1,ixGmin2,ixGmin3,ixGmax1,ixGmax2,ixGmax3,&
       ixmin1,ixmin2,ixmin3,ixmax1,ixmax2,ixmax3,w,x)
    use mod_metric, only: coord_g11, coord_g22, coord_g33
    integer, intent(in)             :: ixGmin1,ixGmin2,ixGmin3,ixGmax1,ixGmax2,&
       ixGmax3, ixmin1,ixmin2,ixmin3,ixmax1,ixmax2,ixmax3
    double precision, intent(in)    :: x(ixGmin1:ixGmax1,ixGmin2:ixGmax2,&
       ixGmin3:ixGmax3,1:ndim)
    double precision, intent(inout) :: w(ixGmin1:ixGmax1,ixGmin2:ixGmax2,&
         ixGmin3:ixGmax3,1:nw)
    integer                         :: ix1, ix2, ix3
    double precision                :: x_mink

    do ix3 = ixGmin3, ixGmax3
       do ix2 = ixGmin2, ixGmax2
          do ix1 = ixGmin1, ixGmax1
             ! Minkowski-frame position at t = 0
             x_mink = sqrt(coord_g11) * x(ix1,ix2,ix3,1)

             ! fluid at rest: the primitive slots hold lfac*v^i = 0
             w(ix1,ix2,ix3,mom(1)) = 0.0d0
             w(ix1,ix2,ix3,mom(2)) = 0.0d0
             w(ix1,ix2,ix3,mom(3)) = 0.0d0
             w(ix1,ix2,ix3,mag(1)) = 0.5d0 / sqrt(coord_g11)
             w(ix1,ix2,ix3,mag(3)) = 0.0d0 / sqrt(coord_g33)
             if (x_mink < 0.0d0) then
                w(ix1,ix2,ix3,rho_)   = 1.0d0
                w(ix1,ix2,ix3,p_)     = 1.0d0
                w(ix1,ix2,ix3,mag(2)) = 1.0d0 / sqrt(coord_g22)
             else
                w(ix1,ix2,ix3,rho_)   = 0.125d0
                w(ix1,ix2,ix3,p_)     = 0.1d0
                w(ix1,ix2,ix3,mag(2)) = -1.0d0 / sqrt(coord_g22)
             end if
             w(ix1,ix2,ix3,psi_) = 0.0d0
          end do
       end do
    end do

    call phys_to_conserved(ixGmin1,ixGmin2,ixGmin3,ixGmax1,ixGmax2,ixGmax3,&
       ixmin1,ixmin2,ixmin3,ixmax1,ixmax2,ixmax3,w,x)

  end subroutine initonegrid_usr

end module mod_usr
