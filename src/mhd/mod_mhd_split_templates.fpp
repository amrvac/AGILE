#:mute
#:include "../mod_gpu_directives.fpp"
#:include "mod_mhd_templates.fpp"
#:endmute
#! Background splitting for mhd (mhd_b0_split): B = B0(x) + B1 with a static
#! B0. The grid holds B1 and e1 = p/(gamma-1) + rho v^2/2 + B1^2/2.
#!
#! B0 and J0 = curl B0 are static variables behind the flux variables (slots
#! b0_, j0_), set by usr_set_nwextra(x, wextra) with wextra = [B0, J0].
#!
#! This file is included after mod_mhd_templates.fpp and replaces
#!   get_flux, get_cmax, estimate_speeds_minmax,
#!   addsource_local, addsource_compact, addsource_geometry, errest_w.
#! A replaced routine stays available as mhd_<name>.
#:if PHYS == 'mhd' and defined('B0SPLIT')

#! B0 and J0
#:set NW_STATIC = 6

#! Keep the ordinary routines under the name mhd_<name>, for the split ones
#! to call. get_cmax() is the Fortran text of the ordinary routine; replace()
#! renames the routine in it. This has to come before the routine is
#! redefined below, while the name still means the ordinary one.
#:set mhd_get_cmax = get_cmax().replace('get_cmax', 'mhd_get_cmax')
#:set mhd_estimate_speeds_minmax = estimate_speeds_minmax().replace('estimate_speeds_minmax', 'mhd_estimate_speeds_minmax')
#:set mhd_addsource_local = addsource_local().replace('addsource_local', 'mhd_addsource_local')
#:set mhd_addsource_compact = addsource_compact().replace('addsource_compact', 'mhd_addsource_compact')
#:if GEOM != 'Cartesian'
#:set mhd_addsource_geometry = addsource_geometry().replace('addsource_geometry', 'mhd_addsource_geometry')
#:endif

#:def static_vars()
  !> First slots of the static B0 and J0 = curl B0
  integer, parameter, public              :: b0_=nw_flux+1, j0_=nw_flux+4
#:enddef

#! Placed in phys_init of mod_mhd_templates.fpp, after the flux variables
#:def register_static_vars()
    do idir = 1, 3
       idum = var_set_extravar('b0', 'b0', idir)
    end do
    do idir = 1, 3
       idum = var_set_extravar('j0', 'j0', idir)
    end do
    if (nw /= nw_phys) call mpistop("mhd_b0_split: B0 and J0 are not behind the flux variables")
#:enddef

#:def get_flux()
  !> Flux of rho, m, e1, B1, psi: the mhd flux without the terms of B0 alone
  subroutine get_flux(u, xC, flux_dim, flux)
    use mod_global_parameters, only: cmax_global
#:if defined('HYPERTC')
    use mod_global_parameters, only: smalldouble
#:endif
    ${GPU_ROUTINE_SEQ()}$
    real(dp), intent(in)  :: u(nw_phys)
    real(dp), intent(in)  :: xC(1:ndim)
    integer, intent(in)   :: flux_dim
    real(dp), intent(out) :: flux(nw_flux)
    real(dp)              :: rho, p, v(3), b0(3), b1(3), bt(3)
    real(dp)              :: vn, btn, ekin, emag, ptotal
    integer               :: idir

    rho     = u(iw_rho)
    p       = u(iw_e)
    do idir = 1, 3
       v(idir)  = u(iw_mom(idir))
       b1(idir) = u(iw_mag(idir))
       b0(idir) = u(b0_+idir-1)
       bt(idir) = b0(idir) + b1(idir)
    end do
    ! components along the face normal
    vn      = v(flux_dim)
    btn     = bt(flux_dim)

    ! no B0^2/2 in the magnetic energy and total pressure
    ekin   = 0.5_dp*rho*(v(1)**2 + v(2)**2 + v(3)**2)
    emag   = 0.5_dp*(b1(1)**2 + b1(2)**2 + b1(3)**2)
    ptotal = p + emag + b0(1)*b1(1) + b0(2)*b1(2) + b0(3)*b1(3)

    flux(iw_rho) = rho*vn

    ! momentum: rho v v - B B + B0 B0, induction: v B - B v with the total B
    do idir = 1, 3
       flux(iw_mom(idir)) = rho*v(idir)*vn - btn*b1(idir) - b1(flux_dim)*b0(idir)
       flux(iw_mag(idir)) = vn*bt(idir) - btn*v(idir)
    end do
    flux(iw_mom(flux_dim)) = flux(iw_mom(flux_dim)) + ptotal

    ! v_n (e1 + ptotal) - B_n (v.B1), with e1 = p/(gamma-1) + ekin + emag
    flux(iw_e) = vn*(p*inv_gamma_1 + ekin + emag + ptotal) &
         - btn*(v(1)*b1(1) + v(2)*b1(2) + v(3)*b1(3))

    ! GLM cleans B1
    flux(iw_mag(flux_dim)) = u(psi_)
    flux(psi_)             = cmax_global**2*b1(flux_dim)

#:if defined('N_TRACER')
  #:for i in range(1, N_TRACER_+1)
    flux(tracer(${i}$)) = u(tracer(${i}$))*vn
  #:endfor
#:endif

    ! heat flux, along the total field
#:if defined('HYPERTC_ANISO')
    flux(iw_e)         = flux(iw_e) + u(iw_qvec(flux_dim))
    do idir = 1, 3
       flux(iw_qvec(idir)) = 0.0_dp
    end do
#:elif defined('HYPERTC')
    flux(iw_e) = flux(iw_e) + u(iw_q)*btn &
         /sqrt(max(bt(1)**2 + bt(2)**2 + bt(3)**2, smalldouble**2))
    flux(iw_q) = 0.0_dp
#:endif

  end subroutine get_flux
#:enddef

#:def get_cmax()
${mhd_get_cmax}$

!> Largest signal speed, from the total field
pure real(dp) function get_cmax(u, x, flux_dim) result(wC)
  ${GPU_ROUTINE_SEQ()}$
  real(dp), intent(in)  :: u(nw_phys)
  real(dp), intent(in)  :: x(1:ndim)
  integer, intent(in)   :: flux_dim
  real(dp)              :: ut(nw_phys)
  integer               :: iw, idir

  do iw = 1, nw_phys
     ut(iw) = u(iw)
  end do
  do idir = 1, 3
     ut(iw_mag(idir)) = u(iw_mag(idir)) + u(b0_+idir-1)
  end do
  wC = mhd_get_cmax(ut, x, flux_dim)

end function get_cmax
#:enddef

#:def estimate_speeds_minmax()
${mhd_estimate_speeds_minmax}$

!> Fastest left- and right-going speeds, from the total field
subroutine estimate_speeds_minmax(uL, uR, xC, flux_dim, wL, wR)
  ${GPU_ROUTINE_SEQ()}$
  real(dp), intent(in)  :: uL(nw_phys), uR(nw_phys)
  real(dp), intent(in)  :: xC(ndim)
  integer, intent(in)   :: flux_dim
  real(dp), intent(out) :: wL, wR
  real(dp)              :: utL(nw_phys), utR(nw_phys)
  integer               :: iw, idir

  do iw = 1, nw_phys
     utL(iw) = uL(iw)
     utR(iw) = uR(iw)
  end do
  do idir = 1, 3
     utL(iw_mag(idir)) = uL(iw_mag(idir)) + uL(b0_+idir-1)
     utR(iw_mag(idir)) = uR(iw_mag(idir)) + uR(b0_+idir-1)
  end do
  call mhd_estimate_speeds_minmax(utL, utR, xC, flux_dim, wL, wR)

end subroutine estimate_speeds_minmax
#:enddef

#:def addsource_local()
${mhd_addsource_local}$

!> The mhd sources, and the two of the background: J0 x B0 and -J0.(v x B)
subroutine addsource_local(qdt, dtfactor, qtC, wCT, wCTprim, qt, wnew, x, dr, &
    qsourcesplit)
  ${GPU_ROUTINE_SEQ()}$
  real(dp), intent(in)     :: qdt, dtfactor, qtC, qt
  real(dp), intent(in)     :: wCT(nw_phys), wCTprim(nw_phys)
  real(dp), intent(in)     :: x(1:ndim), dr(ndim)
  real(dp), intent(inout)  :: wnew(nw_phys)
  logical, intent(in)      :: qsourcesplit
  real(dp)                 :: v(3), b0(3), j0(3), bt(3), vxb(3)
  integer                  :: idir

  call mhd_addsource_local(qdt, dtfactor, qtC, wCT, wCTprim, qt, wnew, x, dr, &
       qsourcesplit)
  if (qsourcesplit) return

  do idir = 1, 3
     v(idir)  = wCTprim(iw_mom(idir))
     b0(idir) = wCTprim(b0_+idir-1)
     bt(idir) = wCTprim(iw_mag(idir)) + b0(idir)
#:if GEOM == 'cylindrical'
     ! (r, z, phi) is left-handed: the cross products below change sign
     j0(idir) = -wCTprim(j0_+idir-1)
#:else
     j0(idir) = wCTprim(j0_+idir-1)
#:endif
  end do

  vxb(1) = v(2)*bt(3) - v(3)*bt(2)
  vxb(2) = v(3)*bt(1) - v(1)*bt(3)
  vxb(3) = v(1)*bt(2) - v(2)*bt(1)

  ! J0 x B0: the force of B0 on itself, left out of the flux.
  ! -J0.(v x B): from e1 = e - B0.B1 - B0^2/2
  wnew(iw_mom(1)) = wnew(iw_mom(1)) + qdt*(j0(2)*b0(3) - j0(3)*b0(2))
  wnew(iw_mom(2)) = wnew(iw_mom(2)) + qdt*(j0(3)*b0(1) - j0(1)*b0(3))
  wnew(iw_mom(3)) = wnew(iw_mom(3)) + qdt*(j0(1)*b0(2) - j0(2)*b0(1))
  wnew(iw_e)      = wnew(iw_e) - qdt*(j0(1)*vxb(1) + j0(2)*vxb(2) + j0(3)*vxb(3))

end subroutine addsource_local
#:enddef

#:def addsource_compact()
#! brings resistive_source, divergence_b, eglm_source and hypertc_source
${mhd_addsource_compact}$

!> Resistivity and GLM act on B1, conduction follows the total field
subroutine addsource_compact(qdt, dtfactor, qtC, wCTprim1, wCTprim2, wCTprim3, &
     xs1, xs2, xs3, qt, wnew, x, dx, qsourcesplit)
  ${GPU_ROUTINE_SEQ()}$
  real(dp), intent(in)     :: qdt, dtfactor, qtC, qt
  real(dp), intent(in)     :: wCTprim1(nw_phys,3),wCTprim2(nw_phys,3),wCTprim3(nw_phys,3)
  real(dp), intent(in)     :: xs1(3,ndim),xs2(3,ndim),xs3(3,ndim)
  real(dp), intent(in)     :: x(1:ndim), dx(1:ndim)
  real(dp), intent(inout)  :: wnew(nw_phys)
  logical, intent(in)      :: qsourcesplit
#:if defined('EGLM')
  real(dp)                 :: divb
#:endif
#:if defined('HYPERTC')
  real(dp)                 :: wt1(nw_phys,3), wt2(nw_phys,3), wt3(nw_phys,3)
  integer                  :: iw, k
#:endif
  integer                  :: idir

  if (qsourcesplit) return

#:if defined('RESISTIVE')
  ! the stencils hold B1, so B0 is not diffused
  call resistive_source(qdt, qtC, wCTprim1, wCTprim2, wCTprim3, &
       xs1, xs2, xs3, x, dx, wnew)
#:endif

#:if defined('EGLM')
  ! eglm_source adds -B1 div B1 to the momentum; the term is -B div B with
  ! the total field, so add -B0 div B1
  call eglm_source(qdt, wCTprim1, wCTprim2, wCTprim3, x, dx, wnew)
  divb = divergence_b(wCTprim1, wCTprim2, wCTprim3, x, dx)
  do idir = 1, 3
     wnew(iw_mom(idir)) = wnew(iw_mom(idir)) - qdt*wCTprim1(b0_+idir-1,2)*divb
  end do
#:endif

#:if defined('HYPERTC')
  ! copies of the stencils with the total field
  do k = 1, 3
     do iw = 1, nw_phys
        wt1(iw,k) = wCTprim1(iw,k)
        wt2(iw,k) = wCTprim2(iw,k)
        wt3(iw,k) = wCTprim3(iw,k)
     end do
     do idir = 1, 3
        wt1(iw_mag(idir),k) = wCTprim1(iw_mag(idir),k) + wCTprim1(b0_+idir-1,k)
        wt2(iw_mag(idir),k) = wCTprim2(iw_mag(idir),k) + wCTprim2(b0_+idir-1,k)
        wt3(iw_mag(idir),k) = wCTprim3(iw_mag(idir),k) + wCTprim3(b0_+idir-1,k)
     end do
  end do
  call hypertc_source(qdt, wt1, wt2, wt3, dx, wnew)
#:endif

end subroutine addsource_compact
#:enddef

#:if GEOM != 'Cartesian'
#:def addsource_geometry()
${mhd_addsource_geometry}$

!> Curvature terms of B1 alone, and of B0 with B1. Those of B0 alone are in
!> J0 x B0.
subroutine addsource_geometry(qdt, wprim, wnew, x, dAdV)
  ${GPU_ROUTINE_SEQ()}$
  real(dp), intent(in)     :: qdt
  real(dp), intent(in)     :: wprim(nw_phys)
  real(dp), intent(in)     :: x(1:ndim)
  real(dp), intent(in)     :: dAdV(1:ndim)
  real(dp), intent(inout)  :: wnew(nw_phys)
  real(dp)                 :: v(3), b0(3), b1(3), b0b1, inv_r
  integer                  :: idir
#:if GEOM == 'spherical'
  real(dp)                 :: cot_r
#:endif

  ! terms of B1 alone
  call mhd_addsource_geometry(qdt, wprim, wnew, x, dAdV)

  ! terms of B0 with B1
  do idir = 1, 3
     v(idir)  = wprim(iw_mom(idir))
     b0(idir) = wprim(b0_+idir-1)
     b1(idir) = wprim(iw_mag(idir))
  end do
  b0b1    = b0(1)*b1(1) + b0(2)*b1(2) + b0(3)*b1(3)

#:if GEOM == 'spherical'
  inv_r = 0.5_dp*dAdV(1)   ! <1/r>
  cot_r = dAdV(2)          ! <cot(theta)/r>
  wnew(iw_mom(1)) = wnew(iw_mom(1)) + qdt * 2.0_dp*b0(1)*b1(1) * inv_r
  wnew(iw_mom(2)) = wnew(iw_mom(2)) + qdt * ((b0b1 - 2.0_dp*b0(3)*b1(3)) * cot_r &
     + (b0(1)*b1(2) + b1(1)*b0(2)) * inv_r)
  wnew(iw_mom(3)) = wnew(iw_mom(3)) + qdt * ((b0(3)*b1(1) + b1(3)*b0(1)) * inv_r &
     + (b0(3)*b1(2) + b1(3)*b0(2)) * cot_r)
  wnew(iw_mag(2)) = wnew(iw_mag(2)) + qdt * (v(1)*b0(2) - v(2)*b0(1)) * inv_r
  wnew(iw_mag(3)) = wnew(iw_mag(3)) + qdt * ((v(1)*b0(3) - v(3)*b0(1)) * inv_r &
     + (v(2)*b0(3) - v(3)*b0(2)) * cot_r)
#:else
  inv_r = dAdV(1)          ! <1/r>
  wnew(iw_mom(1)) = wnew(iw_mom(1)) + qdt * (b0b1 - 2.0_dp*b0(3)*b1(3)) * inv_r
  wnew(iw_mom(3)) = wnew(iw_mom(3)) + qdt * (b0(3)*b1(1) + b1(3)*b0(1)) * inv_r
  wnew(iw_mag(3)) = wnew(iw_mag(3)) + qdt * (b0(3)*v(1) - b0(1)*v(3)) * inv_r
#:endif

end subroutine addsource_geometry
#:enddef
#:endif

#:def errest_w()
  !> Value of variable iw that the Lohner estimator looks at: the total
  !> field, and the energy with B0^2/2 + B0.B1
  pure double precision function errest_w(ix1, ix2, ix3, iw, igrid)
    use mod_global_parameters
    use mod_physics_vars, only: b0_
    ${GPU_ROUTINE_SEQ()}$
    integer, intent(in) :: ix1, ix2, ix3, iw, igrid
    double precision    :: b0, b1
    integer             :: idir

    errest_w = bg(1)%w(ix1, ix2, ix3, iw, igrid)
    if (iw >= iw_mag(1) .and. iw <= iw_mag(3)) then
       errest_w = errest_w + bg(1)%w(ix1, ix2, ix3, b0_+iw-iw_mag(1), igrid)
    else if (iw == iw_e) then
       do idir = 1, 3
          b0 = bg(1)%w(ix1, ix2, ix3, b0_+idir-1, igrid)
          b1 = bg(1)%w(ix1, ix2, ix3, iw_mag(idir), igrid)
          errest_w = errest_w + 0.5d0*b0**2 + b0*b1
       end do
    end if

  end function errest_w
#:enddef

#:endif
