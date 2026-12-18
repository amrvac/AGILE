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

#:set NW_STATIC = 6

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
    v(1:3)  = u(iw_mom(1:3))
    b1(1:3) = u(iw_mag(1:3))
    b0(1:3) = u(b0_:b0_+2)
    bt(1:3) = b0(1:3) + b1(1:3)
    vn      = v(flux_dim)
    btn     = bt(flux_dim)

    ekin   = 0.5_dp*rho*(v(1)**2 + v(2)**2 + v(3)**2)
    emag   = 0.5_dp*(b1(1)**2 + b1(2)**2 + b1(3)**2)
    ptotal = p + emag + b0(1)*b1(1) + b0(2)*b1(2) + b0(3)*b1(3)

    flux(iw_rho) = rho*vn

    do idir = 1, 3
       flux(iw_mom(idir)) = rho*v(idir)*vn - btn*b1(idir) - b1(flux_dim)*b0(idir)
       flux(iw_mag(idir)) = vn*bt(idir) - btn*v(idir)
    end do
    flux(iw_mom(flux_dim)) = flux(iw_mom(flux_dim)) + ptotal

    flux(iw_e) = vn*(p*inv_gamma_1 + ekin + emag + ptotal) &
         - btn*(v(1)*b1(1) + v(2)*b1(2) + v(3)*b1(3))

    ! GLM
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
    flux(iw_qvec(1:3)) = 0.0_dp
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

  ut = u
  ut(iw_mag(1:3)) = u(iw_mag(1:3)) + u(b0_:b0_+2)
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

  utL = uL
  utR = uR
  utL(iw_mag(1:3)) = uL(iw_mag(1:3)) + uL(b0_:b0_+2)
  utR(iw_mag(1:3)) = uR(iw_mag(1:3)) + uR(b0_:b0_+2)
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

  call mhd_addsource_local(qdt, dtfactor, qtC, wCT, wCTprim, qt, wnew, x, dr, &
       qsourcesplit)
  if (qsourcesplit) return

  v(1:3)  = wCTprim(iw_mom(1:3))
  b0(1:3) = wCTprim(b0_:b0_+2)
  j0(1:3) = wCTprim(j0_:j0_+2)
  bt(1:3) = wCTprim(iw_mag(1:3)) + b0(1:3)
#:if GEOM == 'cylindrical'
  ! (r, z, phi) is left-handed
  j0(1:3) = -j0(1:3)
#:endif

  vxb(1) = v(2)*bt(3) - v(3)*bt(2)
  vxb(2) = v(3)*bt(1) - v(1)*bt(3)
  vxb(3) = v(1)*bt(2) - v(2)*bt(1)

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
  real(dp)                 :: b0(3), divb
#:endif
#:if defined('HYPERTC')
  real(dp)                 :: wt1(nw_phys,3), wt2(nw_phys,3), wt3(nw_phys,3)
#:endif

  if (qsourcesplit) return

#:if defined('RESISTIVE')
  call resistive_source(qdt, qtC, wCTprim1, wCTprim2, wCTprim3, &
       xs1, xs2, xs3, x, dx, wnew)
#:endif

#:if defined('EGLM')
  ! -B div B in the momentum has the total field
  call eglm_source(qdt, wCTprim1, wCTprim2, wCTprim3, x, dx, wnew)
  b0(1:3) = wCTprim1(b0_:b0_+2,2)
  divb    = divergence_b(wCTprim1, wCTprim2, wCTprim3, x, dx)
  wnew(iw_mom(1:3)) = wnew(iw_mom(1:3)) - qdt*b0(1:3)*divb
#:endif

#:if defined('HYPERTC')
  wt1 = wCTprim1
  wt2 = wCTprim2
  wt3 = wCTprim3
  wt1(iw_mag(1:3),:) = wt1(iw_mag(1:3),:) + wt1(b0_:b0_+2,:)
  wt2(iw_mag(1:3),:) = wt2(iw_mag(1:3),:) + wt2(b0_:b0_+2,:)
  wt3(iw_mag(1:3),:) = wt3(iw_mag(1:3),:) + wt3(b0_:b0_+2,:)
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
#:if GEOM == 'spherical'
  real(dp)                 :: cot_r
#:endif

  call mhd_addsource_geometry(qdt, wprim, wnew, x, dAdV)

  v(1:3)  = wprim(iw_mom(1:3))
  b0(1:3) = wprim(b0_:b0_+2)
  b1(1:3) = wprim(iw_mag(1:3))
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
  pure double precision function errest_w(ix, iw, igrid)
    use mod_global_parameters
    use mod_physics_vars, only: b0_
    ${GPU_ROUTINE_SEQ()}$
    integer, intent(in) :: ix(3), iw, igrid
    double precision    :: b0(3), b1(3)

    errest_w = bg(1)%w(ix(1), ix(2), ix(3), iw, igrid)
    if (iw >= iw_mag(1) .and. iw <= iw_mag(3)) then
       errest_w = errest_w + bg(1)%w(ix(1), ix(2), ix(3), b0_+iw-iw_mag(1), igrid)
    else if (iw == iw_e) then
       b0 = bg(1)%w(ix(1), ix(2), ix(3), b0_:b0_+2, igrid)
       b1 = bg(1)%w(ix(1), ix(2), ix(3), iw_mag(1):iw_mag(3), igrid)
       errest_w = errest_w + 0.5d0*(b0(1)**2 + b0(2)**2 + b0(3)**2) &
            + b0(1)*b1(1) + b0(2)*b1(2) + b0(3)*b1(3)
    end if

  end function errest_w
#:enddef

#:endif
