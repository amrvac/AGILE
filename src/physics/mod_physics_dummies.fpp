#:mute
#:include "../mod_gpu_directives.fpp"
#:endmute
! Dummy routines which can be overwritten by a physics-dependent implementation
! On non-Cray compilers, these call mpistop with a descriptive message.
! On Cray, STOP cannot be inlined into OpenACC kernels, so dummies just return -1. 

#! Static variables behind the flux variables (a split-off background): their
#! number, their slot parameters and their registration. A physics module
#! places static_vars() in phys_vars and register_static_vars() in phys_init;
#! a splitting overlay such as mhd/mod_mhd_split_templates.fpp fills them in.
#:set NW_STATIC = 0

#:def static_vars()
#:enddef

#:def register_static_vars()
#:enddef

#:def errest_w()
  !> Value of variable iw that the Lohner estimator looks at
  pure double precision function errest_w(ix1, ix2, ix3, iw, igrid)
    use mod_global_parameters
    ${GPU_ROUTINE_SEQ()}$
    integer, intent(in) :: ix1, ix2, ix3, iw, igrid

    errest_w = bg(1)%w(ix1, ix2, ix3, iw, igrid)

  end function errest_w
#:enddef

#:def estimate_speeds_minmax()
subroutine estimate_speeds_minmax(uL, uR, xC, flux_dim, wL, wR)
#ifndef _CRAYFTN
  use mod_comm_lib, only: mpistop
#endif
  ${GPU_ROUTINE_SEQ()}$
  real(dp), intent(in)  :: uL(nw_phys), uR(nw_phys)
  real(dp), intent(in)  :: xC(ndim)
  integer, intent(in)   :: flux_dim
  real(dp), intent(out) :: wL, wR

#ifndef _CRAYFTN
  call mpistop("estimate_speeds_minmax not implemented for this physics module")
#endif
  wL = -1._dp
  wR = -1._dp

end subroutine estimate_speeds_minmax
#:enddef


#! The star-region solvers (hllc, hlld) share one frame in mod_finite_volume,
#! STAR_SOLVER, which calls two hooks per solver: estimate_speeds_<solver>
#! and <solver>_flux. These are the stand-ins for a physics module that does
#! not implement a solver; read_par_files rejects the scheme for it first.
#:set star_solvers = ['hllc', 'hlld']

#:def star_speeds_dummy(solver)
subroutine estimate_speeds_${solver}$(uL, uR, xC, flux_dim, sL, sR)
#ifndef _CRAYFTN
  use mod_comm_lib, only: mpistop
#endif
  ${GPU_ROUTINE_SEQ()}$
  real(dp), intent(in)  :: uL(nw_phys), uR(nw_phys)
  real(dp), intent(in)  :: xC(ndim)
  integer,  intent(in)  :: flux_dim
  real(dp), intent(out) :: sL, sR

#ifndef _CRAYFTN
  call mpistop("estimate_speeds_${solver}$ not implemented for this physics module")
#endif
  sL = -1._dp
  sR = -1._dp

end subroutine estimate_speeds_${solver}$
#:enddef


#:def star_flux_dummy(solver)
subroutine ${solver}$_flux(uL, uR, flux_l, flux_r, sL, sR, flux_dim, F, degenerate)
#ifndef _CRAYFTN
  use mod_comm_lib, only: mpistop
#endif
  ${GPU_ROUTINE_SEQ()}$
  real(dp), intent(inout) :: uL(nw_phys), uR(nw_phys)
  real(dp), intent(in)    :: flux_l(nw_flux), flux_r(nw_flux)
  real(dp), intent(in)    :: sL, sR
  integer,  intent(in)    :: flux_dim
  real(dp), intent(out)   :: F(nw_flux)
  logical,  intent(out)   :: degenerate

#ifndef _CRAYFTN
  call mpistop("${solver}$_flux not implemented for this physics module")
#endif
  F = 0._dp
  degenerate = .true.

end subroutine ${solver}$_flux
#:enddef


#:def estimate_speeds_hllc()
$:star_speeds_dummy('hllc')
#:enddef

#:def hllc_flux()
$:star_flux_dummy('hllc')
#:enddef

#:def estimate_speeds_hlld()
$:star_speeds_dummy('hlld')
#:enddef

#:def hlld_flux()
$:star_flux_dummy('hlld')
#:enddef


#:def addsource_nonlocal()
subroutine addsource_nonlocal(qdt, dtfactor, qtC, wCTprim, qt, wnew, x, dx, idir, &
     qsourcesplit)
  ${GPU_ROUTINE_SEQ()}$

  real(dp), intent(in)     :: qdt, dtfactor, qtC, qt
  real(dp), intent(in)     :: wCTprim(nw_phys,5)
  real(dp), intent(in)     :: x(1:ndim), dx(1:ndim)
  real(dp), intent(inout)  :: wnew(nw_phys)
  integer, intent(in)      :: idir
  logical, intent(in)      :: qsourcesplit


end subroutine addsource_nonlocal
#:enddef

#:def addsource_compact()
subroutine addsource_compact(qdt, dtfactor, qtC, wCTprim1, wCTprim2, wCTprim3, &
     xs1, xs2, xs3, qt, wnew, x, dx, qsourcesplit)
  ${GPU_ROUTINE_SEQ()}$

  real(dp), intent(in)     :: qdt, dtfactor, qtC, qt
  real(dp), intent(in)     :: wCTprim1(nw_phys,3),wCTprim2(nw_phys,3),wCTprim3(nw_phys,3)
  !> positions (bgeo%x) of the stencil points of wCTprim1..3: xs1(k,:) is the
  !> position of wCTprim1(:,k), k = 1, 2, 3 the lower neighbour, the cell
  !> itself and the upper neighbour along direction 1, and so on
  real(dp), intent(in)     :: xs1(3,ndim),xs2(3,ndim),xs3(3,ndim)
  real(dp), intent(in)     :: x(1:ndim), dx(1:ndim)
  real(dp), intent(inout)  :: wnew(nw_phys)
  logical, intent(in)      :: qsourcesplit


end subroutine addsource_compact
#:enddef

#:def addsource_geometry()
subroutine addsource_geometry(qdt, wprim, wnew, x, dAdV)
#ifndef _CRAYFTN
  use mod_comm_lib, only: mpistop
#endif
  ${GPU_ROUTINE_SEQ()}$
  real(dp), intent(in)     :: qdt
  real(dp), intent(in)     :: wprim(nw_phys)
  real(dp), intent(in)     :: x(1:ndim)
  !> (upper minus lower face area) / cell volume, per direction
  real(dp), intent(in)     :: dAdV(1:ndim)
  real(dp), intent(inout)  :: wnew(nw_phys)

#ifndef _CRAYFTN
  call mpistop("curvilinear geometry not implemented for this physics module")
#endif

end subroutine addsource_geometry
#:enddef

#:def fix_prim_state()
!> Make a reconstructed primitive face state admissible before it is handed to
!> the Riemann solver. Genuinely empty by default: a physics module without
!> auxiliary variables and without a floor of its own needs nothing here, and
!> the call is inlined away.
pure subroutine fix_prim_state(u)
  ${GPU_ROUTINE_SEQ()}$
  real(dp), intent(inout) :: u(nw_phys)

end subroutine fix_prim_state
#:enddef

#:def modify_face_states()
!> Adjust the two primitive face states of one face together, after
!> fix_prim_state and before the Riemann solver (upstream MPI-AMRVAC's
!> phys_modify_wLR). Empty by default; MHD sets the GLM face values of B_n
!> and psi there.
pure subroutine modify_face_states(uL, uR, flux_dim)
  ${GPU_ROUTINE_SEQ()}$
  real(dp), intent(inout) :: uL(nw_phys), uR(nw_phys)
  integer,  intent(in)    :: flux_dim

end subroutine modify_face_states
#:enddef

! Physics modules with auxiliary variables (nwaux > 0) that are derived from
! the conserved state override these. get_aux has a physics-specific signature
! and is only called by that physics' own to_primitive and set_aux, so
! everyone else needs no default for it.
#:def get_aux()
#:enddef

#:def set_aux()
!> Overwrite the auxiliary slots of a conserved state with the values
!> consistent with its other components. Genuinely empty by default: it is
!> called by set_aux_all, prolong_2nd and coarsen_grid for every physics, and
!> a physics module without auxiliaries has nothing to refresh.
pure subroutine set_aux(u)
  ${GPU_ROUTINE_SEQ()}$
  real(dp), intent(inout) :: u(nw_phys)

end subroutine set_aux
#:enddef
