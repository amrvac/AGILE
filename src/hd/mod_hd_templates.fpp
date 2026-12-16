#:mute
#:include "../mod_gpu_directives.fpp"
#:endmute
#:if PHYS == 'hd'

#:if defined('N_TRACER')
#:set N_TRACER_ = N_TRACER
#:else
#:set N_TRACER_ = 0
#:endif

#:def phys_vars()

  integer, parameter :: dp = kind(0.0d0)
  integer, parameter, public              :: nw_phys=2+ndim+${N_TRACER_}$
  integer, parameter, public              :: nw_flux=2+ndim+${N_TRACER_}$

  !> Number of leading variables the MUSCL reconstruction limits (1:nw_recon).
  !> Slots nw_recon+1:nw_phys are left to fix_prim_state, which must rebuild
  !> them before the Riemann solver reads the face state.
  integer, parameter, public              :: nw_recon=nw_flux

  !> Whether an energy equation is used
  logical, public                         :: hd_energy = .true.
  ${GPU_DECLARE_COPYIN('hd_energy')}$

  !> Index of the density (in the w array)
  integer, public                         :: rho_
  ${GPU_DECLARE_CREATE('rho_')}$

  !> Indices of the momentum density
  integer, allocatable, public            :: mom(:)
  ${GPU_DECLARE_CREATE('mom')}$

#:if defined('N_TRACER')
  !> Indices of the tracers
  integer, public                         :: tracer(${N_TRACER_}$)
  ${GPU_DECLARE_CREATE('tracer')}$
#:endif

  !> Index of the energy density (-1 if not present)
  integer, public                         :: e_
  ${GPU_DECLARE_CREATE('e_')}$

  !> Index of the gas pressure (-1 if not present) should equal e_
  integer, public                         :: p_
  ${GPU_DECLARE_CREATE('p_')}$

  !> The adiabatic index
  double precision, public                :: hd_gamma = 5.d0/3.0d0
  double precision, public                :: gamma_1, inv_gamma_1
  ${GPU_DECLARE_COPYIN('hd_gamma')}$
  ${GPU_DECLARE_CREATE('gamma_1, inv_gamma_1')}$

  !> The adiabatic constant
  double precision, public                :: hd_adiab = 1.0d0
  ${GPU_DECLARE_COPYIN('hd_adiab')}$

  !> The helium abundance
  double precision, public                :: He_abundance=0.1d0
  ${GPU_DECLARE_COPYIN('He_abundance')}$

  !> Number of tracer species
  integer, public                         :: hd_n_tracer = 0
  ${GPU_DECLARE_COPYIN('hd_n_tracer')}$

  !> Whether plasma is partially ionized
  logical, public                         :: hd_partial_ionization = .false.
  ${GPU_DECLARE_COPYIN('hd_partial_ionization')}$
  
  !> Whether to use gravity
  logical, public                         :: hd_gravity = .false.
  ${GPU_DECLARE_COPYIN('hd_gravity')}$

  !> switch for radiative cooling
  logical, public                         :: hd_radiative_cooling = .false.
  ${GPU_DECLARE_COPYIN('hd_radiative_cooling')}$

  !> Allows overruling default corner filling (for debug mode, since otherwise corner primitives fail)
  logical, public                         :: hd_force_diagonal = .true.
  ${GPU_DECLARE_COPYIN('hd_force_diagonal')}$

  !> Whether particles module is added
  logical, public                         :: hd_particles = .false.
  ${GPU_DECLARE_COPYIN('hd_particles')}$

  !> switch for source user
  logical, public                         :: hd_source_usr = .false.
  ${GPU_DECLARE_COPYIN('hd_source_usr')}$

  !> Smallest gas pressure allowed in a reconstructed face state, applied by
  !> fix_prim_state. Zero, the default, clips only negative values.
  double precision, public                :: hd_small_pressure = 0.0d0
  !> Smallest density allowed in a reconstructed face state
  double precision, public                :: hd_small_density  = 0.0d0
  ${GPU_DECLARE_COPYIN('hd_small_pressure,hd_small_density')}$

#:enddef

#:def read_params()
    !> Read this module's parameters from a file
  subroutine read_params(files)
    use mod_global_parameters
    character(len=*), intent(in) :: files(:)
    integer                      :: n

    namelist /hd_list/ hd_energy, hd_gamma, hd_adiab, hd_partial_ionization,&
        hd_force_diagonal, hd_particles, hd_gravity, hd_n_tracer, hd_radiative_cooling, He_abundance, &
      hd_source_usr, hd_small_pressure, hd_small_density

    do n = 1, size(files)
       open(unitpar, file=trim(files(n)), status="old")
       read(unitpar, hd_list, end=111)
111    close(unitpar)
    end do

    if (hd_small_pressure < 0.0d0) call mpistop(&
       "hd_small_pressure should be positive.")
    if (hd_small_density < 0.0d0) call mpistop(&
       "hd_small_density should be positive.")

    ${GPU_UPDATE_DEVICE('hd_energy, hd_gamma, hd_adiab, hd_partial_ionization, hd_force_diagonal, hd_particles, hd_gravity, hd_n_tracer, hd_radiative_cooling, He_abundance, hd_source_usr')}$
    ${GPU_UPDATE_DEVICE('hd_small_pressure, hd_small_density')}$

  end subroutine read_params
#:enddef

#:def phys_activate() 
  subroutine phys_activate()
    call phys_init()
  end subroutine phys_activate
#:enddef
#:def phys_units()
  subroutine phys_units()
    use mod_global_parameters
    double precision :: mp, kB
    double precision :: a,b

    !> here no SI_UNIT used by default, to be implemented
    mp = mp_cgs
    kB = kB_cgs
    !> eq_state_units by default, to be implemented
    a = 1.d0+4.d0*He_abundance
    b = 2.d0+3.d0*He_abundance

    if(unit_density/=1.d0 .or. unit_numberdensity/=1.d0) then
      if(unit_density/=1.d0) then
        unit_numberdensity=unit_density/(a*mp)
      else if(unit_numberdensity/=1.d0) then
        unit_density=a*mp*unit_numberdensity
      end if
      if(unit_temperature/=1.d0) then
        unit_pressure=b*unit_numberdensity*kB*unit_temperature
        unit_velocity=dsqrt(unit_pressure/unit_density)
        if(unit_length/=1.d0) then
          unit_time=unit_length/unit_velocity
        else if(unit_time/=1.d0) then
          unit_length=unit_velocity*unit_time
        end if
      else if(unit_pressure/=1.d0) then
        unit_temperature=unit_pressure/(b*unit_numberdensity*kB)
        unit_velocity=dsqrt(unit_pressure/unit_density)
        if(unit_length/=1.d0) then
          unit_time=unit_length/unit_velocity
        else if(unit_time/=1.d0) then
          unit_length=unit_velocity*unit_time
        end if
      else if(unit_velocity/=1.d0) then
        unit_pressure=unit_density*unit_velocity**2
        unit_temperature=unit_pressure/(b*unit_numberdensity*kB)
        if(unit_length/=1.d0) then
          unit_time=unit_length/unit_velocity
        else if(unit_time/=1.d0) then
          unit_length=unit_velocity*unit_time
        end if
      else if(unit_time/=1.d0) then
        unit_velocity=unit_length/unit_time
        unit_pressure=unit_density*unit_velocity**2
        unit_temperature=unit_pressure/(b*unit_numberdensity*kB)
      end if
    else if(unit_temperature/=1.d0) then
      ! units of temperature and velocity are dependent
      if(unit_pressure/=1.d0) then
        unit_numberdensity=unit_pressure/(b*unit_temperature*kB)
        unit_density=a*mp*unit_numberdensity
        unit_velocity=dsqrt(unit_pressure/unit_density)
        if(unit_length/=1.d0) then
          unit_time=unit_length/unit_velocity
        else if(unit_time/=1.d0) then
          unit_length=unit_velocity*unit_time
        end if
      end if
    else if(unit_pressure/=1.d0) then
      if(unit_velocity/=1.d0) then
        unit_density=unit_pressure/unit_velocity**2
        unit_numberdensity=unit_density/(a*mp)
        unit_temperature=unit_pressure/(b*unit_numberdensity*kB)
        if(unit_length/=1.d0) then
          unit_time=unit_length/unit_velocity
        else if(unit_time/=1.d0) then
          unit_length=unit_velocity*unit_time
        end if
      else if(unit_time/=0.d0) then
        unit_velocity=unit_length/unit_time
        unit_density=unit_pressure/unit_velocity**2
        unit_numberdensity=unit_density/(a*mp)
        unit_temperature=unit_pressure/(b*unit_numberdensity*kB)
      end if
    end if
    unit_mass=unit_density*unit_length**3

    ${GPU_UPDATE_DEVICE('unit_density, unit_numberdensity, unit_temperature, unit_pressure, unit_velocity, unit_length, unit_time, unit_mass')}$
  end subroutine phys_units
#:enddef
  
#:def phys_init()
    !> Initialize the module
  subroutine phys_init()
    use mod_global_parameters
!    use mod_particles, only: particles_init
    #:if defined('COOLING')
    use mod_radiative_cooling, only: rc_fl, radiative_cooling_init_params, radiative_cooling_init
#:endif

    call read_params(par_files)
    call phys_units()

    phys_energy  = hd_energy
    phys_total_energy  = hd_energy
    phys_internal_e = .false.
    phys_gamma = hd_gamma
    phys_partial_ionization=hd_partial_ionization
    gamma_1 = hd_gamma - 1.0d0
    inv_gamma_1 = 1.0d0/gamma_1
    ${GPU_UPDATE_DEVICE('physics_type, phys_energy, phys_total_energy, phys_internal_e, phys_gamma, phys_partial_ionization, gamma_1, inv_gamma_1')}$

    phys_write_info => hd_write_info

    use_particles = hd_particles

    ! Determine flux variables
    rho_ = var_set_rho()
    ${GPU_UPDATE_DEVICE('rho_')}$

    allocate(mom(ndir))
    mom(:) = var_set_momentum(ndir)
    ${GPU_UPDATE_DEVICE('mom')}$

    ! Set index of energy variable
    if (hd_energy) then
       e_ = var_set_energy()
       p_ = e_
    else
       e_ = -1
       p_ = -1
    end if
    ${GPU_UPDATE_DEVICE('e_,p_')}$

    ! Whether diagonal ghost cells are required for the physics
    phys_req_diagonal = .false.

    if (hd_force_diagonal) then
       ! ensure corners are filled, otherwise divide by zero when getting primitives
       !  --> only for debug purposes
       phys_req_diagonal = .true.
    endif

#:if defined('N_TRACER')
    #:for i in range(1, N_TRACER_+1)
        tracer(${i}$) = var_set_fluxvar("trc", "trp", ${i}$, need_bc=.false.)
    #:endfor
    ${GPU_UPDATE_DEVICE('tracer')}$
#:endif

    ! set number of variables which need update ghostcells
    nwgc=nwflux
    ${GPU_UPDATE_DEVICE('nwgc')}$

    ! Define custom flux types:
    if (.not. allocated(flux_type)) then
       allocate(flux_type(ndir, nw_flux))
       flux_type = flux_default
    else if (any(shape(flux_type) /= [ndir, nw_flux])) then
       call mpistop("phys_check error: flux_type has wrong shape")
    end if
    ${GPU_UPDATE_DEVICE('flux_type')}$
    
! use cycle, needs to be dealt with:    
!    ! Initialize particles module
!    if (hd_particles) then
!       call particles_init()
!       phys_req_diagonal = .true.
!    end if

    nvector      = 1 ! No. vector vars
    allocate(iw_vector(nvector))
    iw_vector(1) = mom(1) - 1
    ${GPU_UPDATE_DEVICE('nvector, iw_vector')}$
    ${GPU_UPDATE_DEVICE('phys_req_diagonal')}$

#:if defined('COOLING')
    call radiative_cooling_init_params(phys_gamma,He_abundance)
    call radiative_cooling_init(rc_fl)
    ${GPU_UPDATE_DEVICE('rc_fl')}$
    ${GPU_ENTER_DATA_COPYIN('rc_fl%tcool,rc_fl%Lcool, rc_fl%Yc')}$
#:endif

  end subroutine phys_init
#:enddef

#:def phys_get_dt()
  subroutine phys_get_dt(w, x, dx, dtnew)
#:if defined('GRAVITY')
  use mod_usr, only: gravity_field
#:endif    
  ${GPU_ROUTINE_SEQ()}$
    real(dp), intent(in)   :: w(nw_phys), x(1:ndim), dx(1:ndim)
    real(dp), intent(out)  :: dtnew
    ! .. local ..
    integer                :: idim
    real(dp)               :: field

    dtnew = huge(1.0d0)
    
#:if defined('GRAVITY')
    do idim = 1, ndim
       field = gravity_field(w, x, idim)
       field = max( abs(field), epsilon(1.0d0) )
       dtnew = min( dtnew, 1_dp / sqrt( field/dx(idim) ) )
    end do
#:endif    
    
  end subroutine phys_get_dt
#:enddef  

#:def addsource_local()
subroutine addsource_local(qdt, dtfactor, qtC, wCT, wCTprim, qt, wnew, x, dr, &
    qsourcesplit)
#:if defined('GRAVITY')
  use mod_usr, only: gravity_field
#:endif    
#:if defined('COOLING')
  use mod_radiative_cooling, only: rc_fl, radiative_cooling_add_source
#:endif
#:if defined('SOURCE_USR')
  use mod_usr, only: addsource_usr
#:endif
  ${GPU_ROUTINE_SEQ()}$

  real(dp), intent(in)     :: qdt, dtfactor, qtC, qt
  real(dp), intent(in)     :: wCT(nw_phys), wCTprim(nw_phys)
  real(dp), intent(in)     :: x(1:ndim), dr(ndim)
  real(dp), intent(inout)  :: wnew(nw_phys)
  logical, intent(in)      :: qsourcesplit
  ! .. local ..
  integer                  :: idim
  real(dp)                 :: field

  if (.not. qsourcesplit) then 
     !---------------------------------
     ! unsplit sources
     !---------------------------------

#:if defined('GRAVITY')
     do idim = 1, ndim
        field = gravity_field(wCT, x, idim)
        wnew(iw_mom(idim)) = wnew(iw_mom(idim)) + qdt * field * wCT(iw_rho)
        wnew(iw_e)         = wnew(iw_e) + qdt * field * wCT(iw_mom(idim))
     end do
#:endif  

#:if defined('COOLING')
     call radiative_cooling_add_source(qdt,wCT,wCTprim,wnew,x)
#:endif

#:if defined('SOURCE_USR')
     call addsource_usr(qdt, qt, wCT, wCTprim, wnew, x, .false.)
#:endif

  else
     !---------------------------------
     ! split sources     
     !---------------------------------

     ! Not yet implemented

  end if

end subroutine addsource_local
#:enddef

#:if GEOM == 'spherical'
!> Geometric source terms of the spherical (r, theta, phi) momentum equations.
!>
!> Writing the momentum equations in flux-divergence form in a curvilinear
!> coordinate system leaves over curvature terms which are added here. Every
!> geometric prefactor is taken from the discrete dAdV = (A_upper - A_lower)/dV
!> rather than from the cell-centre coordinates, because for the metrics
!> fill_geometry_device builds those discrete factors are *exactly* the
!> volume averages of the continuous ones:
!>
!>    dAdV(1) = 2*<1/r>            dAdV(2) = <cot(theta)/r>
!>
!> (both identities are exact for any face pair, not merely in the continuum
!> limit).  Two things follow.  It is well balanced, since the pressure terms
!> then cancel the pressure part of the flux divergence the update actually
!> used; and it is independent of where in the cell the stored position sits,
!> which matters because bgeo%x is the volume barycentre rather than the
!> midpoint of the faces.  Evaluating cot(theta) at the barycentre instead
!> would be ~33% wrong in the first cell off the polar axis, where the exact
!> volume average of cot(theta) is cot(theta_midpoint).
!>
!> Note the cot(theta) terms: they diverge on the polar axis itself. A domain
!> that runs onto the axis is fine - the discrete dAdV(2) stays finite, just
!> large - but the terms are the reason a pole case wants modest resolution.
!> See "The polar axis" in CLAUDE.md.
#:def addsource_geometry()
subroutine addsource_geometry(qdt, wprim, wnew, x, dAdV)
  ${GPU_ROUTINE_SEQ()}$

  real(dp), intent(in)     :: qdt
  !> primitive variables (density, velocity, pressure) at the current stage
  real(dp), intent(in)     :: wprim(nw_phys)
  !> cell-centre coordinates (r, theta, phi); unused - every geometric factor
  !> comes from dAdV, see the note above
  real(dp), intent(in)     :: x(1:ndim)
  !> (upper minus lower face area) / cell volume, per direction
  real(dp), intent(in)     :: dAdV(1:ndim)
  real(dp), intent(inout)  :: wnew(nw_phys)
  ! .. local ..
  real(dp)                 :: rho, pth, inv_r, cot_r, source

  rho   = wprim(iw_rho)
  pth   = wprim(iw_e)
  inv_r = 0.5_dp * dAdV(1)   ! <1/r>
  cot_r = dAdV(2)            ! <cot(theta)/r>

  ! s[m_r] = (2 p + rho (v_theta^2 + v_phi^2)) / r
  source = (2.0_dp * pth + rho * (wprim(iw_mom(2))**2 + &
     wprim(iw_mom(3))**2)) * inv_r
  wnew(iw_mom(1)) = wnew(iw_mom(1)) + qdt * source

  ! s[m_theta] = (p cot(theta) + rho (v_phi^2 cot(theta) - v_r v_theta)) / r
  source = (pth + rho * wprim(iw_mom(3))**2) * cot_r - rho * &
     wprim(iw_mom(1)) * wprim(iw_mom(2)) * inv_r
  wnew(iw_mom(2)) = wnew(iw_mom(2)) + qdt * source

  ! s[m_phi] = -rho v_phi (v_r + v_theta cot(theta)) / r
  source = -rho * wprim(iw_mom(3)) * (wprim(iw_mom(1)) * inv_r + &
     wprim(iw_mom(2)) * cot_r)
  wnew(iw_mom(3)) = wnew(iw_mom(3)) + qdt * source

end subroutine addsource_geometry
#:enddef
#:elif GEOM == 'cylindrical'
!> Geometric source terms of the cylindrical (r, z, phi) momentum equations,
!> ported from upstream MPI-AMRVAC's hd_add_source_geom (cylindrical branch).
!> Only m_r and m_phi pick up curvature terms; m_z does not, since a
!> cylindrical volume element's z-extent does not depend on r. As in the
!> spherical branch above, every geometric prefactor is the discrete
!> dAdV = (A_upper - A_lower)/dV rather than upstream's continuous 1/r, and
!> here dAdV(1) is exactly <1/r> - and, because a cylindrical radial face area
!> is linear in r, exactly 1/r_midpoint as well. It is *not* 1/x(1): bgeo%x
!> holds the volume barycentre, which for a cylindrical annulus sits outside
!> the midpoint.
#:def addsource_geometry()
subroutine addsource_geometry(qdt, wprim, wnew, x, dAdV)
  ${GPU_ROUTINE_SEQ()}$

  real(dp), intent(in)     :: qdt
  !> primitive variables (density, velocity, pressure) at the current stage
  real(dp), intent(in)     :: wprim(nw_phys)
  !> cell-centre coordinates (r, z, phi); unused - every geometric factor
  !> comes from dAdV, see the note above
  real(dp), intent(in)     :: x(1:ndim)
  !> (upper minus lower face area) / cell volume, per direction
  real(dp), intent(in)     :: dAdV(1:ndim)
  real(dp), intent(inout)  :: wnew(nw_phys)
  ! .. local ..
  real(dp)                 :: rho, pth, inv_r, source

  rho   = wprim(iw_rho)
  pth   = wprim(iw_e)
  inv_r = dAdV(1)   ! <1/r>

  ! s[m_r] = (p + rho v_phi^2) / r
  source = (pth + rho * wprim(iw_mom(3))**2) * inv_r
  wnew(iw_mom(1)) = wnew(iw_mom(1)) + qdt * source

  ! s[m_phi] = -rho v_phi v_r / r
  source = -rho * wprim(iw_mom(3)) * wprim(iw_mom(1)) * inv_r
  wnew(iw_mom(3)) = wnew(iw_mom(3)) + qdt * source

end subroutine addsource_geometry
#:enddef
#:endif

#:def to_primitive()
pure subroutine to_primitive(u, xC)
  ${GPU_ROUTINE_SEQ()}$
  real(dp), intent(inout) :: u(nw_phys)
  real(dp), intent(in)    :: xC(ndim)

  ! Compute velocity from momentum
      u(iw_mom(1)) = u(iw_mom(1))/u(iw_rho)
      u(iw_mom(2)) = u(iw_mom(2))/u(iw_rho)
      u(iw_mom(3)) = u(iw_mom(3))/u(iw_rho)

  ! Compute pressure from energy
  u(iw_e) = gamma_1 * (u(iw_e) - 0.5_dp * u(iw_rho) * &
     sum(u(iw_mom(1:ndim))**2) )

end subroutine to_primitive
#:enddef

#:def to_conservative()  
pure subroutine to_conservative(u, xC)
  ${GPU_ROUTINE_SEQ()}$
  real(dp), intent(inout) :: u(nw_phys)
  real(dp), intent(in)    :: xC(ndim)

  ! Compute energy from pressure and kinetic energy
  u(iw_e) = u(iw_e) * inv_gamma_1 + 0.5_dp * u(iw_rho) * &
     sum(u(iw_mom(1:ndim))**2)

  ! Compute momentum from density and velocity components
      u(iw_mom(1)) = u(iw_rho) * u(iw_mom(1))
      u(iw_mom(2)) = u(iw_rho) * u(iw_mom(2))
      u(iw_mom(3)) = u(iw_rho) * u(iw_mom(3))

end subroutine to_conservative
#:enddef

#:def fix_prim_state()
  !> Make a reconstructed primitive face state admissible before it is handed
  !> to the Riemann solver. The MUSCL reconstruction limits every slot of the
  !> state independently, so a face state can come out with a negative
  !> density or pressure even where both neighbouring cells are admissible.
  !> Floor both, at hd_small_density and hd_small_pressure in &hd_list.
  !> Both default to zero, in which case the max() calls only clip values
  !> that were already negative and leave every admissible state bit-for-bit
  !> unchanged. Only the face states are floored, not the cell averages.
  pure subroutine fix_prim_state(u, xC)
    ${GPU_ROUTINE_SEQ()}$
    real(dp), intent(inout) :: u(nw_phys)
    real(dp), intent(in)    :: xC(ndim)

    u(iw_rho) = max(u(iw_rho), hd_small_density)
    u(iw_e)   = max(u(iw_e),   hd_small_pressure)

  end subroutine fix_prim_state
#:enddef

#:def get_flux()
subroutine get_flux(u, xC, flux_dim, flux)
  ${GPU_ROUTINE_SEQ()}$
  real(dp), intent(in)  :: u(nw_phys)
  real(dp), intent(in)  :: xC(ndim)
  integer, intent(in)   :: flux_dim
  real(dp), intent(out) :: flux(nw_flux)

  ! Density flux
  flux(iw_rho) = u(iw_rho) * u(iw_mom(flux_dim))

  ! Momentum flux with pressure term
  
       flux(iw_mom(1)) = u(iw_rho) * u(iw_mom(1)) * u(iw_mom(flux_dim))
       flux(iw_mom(2)) = u(iw_rho) * u(iw_mom(2)) * u(iw_mom(flux_dim))
       flux(iw_mom(3)) = u(iw_rho) * u(iw_mom(3)) * u(iw_mom(flux_dim))
  
  flux(iw_mom(flux_dim)) = flux(iw_mom(flux_dim)) + u(iw_e)

  ! Energy flux
  flux(iw_e) = u(iw_mom(flux_dim)) * (u(iw_e) * inv_gamma_1 + 0.5_dp * &
     u(iw_rho) * sum(u(iw_mom(1:ndim))**2) + u(iw_e))

  ! Tracer flux. Note that tracers stay conservative.
#:if defined('N_TRACER')
  #:for i in range(1, N_TRACER_+1)
      flux(tracer(${i}$)) = u(tracer(${i}$)) * u(iw_mom(flux_dim))
  #:endfor
#:endif

end subroutine get_flux
#:enddef

#:def get_cmax()  
pure real(dp) function get_cmax(u, x, flux_dim) result(wC)
  ${GPU_ROUTINE_SEQ()}$
  real(dp), intent(in)  :: u(nw_phys)
  real(dp), intent(in)  :: x(1:ndim)
  integer, intent(in)   :: flux_dim

  wC = sqrt(hd_gamma * u(iw_e) / u(iw_rho)) + abs(u(iw_mom(flux_dim)))

end function get_cmax
#:enddef  


#:def estimate_speeds_minmax()
!> Wave speed estimates: min/max acoustic bounds (Davis 1988) 
!> Reference: Toro 2010, Chapter 10.
subroutine estimate_speeds_minmax(uL, uR, xC, flux_dim, wL, wR)
  ${GPU_ROUTINE_SEQ()}$
  real(dp), intent(in)  :: uL(nw_phys), uR(nw_phys)
  real(dp), intent(in)  :: xC(ndim)
  integer, intent(in)   :: flux_dim
  real(dp), intent(out) :: wL, wR

  real(dp)              :: cL, cR

  cL = sqrt(hd_gamma * uL(iw_e) / uL(iw_rho))
  cR = sqrt(hd_gamma * uR(iw_e) / uR(iw_rho))

  wL = min(uL(iw_mom(flux_dim)) - cL, uR(iw_mom(flux_dim)) - cR)
  wR = max(uL(iw_mom(flux_dim)) + cL, uR(iw_mom(flux_dim)) + cR)

end subroutine estimate_speeds_minmax
#:enddef


#:def estimate_speeds_hllc()
!> Wave speed estimates for HLLC using Toro (2010) PVRS pressure estimate
!> Implements Eq. (10.67)-(10.69)
subroutine estimate_speeds_hllc(uL, uR, xC, flux_dim, sL, sR)
  ${GPU_ROUTINE_SEQ()}$
  real(dp), intent(in)  :: uL(nw_phys), uR(nw_phys)
  real(dp), intent(in)  :: xC(ndim)
  integer,  intent(in)  :: flux_dim
  real(dp), intent(out) :: sL, sR

  real(dp) :: rhoL, rhoR, pL, pR, unL, unR
  real(dp) :: aL, aR, abar, rhobar
  real(dp) :: ppvrs, pstar
  real(dp) :: qL, qR, pratio
  real(dp), parameter :: tiny = 1e-30_dp

  rhoL = uL(iw_rho);  rhoR = uR(iw_rho)
  pL   = uL(iw_e);    pR   = uR(iw_e)
  unL  = uL(iw_mom(flux_dim))
  unR  = uR(iw_mom(flux_dim))

  ! sound speeds
  aL = sqrt(hd_gamma * pL / max(rhoL, tiny))
  aR = sqrt(hd_gamma * pR / max(rhoR, tiny))

  ! PVRS pressure estimate (Eq. 10.67)
  rhobar = 0.5_dp*(rhoL + rhoR)
  abar   = 0.5_dp*(aL + aR)
  ppvrs  = 0.5_dp*(pL + pR) - 0.5_dp*(unR - unL)*rhobar*abar
  pstar  = max(0._dp, ppvrs)

  ! (Eq. 10.69)
  if (pstar <= pL) then
    qL = 1._dp
  else
    pratio = pstar / max(pL, tiny)
    qL = sqrt(1._dp + 0.5_dp*(hd_gamma + 1._dp)/hd_gamma * (pratio - 1._dp))
  end if

  if (pstar <= pR) then
    qR = 1._dp
  else
    pratio = pstar / max(pR, tiny)
    qR = sqrt(1._dp + 0.5_dp*(hd_gamma + 1._dp)/hd_gamma * (pratio - 1._dp))
  end if

  sL = unL - aL*qL
  sR = unR + aR*qR
end subroutine estimate_speeds_hllc
#:enddef


#:def hllc_flux()
!> HLLC flux for the Euler equations, given the outer signal speeds sL, sR.
!> Reference: Toro (2010), chapter 10 (Variant 2, Eq. 10.75).
!> uL/uR are primitive on entry and conservative on exit. degenerate is set
!> when the contact speed cannot be formed, and F is then left for the caller
!> to replace with its LLF fallback.
subroutine hllc_flux(uL, uR, xC, flux_l, flux_r, sL, sR, flux_dim, F, degenerate)
  ${GPU_ROUTINE_SEQ()}$
  real(dp), intent(inout) :: uL(nw_phys), uR(nw_phys)
  real(dp), intent(in)    :: xC(ndim)
  real(dp), intent(in)    :: flux_l(nw_flux), flux_r(nw_flux)
  real(dp), intent(in)    :: sL, sR
  integer,  intent(in)    :: flux_dim
  real(dp), intent(out)   :: F(nw_flux)
  logical,  intent(out)   :: degenerate

  real(dp) :: s_star
  real(dp) :: dL, dR, denom
  real(dp) :: rhoL, rhoR, unL, unR, pL, pR
  real(dp) :: PLR
  real(dp) :: Dstar
  real(dp), parameter :: eps = 1e-14_dp
  integer :: i

  degenerate = .false.

  ! cache primitive scalars before uL/uR are overwritten to conservative
  rhoL = uL(iw_rho)
  rhoR = uR(iw_rho)
  unL  = uL(iw_mom(flux_dim))
  unR  = uR(iw_mom(flux_dim))
  pL   = uL(iw_e)
  pR   = uR(iw_e)

  ! we re-use these later (Eq. 10.70, Eq. 10.76)
  dL    = rhoL*(sL - unL)
  dR    = rhoR*(sR - unR)
  denom = dL - dR

  ! needed because (Eq. 10.75) uses U_K
  call to_conservative(uL, xC)
  call to_conservative(uR, xC)

  ! the caller falls back to LLF/Rusanov if denom is ~0
  if (abs(denom) <= eps*(abs(dL) + abs(dR) + 1._dp)) then
    degenerate = .true.
    F = 0._dp
    return
  end if

  ! contact speed S* (Eq. 10.70)
  s_star = ((pR - pL) + unL*dL - unR*dR) / denom

  ! pressure-like term (Eq. 10.76)
  PLR = 0.5_dp * (pL + pR + dL*(s_star - unL) + dR*(s_star - unR))

  ! HLLC flux (Eq. 10.71) + variant 2 (Eq. 10.75)
  if (0._dp .le. sL) then
    F = flux_l
    return
  elseif (0._dp .ge. sR) then
    F = flux_r
    return
  end if

  if (0._dp .le. s_star) then
    ! F_*L
    do i = 1, nw_flux
      Dstar = 0._dp
      if (i .eq. iw_mom(flux_dim)) Dstar = 1._dp
      if (i .eq. iw_e)             Dstar = s_star
      F(i) = (s_star*(sL*uL(i) - flux_l(i)) + sL*PLR*Dstar) / (sL - s_star)
    end do
  else
    ! F_*R
    do i = 1, nw_flux
      Dstar = 0._dp
      if (i .eq. iw_mom(flux_dim)) Dstar = 1._dp
      if (i .eq. iw_e)             Dstar = s_star
      F(i) = (s_star*(sR*uR(i) - flux_r(i)) + sR*PLR*Dstar) / (sR - s_star)
    end do
  end if

end subroutine hllc_flux
#:enddef



#:def get_rho()
  pure real(dp) function get_rho(w, x) result(rho)
    ${GPU_ROUTINE_SEQ()}$
    real(dp), intent(in)  :: w(nw_phys)
    real(dp), intent(in)  :: x(1:ndim)

    rho = w(iw_rho)
  end function get_rho
#:enddef

#:def get_pthermal()
pure double precision function get_pthermal(w, x) result(pth)
  ${GPU_ROUTINE_SEQ()}$
  double precision, intent(in)  :: w(nw_flux)
  double precision, intent(in)  :: x(1:ndim)

  pth = gamma_1*(w(iw_e)-0.5_dp*sum(w(iw_mom(:))**2)/w(iw_rho))
end function get_pthermal
#:enddef

#:def get_Rfactor()
pure double precision function get_Rfactor() result(Rfactor)
  ${GPU_ROUTINE_SEQ()}$
  Rfactor = 1.0d0
end function get_Rfactor
#:enddef

#:def write_info()
  !> Write this module's parameters to a .dat file header
  subroutine hd_write_info(fh)
    use mod_global_parameters
    integer, intent(in)                 :: fh

    integer                             :: er
    integer, parameter                  :: n_par = 1
    double precision                    :: values(n_par)
    integer, dimension(MPI_STATUS_SIZE) :: st
    character(len=name_len)             :: names(n_par)

    call MPI_FILE_WRITE(fh, n_par, 1, MPI_INTEGER, st, er)

    names(1) = "gamma"
    values(1) = hd_gamma
    call MPI_FILE_WRITE(fh, values, n_par, MPI_DOUBLE_PRECISION, st, er)
    call MPI_FILE_WRITE(fh, names, n_par * name_len, MPI_CHARACTER, st, er)
  end subroutine hd_write_info
#:enddef

#:endif
