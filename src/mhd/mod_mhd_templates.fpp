#:mute
#:include "../mod_gpu_directives.fpp"
#:endmute
#:if PHYS == 'mhd'

#:if defined('N_TRACER')
#:set N_TRACER_ = N_TRACER
#:else
#:set N_TRACER_ = 0
#:endif

#! Density and pressure of a primitive state: with mhd_equi_split the state
#! holds the deviations from rho0 and p0, which sit in its extra slots
#:if defined('EQUISPLIT')
#:set RHO = lambda u: '(' + u + '(iw_rho)+' + u + '(rho0_))'
#:set PTH = lambda u: '(' + u + '(iw_e)+' + u + '(p0_))'
#:else
#:set RHO = lambda u: u + '(iw_rho)'
#:set PTH = lambda u: u + '(iw_e)'
#:endif

#:def phys_vars()

  integer, parameter :: dp = kind(0.0d0)
  integer, parameter, public              :: nw_phys=2+2*ndim+1+${N_TRACER_}$#{if defined('EQUISPLIT')}#+8#{elif defined('B0SPLIT')}#+6#{endif}# &
#:if defined('HYPERTC_ANISO')
    + ndim
#:elif defined('HYPERTC')
    + 1
#:else
    + 0
#:endif

  integer, parameter, public              :: nw_flux=2+2*ndim+1+${N_TRACER_}$ &
#:if defined('HYPERTC_ANISO')
    + ndim
#:elif defined('HYPERTC')
    + 1
#:else
    + 0
#:endif

#:if defined('B0SPLIT')
  !> First slots of the static B0 and J0 = curl B0, extra variables behind the
  !> flux variables: filled in alloc_node, interpolated to the faces in
  !> muscl_reconstruct_prim
  integer, parameter, public              :: b0_=nw_flux+1, j0_=nw_flux+4
#:endif
#:if defined('EQUISPLIT')
  !> Slots of the static rho0 and p0, next to B0 and J0
  integer, parameter, public              :: rho0_=nw_flux+7, p0_=nw_flux+8
#:endif

  !> Number of leading variables the MUSCL reconstruction limits (1:nw_recon).
  !> Slots nw_recon+1:nw_phys are left to fix_prim_state, which must rebuild
  !> them before the Riemann solver reads the face state.
  integer, parameter, public              :: nw_recon=nw_flux

  !> Whether an energy equation is used
  logical, public                         :: mhd_energy = .true.
  ${GPU_DECLARE_COPYIN('mhd_energy')}$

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

  !> Indices of the magnetic field
  integer, allocatable, public            :: mag(:)
  ${GPU_DECLARE_CREATE('mag')}$

  !> Index of the gas pressure (-1 if not present) should equal e_
  integer, public                         :: p_
  ${GPU_DECLARE_CREATE('p_')}$

  !> Indices of the GLM psi
  integer, public :: psi_
  ${GPU_DECLARE_CREATE('psi_')}$

  !> Number of tracer species
  integer, public                         :: mhd_n_tracer = 0
  ${GPU_DECLARE_COPYIN('mhd_n_tracer')}$

  !> The adiabatic index
  double precision, public                :: mhd_gamma = 5.d0/3.0d0
  double precision, public                :: gamma_1, inv_gamma_1
  ${GPU_DECLARE_COPYIN('mhd_gamma')}$
  ${GPU_DECLARE_CREATE('gamma_1, inv_gamma_1')}$

  !> Helium abundance over Hydrogen
  double precision, public  :: He_abundance=0.1d0
  ${GPU_DECLARE_COPYIN('He_abundance')}$
  !> Ionization fraction of H
  !> H_ion_fr = H+/(H+ + H)
  double precision, public  :: H_ion_fr=1d0
  ${GPU_DECLARE_COPYIN('H_ion_fr')}$
  !> Ionization fraction of He
  !> He_ion_fr = (He2+ + He+)/(He2+ + He+ + He)
  double precision, public  :: He_ion_fr=1d0
  ${GPU_DECLARE_COPYIN('He_ion_fr')}$
  !> Ratio of number He2+ / number He+ + He2+
  !> He_ion_fr2 = He2+/(He2+ + He+)
  double precision, public  :: He_ion_fr2=1d0
  ${GPU_DECLARE_COPYIN('He_ion_fr2')}$
  ! used for eq of state when it is not defined by units,
  ! the units do not contain terms related to ionization fraction
  ! and it is p = RR * rho * T
  double precision, public  :: RR=1d0
  ${GPU_DECLARE_COPYIN('RR')}$

  !> Switch for hyperbolic thermal conduction
  logical, public                         :: mhd_hyperbolic_thermal_conduction = .false.
  ${GPU_DECLARE_COPYIN('mhd_hyperbolic_thermal_conduction')}$

  !> Compile-time selector for anisotropic HTC
  logical, public                         :: mhd_hyperbolic_thermal_conduction_anisotropic = .false.

  !> Freeze rho/v/B and evolve only the energy equation (compile-time MHD_ENERGY_ONLY flag)
  logical, public                         :: mhd_energy_only = .false.

  !> split B = B0(x) + B1, with B0 from usr_b0_field and J0 = curl B0 from usr_j0_field; the grid holds B1 and e - B0^2/2 - B0.B1
  logical, public                         :: mhd_b0_split = .false.

  !> split rho = rho0(x) + rho1 and p = p0(x) + p1 as well, with rho0 and p0 from usr_equilibrium, in force balance with B0 and gravity; the grid holds rho1 and e1 - p0/(gamma-1)
  logical, public                         :: mhd_equi_split = .false.
  !> Split off the cooling and conduction of the background as well (compile time)
  logical, public                         :: mhd_equi_thermal = .false.

  !> sig_par = tc_kappa_par (constant, no T^2.5); takes precedence over tc_kappa0_par when > 0
  double precision, public                :: tc_kappa_par = -1.0d0
  ${GPU_DECLARE_COPYIN('tc_kappa_par')}$

  !> sig_perp = tc_kappa_perp (constant, no T^2.5); takes precedence over the Braginskii closure when > 0
  double precision, public                :: tc_kappa_perp = -1.0d0
  ${GPU_DECLARE_COPYIN('tc_kappa_perp')}$

  ! HYPERTC_ANISO implies HYPERTC (enforced in config_schema.toml)
#:if defined('HYPERTC')
  !> sig_par = tc_kappa0_par * Te^2.5; if <= 0 and tc_kappa_par <= 0, set from Spitzer in phys_units()
  double precision, public                :: tc_kappa0_par = -1.0d0
  ${GPU_DECLARE_COPYIN('tc_kappa0_par')}$

#:if defined('HYPERTC_ANISO')
  !> Indices of the heat-flux vector components q_(1:ndir); this is the full Cartesian heat-flux vector
  integer, allocatable, public            :: q_(:)
  ${GPU_DECLARE_CREATE('q_')}$

  !> Magnetisation chi prefactor: chi = htc_Cchi * B * Te^1.5 / n
  double precision, public                :: htc_Cchi = 0.0d0
  ${GPU_DECLARE_COPYIN('htc_Cchi')}$
#:else
  !> Index of the field-aligned heat flux scalar q_ (isotropic HTC only)
  integer, public                         :: q_ = -1
  ${GPU_DECLARE_CREATE('q_')}$
#:endif
#:endif

  !> GLM-MHD parameter: ratio of the diffusive and advective time scales for div b
  !> taking values within [0, 1]
  double precision, public                :: mhd_glm_alpha = 0.5d0
  ${GPU_DECLARE_COPYIN('mhd_glm_alpha')}$
  !> Dedner et al. (2002)'s extended GLM/EGLM-MHD source terms (eq. 24).
  logical, public                         :: mhd_glm_extended = .false.
  ${GPU_DECLARE_COPYIN('mhd_glm_extended')}$

  !> Whether to use gravity
  logical, public                         :: mhd_gravity = .false.
  ${GPU_DECLARE_COPYIN('mhd_gravity')}$

  !> The resistivity
  double precision, public                :: mhd_eta = 0.0d0
  ${GPU_DECLARE_COPYIN('mhd_eta')}$

  !> switch for adding resistive terms
  logical, public                         :: mhd_resistivity = .false.
  ${GPU_DECLARE_COPYIN('mhd_resistivity')}$

  !> resistivity from the user function eta_usr in mod_usr instead of the
  !> uniform mhd_eta (compile time, ETA_USR); mhd_eta is then the upper
  !> bound of eta used for the time step
  logical, public                         :: mhd_eta_usr = .false.

  !> Whether plasma is partially ionized
  logical, public                         :: mhd_partial_ionization = .false.
  ${GPU_DECLARE_COPYIN('mhd_partial_ionization')}$

  !> switch for radiative cooling
  logical, public                         :: mhd_radiative_cooling = .false.
  ${GPU_DECLARE_COPYIN('mhd_radiative_cooling')}$

  !> Whether particles module is added
  logical, public                         :: mhd_particles = .false.
  ${GPU_DECLARE_COPYIN('mhd_particles')}$

  !> switch for source user
  logical, public                         :: mhd_source_usr = .false.
  ${GPU_DECLARE_COPYIN('mhd_source_usr')}$

  !> Smallest gas pressure allowed in a reconstructed face state, applied by
  !> fix_prim_state. Zero, the default, clips only negative values.
  double precision, public                :: mhd_small_pressure = 0.0d0
  !> Smallest density allowed in a reconstructed face state
  double precision, public                :: mhd_small_density  = 0.0d0
  ${GPU_DECLARE_COPYIN('mhd_small_pressure,mhd_small_density')}$

#:enddef

#:def read_params()
    !> Read this module's parameters from a file
  subroutine read_params(files)
    use mod_global_parameters
    character(len=*), intent(in) :: files(:)
    integer                      :: n

    namelist /mhd_list/ mhd_energy, mhd_gamma, mhd_glm_alpha, mhd_glm_extended, mhd_gravity,&
      mhd_n_tracer, mhd_radiative_cooling, He_abundance, mhd_eta, mhd_source_usr, &
      mhd_resistivity, mhd_eta_usr, mhd_hyperbolic_thermal_conduction, &
      mhd_hyperbolic_thermal_conduction_anisotropic, &
      tc_kappa_par, tc_kappa_perp, &
      H_ion_fr, He_ion_fr, He_ion_fr2, &
      mhd_energy_only, mhd_b0_split, mhd_equi_split, mhd_equi_thermal, &
      mhd_small_pressure, mhd_small_density

    do n = 1, size(files)
       open(unitpar, file=trim(files(n)), status="old")
       read(unitpar, mhd_list, end=111)
111    close(unitpar)
    end do

    ${GPU_UPDATE_DEVICE('mhd_energy, mhd_gamma, mhd_glm_alpha, mhd_glm_extended, mhd_gravity, mhd_n_tracer, mhd_radiative_cooling, He_abundance, mhd_eta, mhd_source_usr, mhd_resistivity')}$
#:if defined('EGLM') and defined('MHD_ENERGY_ONLY')
    call mpistop("mhd_glm_extended is not compatible with mhd_energy_only.")
#:endif
#:if defined('B0SPLIT') and defined('MHD_ENERGY_ONLY')
    call mpistop("mhd_b0_split is not compatible with mhd_energy_only.")
#:endif
    if (mhd_eta_usr .and. mhd_eta <= 0.0d0) call mpistop(&
       "mhd_eta_usr needs mhd_eta > 0: the largest eta, used for the time step.")
    if (mhd_small_pressure < 0.0d0) call mpistop(&
       "mhd_small_pressure should be positive.")
    if (mhd_small_density < 0.0d0) call mpistop(&
       "mhd_small_density should be positive.")

    ${GPU_UPDATE_DEVICE('tc_kappa_par, tc_kappa_perp')}$
    ${GPU_UPDATE_DEVICE('mhd_small_pressure, mhd_small_density')}$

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
    b = 1.d0+H_ion_fr+He_abundance*(He_ion_fr*(He_ion_fr2+1.d0)+1.d0)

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
    unit_magneticfield=dsqrt(4.d0*dpi*unit_pressure)

    ${GPU_UPDATE_DEVICE('unit_density, unit_numberdensity, unit_temperature, unit_pressure, unit_velocity, unit_length, unit_time, unit_mass, unit_magneticfield')}$

#:if defined('HYPERTC')
    if (tc_kappa0_par <= 0.0d0 .and. tc_kappa_par <= 0.0d0) &
      tc_kappa0_par = 8.0d-7 * unit_temperature**3.5d0 &
                    / (unit_length * unit_density * unit_velocity**3.0d0)
    ${GPU_UPDATE_DEVICE('tc_kappa0_par')}$
    ${GPU_UPDATE_DEVICE('tc_kappa_par')}$
#:endif
#:if defined('HYPERTC_ANISO')
    htc_Cchi = 0.823d0 * (4.753567596681522d6 / 20.0d0) &
             * unit_magneticfield * unit_temperature**1.5d0 / unit_numberdensity
    ${GPU_UPDATE_DEVICE('htc_Cchi')}$
    ${GPU_UPDATE_DEVICE('tc_kappa_perp')}$
#:endif
  end subroutine phys_units
#:enddef
  
#:def phys_init()
    !> Initialize the module
  subroutine phys_init()
    use mod_global_parameters
#:if defined('COOLING')
    use mod_radiative_cooling, only: rc_fl, radiative_cooling_init_params, radiative_cooling_init
#:endif

    integer      :: idir, idum

    call read_params(par_files)
    call phys_units()

    phys_energy  = mhd_energy
    phys_total_energy  = mhd_energy
    phys_internal_e = .false.
    phys_gamma = mhd_gamma
    phys_partial_ionization=mhd_partial_ionization
    need_global_cmax=.true.
    gamma_1=mhd_gamma-1.0_dp
    inv_gamma_1=1.0_dp/gamma_1
 ${GPU_UPDATE_DEVICE('physics_type, phys_energy, phys_total_energy, phys_internal_e, phys_gamma, phys_partial_ionization,need_global_cmax,gamma_1,inv_gamma_1')}$

    phys_write_info => mhd_write_info

    use_particles = mhd_particles

    ! Determine flux variables
    rho_ = var_set_rho()
    ${GPU_UPDATE_DEVICE('rho_')}$

    allocate(mom(ndir))
    mom(:) = var_set_momentum(ndir)
    ${GPU_UPDATE_DEVICE('mom')}$

    ! Set index of energy variable
    if (mhd_energy) then
       e_ = var_set_energy()
       p_ = e_
    else
       e_ = -1
       p_ = -1
    end if
    ${GPU_UPDATE_DEVICE('e_,p_')}$

    ! Set index for heat flux variable(s)
#:if defined('HYPERTC_ANISO')
    allocate(q_(ndir))
    q_ = var_set_qvec(ndir, need_bc=.false.)
    ${GPU_UPDATE_DEVICE('q_')}$
#:elif defined('HYPERTC')
    q_ = var_set_q(need_bc=.false.)
    ${GPU_UPDATE_DEVICE('q_')}$
#:endif

    allocate(mag(ndir))
    mag(:) = var_set_bfield(ndir)
    ${GPU_UPDATE_DEVICE('mag')}$

    psi_ = var_set_fluxvar('psi', 'psi', need_bc=.false.)
    ${GPU_UPDATE_DEVICE('psi_')}$

    !> GLM MHD uses split source addition in psi:
    any_source_split = .true.
    ${GPU_UPDATE_DEVICE('any_source_split')}$

    ! Whether diagonal ghost cells are required for the physics
    phys_req_diagonal = .true.

    ! Register tracer fields
#:if defined('N_TRACER')
    #:for i in range(1, N_TRACER_+1)
        tracer(${i}$) = var_set_fluxvar("trc", "trp", ${i}$, need_bc=.false.)
    #:endfor
    ${GPU_UPDATE_DEVICE('tracer')}$
#:endif

#:if defined('B0SPLIT')
    do idir = 1, 3
       idum = var_set_extravar('b0', 'b0', idir)
    end do
    do idir = 1, 3
       idum = var_set_extravar('j0', 'j0', idir)
    end do
#:if defined('EQUISPLIT')
    idum = var_set_extravar('rho0', 'rho0')
    idum = var_set_extravar('p0', 'p0')
#:endif
    if (nw /= nw_phys) call mpistop("phys_init: B0 and J0 are not behind the flux variables")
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

    ! B_n and psi need no flux_tvdlf override: modify_face_states gives both
    ! face states their exact GLM values, on which every scheme returns their
    ! exact flux (psi, c_h**2 B_n).
    ${GPU_UPDATE_DEVICE('flux_type')}$

    nvector      = 2 ! No. vector vars
    allocate(iw_vector(nvector))
    iw_vector(1) = mom(1) - 1
    iw_vector(2) = mag(1) - 1
    ${GPU_UPDATE_DEVICE('nvector, iw_vector')}$


! use cycle, needs to be dealt with:
!    ! Initialize particles module
!    if (mhd_particles) then
!       call particles_init()
!       phys_req_diagonal = .true.
!    end if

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
#:if defined('RESISTIVE')
  use mod_global_parameters, only: dtdiffpar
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
    
#:if defined('RESISTIVE')
    ! mhd_eta = 0 (resistivity compiled in but off) sets no limit
    if (mhd_eta > 0.0_dp) then
       do idim = 1,ndim
          dtnew=min(dtnew, dtdiffpar*dx(idim)**2/mhd_eta)
       enddo
    end if
#:endif    

  end subroutine phys_get_dt
#:enddef  

#:def addsource_local()
subroutine addsource_local(qdt, dtfactor, qtC, wCT, wCTprim, qt, wnew, x, dr, &
    qsourcesplit)
#:if defined('SOURCE_USR')
  use mod_usr, only: addsource_usr
#:endif
#:if defined('GRAVITY')
  use mod_usr, only: gravity_field
#:endif
#:if defined('COOLING')
  use mod_radiative_cooling, only: rc_fl, radiative_cooling_add_source
#:endif
  use mod_global_parameters, only:cmax_global
  ${GPU_ROUTINE_SEQ()}$
  real(dp), intent(in)     :: qdt, dtfactor, qtC, qt
  real(dp), intent(in)     :: wCT(nw_phys), wCTprim(nw_phys)
  real(dp), intent(in)     :: x(1:ndim), dr(ndim)
  real(dp), intent(inout)  :: wnew(nw_phys)
  logical, intent(in)      :: qsourcesplit
  ! .. local ..
  integer                  :: idim
  real(dp)                 :: field
#:if defined('B0SPLIT')
  real(dp)                 :: b0(3), j0(3), bt(3), vxb(3)
#:endif

  if (.not. qsourcesplit) then 
     !---------------------------------
     ! unsplit sources
     !---------------------------------
#:if defined('B0SPLIT')
     ! J0 x B0 replaces the B0 B0 stress; the energy gets -J0.(v x B)
#:if defined('EQUISPLIT')
     ! (J0 x B0 balances -grad p0 + rho0 g, so none of the three appears)
#:endif
     b0(1:3) = wCTprim(b0_:b0_+2)
     j0(1:3) = wCTprim(j0_:j0_+2)
     bt(1:3) = wCTprim(iw_mag(1:3)) + b0(1:3)
     vxb(1) = wCTprim(iw_mom(2))*bt(3) - wCTprim(iw_mom(3))*bt(2)
     vxb(2) = wCTprim(iw_mom(3))*bt(1) - wCTprim(iw_mom(1))*bt(3)
     vxb(3) = wCTprim(iw_mom(1))*bt(2) - wCTprim(iw_mom(2))*bt(1)
#:if GEOM == 'cylindrical'
     ! (r, z, phi) is left-handed: index cross products are minus the vector ones
     j0(1:3) = -j0(1:3)
#:endif
#:if not defined('EQUISPLIT')
     wnew(iw_mom(1)) = wnew(iw_mom(1)) + qdt*(j0(2)*b0(3) - j0(3)*b0(2))
     wnew(iw_mom(2)) = wnew(iw_mom(2)) + qdt*(j0(3)*b0(1) - j0(1)*b0(3))
     wnew(iw_mom(3)) = wnew(iw_mom(3)) + qdt*(j0(1)*b0(2) - j0(2)*b0(1))
#:endif
     wnew(iw_e) = wnew(iw_e) - qdt*(j0(1)*vxb(1) + j0(2)*vxb(2) + j0(3)*vxb(3))
#:endif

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
     
     wnew(psi_)=wnew(psi_)*dexp(-qdt*cmax_global*mhd_glm_alpha/minval(dr))
     
  end if

end subroutine addsource_local
#:enddef

#:def addsource_compact()
subroutine addsource_compact(qdt, dtfactor, qtC, wCTprim1, wCTprim2, wCTprim3, &
     xs1, xs2, xs3, qt, wnew, x, dx, qsourcesplit)
#:if defined('HYPERTC')
  use mod_global_parameters, only: dt, ndir, smalldouble, courantpar
#:endif
#:if defined('ETA_USR')
  use mod_usr, only: eta_usr
#:endif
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
  ! .. local ..
  real(dp)                 :: laplb_cd2
  real(dp)                 :: Jdir1,Jdir2,Jdir3
  integer                  :: idir
#:if defined('RESISTIVE') and GEOM != 'Cartesian'
  real(dp)                 :: bc(3), dq(3,3), d2q(3,3), lapb(3), fs(3)
  real(dp)                 :: cw(3), ew(3), hl, hr, rr
  integer                  :: kdir
  #:if GEOM == 'spherical'
  real(dp)                 :: sn, ct
  #:endif
#:endif
#:if defined('ETA_USR')
  real(dp)                 :: Jc(3), xn(1:ndim), eta_c, eta_p, eta_m
  real(dp)                 :: geta(3), getaxj(3)
#:endif
#:if defined('EGLM')
  real(dp)                 :: gpsi(3), divb
#:endif
#:if defined('HYPERTC')
    real(dp) :: Te_c, rho_c, pth_c
    real(dp) :: gradT(3), Bmag2, Bmag, Bmag2_safe, bgradT
    real(dp) :: bhat(3), gradT_perp(3), gradTperp_mag
    real(dp) :: chi, sig_par, sig_perp
    real(dp) :: q_sat, f_sat_par, f_sat_perp, tau_par, tau_perp
    real(dp) :: cf2_tc, cmax2_tc
    real(dp) :: Qpar_proj, Qperp_proj_k
    real(dp) :: btc(3), Fpar
#:if defined('HYPERTC_ANISO')
    real(dp) :: Fperp(3)
#:endif
#:if defined('EQUITHERMAL')
    real(dp) :: Te_0, gradT0(3), bgradT0, q_sat0, sig_par0#{if defined('HYPERTC_ANISO')}#, sig_perp0#{endif}#
#:endif
    integer  :: k_tc
#:endif
#:if defined('B0SPLIT')
  real(dp)                 :: b0c(3)
#:endif

  if (.not. qsourcesplit) then 
#:if defined('B0SPLIT')
     b0c(1:3) = wCTprim1(b0_:b0_+2,2)
#:endif
     !---------------------------------
     ! unsplit sources
     !---------------------------------

#:if defined('RESISTIVE')
#:if GEOM == 'Cartesian'
     ! using the compact stencil formulation: with a uniform eta (mhd_eta),
     ! or with eta from the user function eta_usr (ETA_USR)

     ! J = curl B by central differences
     Jdir1 = (wCTprim2(iw_mag(3),3) - wCTprim2(iw_mag(3),1)) &
          / 2.0_dp/dx(2) &
          - (wCTprim3(iw_mag(2),3) - wCTprim3(iw_mag(2),1)) &
          / 2.0_dp/dx(3)
     Jdir2 = (wCTprim3(iw_mag(1),3) - wCTprim3(iw_mag(1),1)) &
          /2.0_dp/dx(3) &
          - (wCTprim1(iw_mag(3),3) - wCTprim1(iw_mag(3),1)) &
          / 2.0_dp/dx(1)
     Jdir3 = (wCTprim1(iw_mag(2),3) - wCTprim1(iw_mag(2),1)) &
          /2.0_dp/dx(1) &
          - (wCTprim2(iw_mag(1),3) - wCTprim2(iw_mag(1),1)) &
          / 2.0_dp/dx(2)

#:if defined('ETA_USR')
     ! eta = eta_usr(wprim, J, x, t) at this cell and at its six face
     ! neighbours, grad(eta) by central differences. J is only known at
     ! this cell (J at a neighbour needs cells outside the compact stencil),
     ! so the neighbours are evaluated with this cell's J: grad(eta) follows
     ! the variation of eta with position, time and state, not with J.
     Jc = [Jdir1, Jdir2, Jdir3]
     eta_c = eta_usr(wCTprim1(:,2), Jc, x, qtC)

     xn = x; xn(1) = x(1) + dx(1); eta_p = eta_usr(wCTprim1(:,3), Jc, xn, qtC)
     xn = x; xn(1) = x(1) - dx(1); eta_m = eta_usr(wCTprim1(:,1), Jc, xn, qtC)
     geta(1) = (eta_p - eta_m) / (2.0_dp*dx(1))
     xn = x; xn(2) = x(2) + dx(2); eta_p = eta_usr(wCTprim2(:,3), Jc, xn, qtC)
     xn = x; xn(2) = x(2) - dx(2); eta_m = eta_usr(wCTprim2(:,1), Jc, xn, qtC)
     geta(2) = (eta_p - eta_m) / (2.0_dp*dx(2))
     xn = x; xn(3) = x(3) + dx(3); eta_p = eta_usr(wCTprim3(:,3), Jc, xn, qtC)
     xn = x; xn(3) = x(3) - dx(3); eta_m = eta_usr(wCTprim3(:,1), Jc, xn, qtC)
     geta(3) = (eta_p - eta_m) / (2.0_dp*dx(3))

     ! -curl(eta J) = eta lapl(B) - grad(eta) x J
     getaxj(1) = geta(2)*Jdir3 - geta(3)*Jdir2
     getaxj(2) = geta(3)*Jdir1 - geta(1)*Jdir3
     getaxj(3) = geta(1)*Jdir2 - geta(2)*Jdir1
#:endif

     ! > eta*(laplacian of B)_idir          added to B_idir
     ! > B_idir*[eta*(laplacian of B)_idir] added to e_
     ! (with ETA_USR both minus (grad(eta) x J)_idir)
     do idir = 1,ndim
        laplb_cd2 =  &
             ( &
             wCTprim1(iw_mag(1)-1+idir,3) &
             - 2*wCTprim1(iw_mag(1)-1+idir,2) &
             + wCTprim1(iw_mag(1)-1+idir,1) &
             ) &
             / dx(1)**2 + &
             ( &
             wCTprim2(iw_mag(1)-1+idir,3) &
             - 2*wCTprim2(iw_mag(1)-1+idir,2) &
             + wCTprim2(iw_mag(1)-1+idir,1) &
             ) &
             / dx(2)**2 + &
             ( &
             wCTprim3(iw_mag(1)-1+idir,3) &
             - 2*wCTprim3(iw_mag(1)-1+idir,2) &
             + wCTprim3(iw_mag(1)-1+idir,1) &
             ) &
             / dx(3)**2 

#:if defined('ETA_USR')
        wnew(iw_mag(1)-1+idir) = wnew(iw_mag(1)-1+idir) &
             + qdt*(eta_c*laplb_cd2 - getaxj(idir))
        wnew(iw_e) = wnew(iw_e) &
             + qdt*(eta_c*laplb_cd2 - getaxj(idir)) * wCTprim1(iw_mag(1)-1+idir,2)
#:else
        wnew(iw_mag(1)-1+idir) = wnew(iw_mag(1)-1+idir) + qdt*mhd_eta*laplb_cd2
        wnew(iw_e) = wnew(iw_e) + qdt * mhd_eta * laplb_cd2 * wCTprim1(iw_mag(1)-1+idir,2)
#:endif
     enddo

     ! > eta* J**2 added to e
#:if defined('ETA_USR')
     wnew(iw_e) = wnew(iw_e) + qdt*eta_c*(Jdir1**2+Jdir2**2+Jdir3**2)
#:else
     wnew(iw_e) = wnew(iw_e) + qdt*mhd_eta*(Jdir1**2+Jdir2**2+Jdir3**2)
#:endif
#:else
     ! Curvilinear (spherical (r, theta, phi), cylindrical (r, z, phi), log
     ! radius included): J = curl B and the vector Laplacian of B in physical
     ! components, with their curvature terms. Derivatives are taken in the
     ! coordinates (r, theta or z, phi) by three-point formulas on the actual
     ! positions xs of the stencil points, which are not equally spaced next
     ! to an axis or on the log mesh, and then scaled by the metric at x. The
     ! ghost points across an axis carry a signed r or theta and the
     ! correspondingly mirrored components, so the same formulas hold there.
     ! As in the Cartesian branch, lapl(B) stands for -curl curl B, which
     ! assumes div B = 0.
     do idir = 1, 3
        bc(idir) = wCTprim1(iw_mag(idir),2)
     end do
     do kdir = 1, 3
        select case (kdir)
        case (1)
           hl = xs1(2,1) - xs1(1,1); hr = xs1(3,1) - xs1(2,1)
        case (2)
           hl = xs2(2,2) - xs2(1,2); hr = xs2(3,2) - xs2(2,2)
        case default
           hl = xs3(2,3) - xs3(1,3); hr = xs3(3,3) - xs3(2,3)
        end select
        if (kdir == 3) then
           ! phi, uniform spacing hr = hl: weights exact for cos(phi) and
           ! sin(phi). A field regular at an axis is dominated there by its
           ! m = 1 part (a uniform field in polar components), for which the
           ! 1/r**2 terms of the vector Laplacian cancel exactly; with the
           ! plain weights the cancellation leaves -B_r dphi**2/(4 r**2), O(1)
           ! in a cell on the axis (r ~ h, dphi ~ h) and not shrinking with h.
           ! Second order still for every other m.
           cw(1) = -0.5_dp/sin(hr); cw(2) = 0.0_dp; cw(3) = 0.5_dp/sin(hr)
           ew(1) = 0.5_dp/(1.0_dp - cos(hr)); ew(2) = -2.0_dp*ew(1); ew(3) = ew(1)
        else
           ! first and second derivative weights for the lower, centre and
           ! upper point at spacings hl, hr (exact for a parabola)
           cw(1) = -hr/(hl*(hl+hr)); cw(2) = (hr-hl)/(hl*hr); cw(3) = hl/(hr*(hl+hr))
           ew(1) = 2.0_dp/(hl*(hl+hr)); ew(2) = -2.0_dp/(hl*hr); ew(3) = 2.0_dp/(hr*(hl+hr))
        end if
        do idir = 1, 3
           select case (kdir)
           case (1)
              fs = wCTprim1(iw_mag(idir),1:3)
           case (2)
              fs = wCTprim2(iw_mag(idir),1:3)
           case default
              fs = wCTprim3(iw_mag(idir),1:3)
           end select
           ! dq(k,i) = d(B_i)/dq_k, d2q(k,i) = d2(B_i)/dq_k**2
           dq(kdir,idir)  = cw(1)*fs(1) + cw(2)*fs(2) + cw(3)*fs(3)
           d2q(kdir,idir) = ew(1)*fs(1) + ew(2)*fs(2) + ew(3)*fs(3)
        end do
     end do
     rr = x(1)
  #:if GEOM == 'spherical'
     sn = sin(x(2)); ct = cos(x(2))/sn
     ! J_r     = (1/(r sin)) [d_theta(sin B_phi) - d_phi B_theta]
     ! J_theta = (1/(r sin)) d_phi B_r - (1/r) d_r(r B_phi)
     ! J_phi   = (1/r) [d_r(r B_theta) - d_theta B_r]
     Jdir1 = dq(2,3)/rr + ct*bc(3)/rr - dq(3,2)/(rr*sn)
     Jdir2 = dq(3,1)/(rr*sn) - dq(1,3) - bc(3)/rr
     Jdir3 = dq(1,2) + bc(2)/rr - dq(2,1)/rr
     do idir = 1, 3
        lapb(idir) = d2q(1,idir) + 2.0_dp*dq(1,idir)/rr &
             + (d2q(2,idir) + ct*dq(2,idir))/rr**2 &
             + d2q(3,idir)/(rr*sn)**2
     end do
     lapb(1) = lapb(1) - 2.0_dp*bc(1)/rr**2 &
          - 2.0_dp*(dq(2,2) + ct*bc(2))/rr**2 - 2.0_dp*dq(3,3)/(rr**2*sn)
     lapb(2) = lapb(2) + 2.0_dp*dq(2,1)/rr**2 - bc(2)/(rr*sn)**2 &
          - 2.0_dp*ct*dq(3,3)/(rr**2*sn)
     lapb(3) = lapb(3) - bc(3)/(rr*sn)**2 + 2.0_dp*dq(3,1)/(rr**2*sn) &
          + 2.0_dp*ct*dq(3,2)/(rr**2*sn)
  #:else
     ! (r, z, phi) is left-handed (r x z = -phi), so the Cartesian index
     ! pattern of the curl gives -J here; written out per component:
     ! J_r   = (1/r) d_phi B_z - d_z B_phi
     ! J_z   = (1/r) d_r(r B_phi) - (1/r) d_phi B_r
     ! J_phi = d_z B_r - d_r B_z
     Jdir1 = dq(3,2)/rr - dq(2,3)
     Jdir2 = dq(1,3) + bc(3)/rr - dq(3,1)/rr
     Jdir3 = dq(2,1) - dq(1,2)
     do idir = 1, 3
        lapb(idir) = d2q(1,idir) + dq(1,idir)/rr + d2q(2,idir) + d2q(3,idir)/rr**2
     end do
     lapb(1) = lapb(1) - bc(1)/rr**2 - 2.0_dp*dq(3,3)/rr**2
     lapb(3) = lapb(3) - bc(3)/rr**2 + 2.0_dp*dq(3,1)/rr**2
  #:endif

  #:if defined('ETA_USR')
     ! eta at this cell and at the stencil points themselves (exact positions),
     ! grad(eta) in physical components; see the Cartesian branch for why the
     ! neighbours are evaluated with this cell's J
     Jc = [Jdir1, Jdir2, Jdir3]
     eta_c = eta_usr(wCTprim1(:,2), Jc, x, qtC)
     do kdir = 1, 3
        select case (kdir)
        case (1)
           hl = xs1(2,1) - xs1(1,1); hr = xs1(3,1) - xs1(2,1)
           eta_m = eta_usr(wCTprim1(:,1), Jc, xs1(1,:), qtC)
           eta_p = eta_usr(wCTprim1(:,3), Jc, xs1(3,:), qtC)
        case (2)
           hl = xs2(2,2) - xs2(1,2); hr = xs2(3,2) - xs2(2,2)
           eta_m = eta_usr(wCTprim2(:,1), Jc, xs2(1,:), qtC)
           eta_p = eta_usr(wCTprim2(:,3), Jc, xs2(3,:), qtC)
        case default
           hl = xs3(2,3) - xs3(1,3); hr = xs3(3,3) - xs3(2,3)
           eta_m = eta_usr(wCTprim3(:,1), Jc, xs3(1,:), qtC)
           eta_p = eta_usr(wCTprim3(:,3), Jc, xs3(3,:), qtC)
        end select
        geta(kdir) = -hr/(hl*(hl+hr))*eta_m + (hr-hl)/(hl*hr)*eta_c &
             + hl/(hr*(hl+hr))*eta_p
     end do
    #:if GEOM == 'spherical'
     geta(2) = geta(2)/rr
     geta(3) = geta(3)/(rr*sn)
     ! -curl(eta J) = eta lapl(B) - grad(eta) x J
     getaxj(1) = geta(2)*Jdir3 - geta(3)*Jdir2
     getaxj(2) = geta(3)*Jdir1 - geta(1)*Jdir3
     getaxj(3) = geta(1)*Jdir2 - geta(2)*Jdir1
    #:else
     geta(3) = geta(3)/rr
     ! the cross product in the left-handed (r, z, phi) order changes sign
     getaxj(1) = -(geta(2)*Jdir3 - geta(3)*Jdir2)
     getaxj(2) = -(geta(3)*Jdir1 - geta(1)*Jdir3)
     getaxj(3) = -(geta(1)*Jdir2 - geta(2)*Jdir1)
    #:endif
     do idir = 1, 3
        wnew(iw_mag(idir)) = wnew(iw_mag(idir)) + qdt*(eta_c*lapb(idir) - getaxj(idir))
        wnew(iw_e) = wnew(iw_e) + qdt*(eta_c*lapb(idir) - getaxj(idir))*bc(idir)
     end do
     wnew(iw_e) = wnew(iw_e) + qdt*eta_c*(Jdir1**2+Jdir2**2+Jdir3**2)
  #:else
     do idir = 1, 3
        wnew(iw_mag(idir)) = wnew(iw_mag(idir)) + qdt*mhd_eta*lapb(idir)
        wnew(iw_e) = wnew(iw_e) + qdt*mhd_eta*lapb(idir)*bc(idir)
     end do
     wnew(iw_e) = wnew(iw_e) + qdt*mhd_eta*(Jdir1**2+Jdir2**2+Jdir3**2)
  #:endif
#:endif
#:endif

#:if defined('EGLM')
     ! Dedner et al. (2002)'s extended GLM sources.
     gpsi(1) = (wCTprim1(psi_,3)-wCTprim1(psi_,1))/(2.0_dp*dx(1))
     gpsi(2) = (wCTprim2(psi_,3)-wCTprim2(psi_,1))/(2.0_dp*dx(2))
     gpsi(3) = (wCTprim3(psi_,3)-wCTprim3(psi_,1))/(2.0_dp*dx(3))
     ! In a curvilinear build dx is the physical cell length (bgeo%ds), so
     ! these central differences are the physical gradient components; and
     ! d(B_i)/ds_i alone, which div B adds to below.
     divb = (wCTprim1(iw_mag(1),3)-wCTprim1(iw_mag(1),1))/(2.0_dp*dx(1))&
           +(wCTprim2(iw_mag(2),3)-wCTprim2(iw_mag(2),1))/(2.0_dp*dx(2))&
           +(wCTprim3(iw_mag(3),3)-wCTprim3(iw_mag(3),1))/(2.0_dp*dx(3))
#:if GEOM == 'spherical'
     ! The terms of the varying face areas, div B = ... + (2 B_r + cot(theta)
     ! B_theta)/r, at the cell's barycentre x: dx = bgeo%ds is the extent
     ! through that same point, (dr, r dtheta, r sin(theta) dphi), so for a
     ! uniform field they cancel the angular differences above to O(h**2),
     ! up to the axis (where r, theta of the barycentre stay > 0).
     divb = divb + (2.0_dp*wCTprim1(iw_mag(1),2) &
          + wCTprim1(iw_mag(2),2)*cos(x(2))/sin(x(2))) / x(1)
#:elif GEOM == 'cylindrical'
     ! div B = ... + B_r/r at the barycentre, as for spherical above
     ! (dx = (dr, dz, r dphi) through it; r > 0 also on the axis).
     divb = divb + wCTprim1(iw_mag(1),2) / x(1)
#:endif
     do idir = 1,3
        wnew(iw_e) = wnew(iw_e)-qdt*wCTprim1(iw_mag(idir),2)*gpsi(idir)
#:if defined('B0SPLIT')
        wnew(iw_mom(idir)) = wnew(iw_mom(idir))-qdt*(wCTprim1(iw_mag(idir),2)+b0c(idir))*divb
#:else
        wnew(iw_mom(idir)) = wnew(iw_mom(idir))-qdt*wCTprim1(iw_mag(idir),2)*divb
#:endif
     end do
#:endif

#:if defined('HYPERTC')
    btc(1:3) = wCTprim1(iw_mag(1:3),2)
#:if defined('B0SPLIT')
    btc(1:3) = btc(1:3) + b0c(1:3)
#:endif
    ! ---- 1. Local thermodynamic state ----
    Te_c  = wCTprim1(iw_e,2) / wCTprim1(iw_rho,2)
    rho_c = wCTprim1(iw_rho,2)
    pth_c = wCTprim1(iw_e,2)

    ! ---- 2. Temperature gradient ----
    gradT(1) = (wCTprim1(iw_e,3)/wCTprim1(iw_rho,3) - wCTprim1(iw_e,1)/wCTprim1(iw_rho,1)) / (2.d0*dx(1))
    gradT(2) = (wCTprim2(iw_e,3)/wCTprim2(iw_rho,3) - wCTprim2(iw_e,1)/wCTprim2(iw_rho,1)) / (2.d0*dx(2))
    gradT(3) = (wCTprim3(iw_e,3)/wCTprim3(iw_rho,3) - wCTprim3(iw_e,1)/wCTprim3(iw_rho,1)) / (2.d0*dx(3))
#:if defined('EQUITHERMAL')
    ! background state; its conductive flux along the total field is subtracted below
    Te_0  = wCTprim1(p0_,2) / wCTprim1(rho0_,2)
    q_sat0 = 1.5d0 * wCTprim1(rho0_,2) * Te_0**1.5d0
    gradT0(1) = (wCTprim1(p0_,3)/wCTprim1(rho0_,3) - wCTprim1(p0_,1)/wCTprim1(rho0_,1)) / (2.d0*dx(1))
    gradT0(2) = (wCTprim2(p0_,3)/wCTprim2(rho0_,3) - wCTprim2(p0_,1)/wCTprim2(rho0_,1)) / (2.d0*dx(2))
    gradT0(3) = (wCTprim3(p0_,3)/wCTprim3(rho0_,3) - wCTprim3(p0_,1)/wCTprim3(rho0_,1)) / (2.d0*dx(3))
#:endif

    !---------------------------------
    ! Anisotropic TC code here
    !---------------------------------
#:if defined('HYPERTC_ANISO')
    ! ---- 3. Field direction ----
    Bmag2 = 0.0d0
    do k_tc = 1, ndir
      Bmag2 = Bmag2 + btc(k_tc)**2
    end do
    Bmag       = sqrt(Bmag2)
    Bmag2_safe = max(Bmag2, smalldouble**2)
    do k_tc = 1, ndir
      bhat(k_tc) = btc(k_tc) * Bmag / Bmag2_safe
    end do

    ! ---- 4. Decompose gradT into parallel scalar + perpendicular vector ----
    bgradT = bhat(1)*gradT(1) + bhat(2)*gradT(2) + bhat(3)*gradT(3)
    do k_tc = 1, ndir
      gradT_perp(k_tc) = gradT(k_tc) - bgradT * bhat(k_tc)
    end do
    gradTperp_mag = sqrt(gradT_perp(1)**2 + gradT_perp(2)**2 + gradT_perp(3)**2)

    ! ---- 5. Conductivities ----
    if (tc_kappa_par > 0.0d0) then
      sig_par = tc_kappa_par
    else
      sig_par = tc_kappa0_par * Te_c**2.5d0
    end if
    if (tc_kappa_perp > 0.0d0) then
      sig_perp = tc_kappa_perp
    else
      chi      = htc_Cchi * Bmag * Te_c**1.5d0 / rho_c
      sig_perp = sig_par / (1.0d0 + chi**2)
    end if

    ! ---- 6. Saturation and relaxation times (per channel) ----
    cf2_tc   = (Bmag2 + mhd_gamma*pth_c) / rho_c
    cmax2_tc = 0.0d0
    do k_tc = 1, ndim
      cmax2_tc = max(cmax2_tc, 0.5d0*(cf2_tc + sqrt(abs( &
           cf2_tc**2 - 4.0d0*mhd_gamma*pth_c*btc(k_tc)**2/rho_c**2))))
    end do
    q_sat      = 1.5d0 * rho_c * (pth_c / rho_c)**1.5d0
    f_sat_par  = 1.0d0 / (1.0d0 + abs(sig_par  * bgradT       ) / q_sat)
    f_sat_perp = 1.0d0 / (1.0d0 + abs(sig_perp * gradTperp_mag) / q_sat)
    tau_par  = max(4.d0*dt, f_sat_par *sig_par *Te_c*courantpar**2*(mhd_gamma-1.0d0) / (pth_c*cmax2_tc))
    tau_perp = max(4.d0*dt, f_sat_perp*sig_perp*Te_c*courantpar**2*(mhd_gamma-1.0d0) / (pth_c*cmax2_tc))

    ! ---- 7. Decompose current q onto current field direction ----
    Qpar_proj = wCTprim1(q_(1),2)*bhat(1) + wCTprim1(q_(2),2)*bhat(2) + wCTprim1(q_(3),2)*bhat(3)

    Fpar = f_sat_par*sig_par*bgradT
    do k_tc = 1, ndir
      Fperp(k_tc) = f_sat_perp*sig_perp*gradT_perp(k_tc)
    end do
#:if defined('EQUITHERMAL')
    bgradT0 = bhat(1)*gradT0(1) + bhat(2)*gradT0(2) + bhat(3)*gradT0(3)
    do k_tc = 1, ndir
      gradT0(k_tc) = gradT0(k_tc) - bgradT0 * bhat(k_tc)
    end do
    gradTperp_mag = sqrt(gradT0(1)**2 + gradT0(2)**2 + gradT0(3)**2)
    if (tc_kappa_par > 0.0d0) then
      sig_par0 = tc_kappa_par
    else
      sig_par0 = tc_kappa0_par * Te_0**2.5d0
    end if
    if (tc_kappa_perp > 0.0d0) then
      sig_perp0 = tc_kappa_perp
    else
      chi       = htc_Cchi * Bmag * Te_0**1.5d0 / wCTprim1(rho0_,2)
      sig_perp0 = sig_par0 / (1.0d0 + chi**2)
    end if
    Fpar = Fpar - sig_par0*bgradT0 / (1.0d0 + abs(sig_par0*bgradT0)/q_sat0)
    do k_tc = 1, ndir
      Fperp(k_tc) = Fperp(k_tc) - sig_perp0*gradT0(k_tc) / (1.0d0 + abs(sig_perp0*gradTperp_mag)/q_sat0)
    end do
#:endif

    ! ---- 8. Relax parallel and perpendicular parts, each at its own rate ----
    do k_tc = 1, ndir
      Qperp_proj_k = wCTprim1(q_(k_tc),2) - Qpar_proj * bhat(k_tc)
      wnew(q_(k_tc)) = wnew(q_(k_tc)) &
           - qdt*(Fpar + Qpar_proj)*bhat(k_tc)/tau_par  &
           - qdt*(Fperp(k_tc) + Qperp_proj_k)/tau_perp
    end do

    !---------------------------------
    ! Field-aligned TC code here
    !---------------------------------
#:else
    ! ---- 3. Parallel temperature gradient ----
    Bmag2 = 0.0d0
    bgradT = 0.0d0
    do k_tc = 1, ndir
      Bmag2  = Bmag2  + btc(k_tc)**2
      bgradT = bgradT + btc(k_tc) * gradT(k_tc)
    end do
    Bmag       = sqrt(Bmag2)
    Bmag2_safe = max(Bmag2, smalldouble**2)
    bgradT     = bgradT * Bmag / Bmag2_safe

    ! ---- 4. Conductivity ----
    if (tc_kappa_par > 0.0d0) then
      sig_par = tc_kappa_par
    else
      sig_par = tc_kappa0_par * Te_c**2.5d0
    end if

    ! ---- 5. Saturation and relaxation time ----
    cf2_tc   = (Bmag2 + mhd_gamma*pth_c) / rho_c
    cmax2_tc = 0.0d0
    do k_tc = 1, ndim
      cmax2_tc = max(cmax2_tc, 0.5d0*(cf2_tc + sqrt(abs( &
           cf2_tc**2 - 4.0d0*mhd_gamma*pth_c*btc(k_tc)**2/rho_c**2))))
    end do
    q_sat     = 1.5d0 * rho_c * (pth_c / rho_c)**1.5d0
    f_sat_par = 1.0d0 / (1.0d0 + abs(sig_par * bgradT) / q_sat)
    tau_par   = max(4.d0*dt, f_sat_par*sig_par*Te_c*courantpar**2*(mhd_gamma-1.0d0) / (pth_c*cmax2_tc))

    ! ---- 6. Relax scalar q_par towards saturated Spitzer target ----
    Fpar = f_sat_par*sig_par*bgradT
#:if defined('EQUITHERMAL')
    bgradT0 = (btc(1)*gradT0(1) + btc(2)*gradT0(2) + btc(3)*gradT0(3)) * Bmag / Bmag2_safe
    if (tc_kappa_par > 0.0d0) then
      sig_par0 = tc_kappa_par
    else
      sig_par0 = tc_kappa0_par * Te_0**2.5d0
    end if
    Fpar = Fpar - sig_par0*bgradT0 / (1.0d0 + abs(sig_par0*bgradT0)/q_sat0)
#:endif
    wnew(iw_q) = wnew(iw_q) - qdt*(Fpar + wCTprim1(iw_q,2))/tau_par
#:endif
#:endif

  else
     !---------------------------------
     ! split sources
     !---------------------------------

     ! Not yet implemented

  end if

end subroutine addsource_compact
#:enddef

#:if GEOM == 'spherical'
!> Curvature source terms for spherical coordinates, ported from upstream
!> MPI-AMRVAC's mhd_add_source_geom (3D, cell-centred GLM-MHD branch).
!> *Every* geometric prefactor is the discrete dAdV = (A_upper - A_lower)/dV
!> rather than the continuous 2/r and cot(theta)/r upstream uses directly, for
!> consistency with this fork's HD addsource_geometry
!> (src/hd/mod_hd_templates.fpp).  For the metrics fill_geometry_device builds,
!> dAdV(1) = 2*<1/r> and dAdV(2) = <cot(theta)/r> exactly, so these terms are
!> both well balanced and independent of where in the cell bgeo%x sits - which
!> matters, since bgeo%x is the volume barycentre, not the midpoint of the
!> faces.
#:def addsource_geometry()
subroutine addsource_geometry(qdt, wprim, wnew, x, dAdV)
  ${GPU_ROUTINE_SEQ()}$

  real(dp), intent(in)     :: qdt
  !> primitive variables (rho, velocity, pressure, B, psi) at the current stage
  real(dp), intent(in)     :: wprim(nw_phys)
  !> cell-centre coordinates (r, theta, phi); unused - every geometric factor
  !> comes from dAdV, see the note above
  real(dp), intent(in)     :: x(1:ndim)
  !> (upper minus lower face area) / cell volume, per direction
  real(dp), intent(in)     :: dAdV(1:ndim)
  real(dp), intent(inout)  :: wnew(nw_phys)
  ! .. local ..
  real(dp)                 :: rho, ptot, inv_r, cot_r, source
#:if defined('B0SPLIT')
  real(dp)                 :: b0(3), b1(3), v(3), b0b1
#:endif

  rho   = ${RHO('wprim')}$
  ptot  = wprim(iw_e) + 0.5_dp * (wprim(iw_mag(1))**2 + wprim(iw_mag(2))**2 + &
     wprim(iw_mag(3))**2)
  inv_r = 0.5_dp * dAdV(1)   ! <1/r>
  cot_r = dAdV(2)            ! <cot(theta)/r>

  ! s[m_r] = (2 ptot + rho (v_theta^2 + v_phi^2) - (B_theta^2 + B_phi^2)) / r
  source = (2.0_dp * ptot + rho * (wprim(iw_mom(2))**2 + &
     wprim(iw_mom(3))**2) - (wprim(iw_mag(2))**2 + wprim(iw_mag(3))**2)) * inv_r
  wnew(iw_mom(1)) = wnew(iw_mom(1)) + qdt * source

  ! s[m_theta] = (ptot cot(theta) + rho v_phi^2 cot(theta) - B_phi^2 cot(theta)
  !               - rho v_r v_theta + B_r B_theta) / r
  source = (ptot + rho * wprim(iw_mom(3))**2 - wprim(iw_mag(3))**2) * cot_r + &
     (wprim(iw_mag(1)) * wprim(iw_mag(2)) - rho * wprim(iw_mom(1)) * &
     wprim(iw_mom(2))) * inv_r
  wnew(iw_mom(2)) = wnew(iw_mom(2)) + qdt * source

  ! s[m_phi] = (-rho v_phi (v_r + v_theta cot(theta))
  !             + B_phi (B_r + B_theta cot(theta))) / r
  source = (wprim(iw_mag(3)) * wprim(iw_mag(1)) - rho * wprim(iw_mom(3)) * &
     wprim(iw_mom(1))) * inv_r + (wprim(iw_mag(3)) * wprim(iw_mag(2)) - rho * &
     wprim(iw_mom(3)) * wprim(iw_mom(2))) * cot_r
  wnew(iw_mom(3)) = wnew(iw_mom(3)) + qdt * source

  ! s[B_r] = psi * 2/r (GLM divergence-cleaning coupling only)
  source = 2.0_dp * wprim(psi_) * inv_r
  wnew(iw_mag(1)) = wnew(iw_mag(1)) + qdt * source

  ! s[B_theta] = (v_r B_theta - v_theta B_r + psi cot(theta)) / r
  source = (wprim(iw_mom(1)) * wprim(iw_mag(2)) - wprim(iw_mom(2)) * &
     wprim(iw_mag(1))) * inv_r + wprim(psi_) * cot_r
  wnew(iw_mag(2)) = wnew(iw_mag(2)) + qdt * source

  ! s[B_phi] = (v_r B_phi - v_phi B_r
  !             + (v_theta B_phi - v_phi B_theta) cot(theta)) / r
  source = (wprim(iw_mom(1)) * wprim(iw_mag(3)) - wprim(iw_mom(3)) * &
     wprim(iw_mag(1))) * inv_r + (wprim(iw_mom(2)) * wprim(iw_mag(3)) - &
     wprim(iw_mom(3)) * wprim(iw_mag(2))) * cot_r
  wnew(iw_mag(3)) = wnew(iw_mag(3)) + qdt * source

#:if defined('B0SPLIT')
  ! The terms above hold B1 alone; add what B0 does to it. The B0 B0 terms are
  ! in J0 x B0.
  b0(1:3) = wprim(b0_:b0_+2)
  b1(1:3) = wprim(iw_mag(1:3))
  v(1:3)  = wprim(iw_mom(1:3))
  b0b1    = b0(1)*b1(1) + b0(2)*b1(2) + b0(3)*b1(3)
  wnew(iw_mom(1)) = wnew(iw_mom(1)) + qdt * 2.0_dp*b0(1)*b1(1) * inv_r
  wnew(iw_mom(2)) = wnew(iw_mom(2)) + qdt * ((b0b1 - 2.0_dp*b0(3)*b1(3)) * cot_r &
     + (b0(1)*b1(2) + b1(1)*b0(2)) * inv_r)
  wnew(iw_mom(3)) = wnew(iw_mom(3)) + qdt * ((b0(3)*b1(1) + b1(3)*b0(1)) * inv_r &
     + (b0(3)*b1(2) + b1(3)*b0(2)) * cot_r)
  wnew(iw_mag(2)) = wnew(iw_mag(2)) + qdt * (v(1)*b0(2) - v(2)*b0(1)) * inv_r
  wnew(iw_mag(3)) = wnew(iw_mag(3)) + qdt * ((v(1)*b0(3) - v(3)*b0(1)) * inv_r &
     + (v(2)*b0(3) - v(3)*b0(2)) * cot_r)
#:endif

  ! No geometric source term for psi_ itself (matches upstream).

end subroutine addsource_geometry
#:enddef
#:elif GEOM == 'cylindrical'
!> Curvature source terms for cylindrical (r, z, phi) coordinates, ported
!> from upstream MPI-AMRVAC's mhd_add_source_geom (cylindrical branch,
!> cell-centred GLM-MHD). Only m_r, m_phi, B_phi and B_r (via the GLM psi
!> coupling) pick up curvature terms; m_z and B_z do not. As in the spherical
!> branch above, every geometric prefactor is the discrete dAdV rather than
!> upstream's continuous 1/r, and here dAdV(1) is exactly <1/r> - and, because
!> a cylindrical radial face area is linear in r, exactly 1/r_midpoint as well.
!> It is *not* 1/x(1): bgeo%x holds the volume barycentre, which for a
!> cylindrical annulus sits outside the midpoint.
#:def addsource_geometry()
subroutine addsource_geometry(qdt, wprim, wnew, x, dAdV)
  ${GPU_ROUTINE_SEQ()}$

  real(dp), intent(in)     :: qdt
  !> primitive variables (rho, velocity, pressure, B, psi) at the current stage
  real(dp), intent(in)     :: wprim(nw_phys)
  !> cell-centre coordinates (r, z, phi); unused - every geometric factor
  !> comes from dAdV, see the note above
  real(dp), intent(in)     :: x(1:ndim)
  !> (upper minus lower face area) / cell volume, per direction
  real(dp), intent(in)     :: dAdV(1:ndim)
  real(dp), intent(inout)  :: wnew(nw_phys)
  ! .. local ..
  real(dp)                 :: rho, ptot, inv_r, source
#:if defined('B0SPLIT')
  real(dp)                 :: b0(3), b1(3), b0b1
#:endif

  rho   = ${RHO('wprim')}$
  ptot  = wprim(iw_e) + 0.5_dp * (wprim(iw_mag(1))**2 + wprim(iw_mag(2))**2 + &
     wprim(iw_mag(3))**2)
  inv_r = dAdV(1)   ! <1/r>

  ! s[m_r] = (ptot - B_phi^2 + rho v_phi^2) / r
  source = (ptot - wprim(iw_mag(3))**2 + rho * wprim(iw_mom(3))**2) * inv_r
  wnew(iw_mom(1)) = wnew(iw_mom(1)) + qdt * source

  ! s[m_phi] = (-rho v_phi v_r + B_phi B_r) / r
  source = (wprim(iw_mag(3)) * wprim(iw_mag(1)) - rho * wprim(iw_mom(3)) * &
     wprim(iw_mom(1))) * inv_r
  wnew(iw_mom(3)) = wnew(iw_mom(3)) + qdt * source

  ! s[B_r] = psi / r (GLM divergence-cleaning coupling only)
  source = wprim(psi_) * inv_r
  wnew(iw_mag(1)) = wnew(iw_mag(1)) + qdt * source

  ! s[B_phi] = (B_phi v_r - B_r v_phi) / r
  source = (wprim(iw_mag(3)) * wprim(iw_mom(1)) - wprim(iw_mag(1)) * &
     wprim(iw_mom(3))) * inv_r
  wnew(iw_mag(3)) = wnew(iw_mag(3)) + qdt * source

#:if defined('B0SPLIT')
  ! The terms above hold B1 alone; add what B0 does to it. The B0 B0 terms are
  ! in J0 x B0.
  b0(1:3) = wprim(b0_:b0_+2)
  b1(1:3) = wprim(iw_mag(1:3))
  b0b1    = b0(1)*b1(1) + b0(2)*b1(2) + b0(3)*b1(3)
  wnew(iw_mom(1)) = wnew(iw_mom(1)) + qdt * (b0b1 - 2.0_dp*b0(3)*b1(3)) * inv_r
  wnew(iw_mom(3)) = wnew(iw_mom(3)) + qdt * (b0(3)*b1(1) + b1(3)*b0(1)) * inv_r
  wnew(iw_mag(3)) = wnew(iw_mag(3)) + qdt * (b0(3)*wprim(iw_mom(1)) &
     - b0(1)*wprim(iw_mom(3))) * inv_r
#:endif

end subroutine addsource_geometry
#:enddef
#:endif

#:def to_primitive()
  pure subroutine to_primitive(u)
    ${GPU_ROUTINE_SEQ()}$
    real(dp), intent(inout) :: u(nw_phys)

    u(iw_mom(1))=u(iw_mom(1))/${RHO('u')}$
    u(iw_mom(2))=u(iw_mom(2))/${RHO('u')}$
    u(iw_mom(3))=u(iw_mom(3))/${RHO('u')}$
    u(iw_e)=gamma_1*(u(iw_e)-0.5_dp*&
      (${RHO('u')}$*(u(iw_mom(1))**2+u(iw_mom(2))**2+u(iw_mom(3))**2)+&
       u(iw_mag(1))**2+u(iw_mag(2))**2+u(iw_mag(3))**2))

  end subroutine to_primitive
#:enddef

#:def to_conservative()  
  pure subroutine to_conservative(u)
    ${GPU_ROUTINE_SEQ()}$
    real(dp), intent(inout) :: u(nw_phys)

    ! Compute energy from pressure and kinetic energy
    u(iw_e)=u(iw_e)*inv_gamma_1+0.5_dp*&
      (${RHO('u')}$*(u(iw_mom(1))**2+u(iw_mom(2))**2+u(iw_mom(3))**2)+&
       u(iw_mag(1))**2+u(iw_mag(2))**2+u(iw_mag(3))**2)
    ! Compute momentum from density and velocity components
    u(iw_mom(1))=${RHO('u')}$*u(iw_mom(1))
    u(iw_mom(2))=${RHO('u')}$*u(iw_mom(2))
    u(iw_mom(3))=${RHO('u')}$*u(iw_mom(3))

  end subroutine to_conservative
#:enddef

#:if defined('EQUISPLIT')
#:def add_equilibrium()
  !> Turn a primitive state of deviations into the full density and pressure
  pure subroutine add_equilibrium(u)
    ${GPU_ROUTINE_SEQ()}$
    real(dp), intent(inout) :: u(nw_phys)

    u(iw_rho) = u(iw_rho) + u(rho0_)
    u(iw_e)   = u(iw_e) + u(p0_)

  end subroutine add_equilibrium
#:enddef
#:endif

#:def fix_prim_state()
  !> Make a reconstructed primitive face state admissible before it is handed
  !> to the Riemann solver. The MUSCL reconstruction limits every slot of the
  !> state independently, so a face state can come out with a negative
  !> density or pressure even where both neighbouring cells are admissible.
  !> Floor both, at mhd_small_density and mhd_small_pressure in &mhd_list.
  !> Both default to zero, in which case the max() calls only clip values
  !> that were already negative and leave every admissible state bit-for-bit
  !> unchanged. Only the face states are floored, not the cell averages.
  pure subroutine fix_prim_state(u)
    ${GPU_ROUTINE_SEQ()}$
    real(dp), intent(inout) :: u(nw_phys)

    u(iw_rho) = max(u(iw_rho), mhd_small_density#{if defined('EQUISPLIT')}# - u(rho0_)#{endif}#)
    u(iw_e)   = max(u(iw_e),   mhd_small_pressure#{if defined('EQUISPLIT')}# - u(p0_)#{endif}#)

  end subroutine fix_prim_state
#:enddef

#:def modify_face_states()
  !> GLM face values of B_n and psi (Dedner et al. 2002, JCP 175, 645,
  !> Eq. 42; upstream's mhd_modify_wLR), given to both face states: the exact
  !> solution of their linear Riemann problem, whose waves travel at +-c_h
  !> (c_h = cmax_global). Every Riemann solver then sees one normal field,
  !> and with no jump left in B_n and psi every scheme returns their exact
  !> flux, (psi, c_h**2 B_n), so they need no flux_type override. The
  !> pressure is kept; the energy follows the new B_n.
  pure subroutine modify_face_states(uL, uR, flux_dim)
    use mod_global_parameters, only: cmax_global
    ${GPU_ROUTINE_SEQ()}$
    real(dp), intent(inout) :: uL(nw_phys), uR(nw_phys)
    integer,  intent(in)    :: flux_dim

    real(dp) :: bn, psi

    bn  = 0.5_dp*(uL(iw_mag(flux_dim)) + uR(iw_mag(flux_dim)) &
          - (uR(psi_) - uL(psi_))/cmax_global)
    psi = 0.5_dp*(uL(psi_) + uR(psi_) &
          - cmax_global*(uR(iw_mag(flux_dim)) - uL(iw_mag(flux_dim))))
    uL(iw_mag(flux_dim)) = bn
    uR(iw_mag(flux_dim)) = bn
    uL(psi_) = psi
    uR(psi_) = psi

  end subroutine modify_face_states
#:enddef

#:def get_flux()
#:if defined('B0SPLIT')
  !> Flux of the split system for the field B0 + B1 (u holds B1 and B0); with
  !> B0 = 0 it is the flux of the unsplit system. With mhd_equi_split the
  !> momentum flux holds p1 only, u holding rho1, p1, rho0 and p0.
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
    real(dp)              :: ptotal, b0(3), bt(3)
#:if defined('HYPERTC') and not defined('HYPERTC_ANISO')
    real(dp)              :: Bmag2_tc, Bmag_tc
#:endif

    b0(1:3) = u(b0_:b0_+2)
    bt(1:3) = u(iw_mag(1:3)) + b0(1:3)

    ! Hyperbolic TC field geometry
#:if defined('HYPERTC') and not defined('HYPERTC_ANISO')
    Bmag2_tc = bt(1)**2 + bt(2)**2 + bt(3)**2
    Bmag_tc  = sqrt(max(Bmag2_tc, smalldouble**2))
#:endif

#:if defined('MHD_ENERGY_ONLY')
    flux = 0.0_dp
#:if defined('HYPERTC_ANISO')
    flux(iw_e) = u(iw_qvec(flux_dim))
#:elif defined('HYPERTC')
    flux(iw_e) = u(iw_q) * bt(flux_dim) / Bmag_tc
#:endif
    return
#:endif

    ! Density flux
    flux(iw_rho)=${RHO('u')}$*u(iw_mom(flux_dim))

    ! Momentum flux with pressure term; the B0 B0 stress is the J0 x B0 source
    flux(iw_mom(1))=${RHO('u')}$*u(iw_mom(1))*u(iw_mom(flux_dim))-&
      bt(flux_dim)*u(iw_mag(1))-u(iw_mag(flux_dim))*b0(1)
    flux(iw_mom(2))=${RHO('u')}$*u(iw_mom(2))*u(iw_mom(flux_dim))-&
      bt(flux_dim)*u(iw_mag(2))-u(iw_mag(flux_dim))*b0(2)
    flux(iw_mom(3))=${RHO('u')}$*u(iw_mom(3))*u(iw_mom(flux_dim))-&
      bt(flux_dim)*u(iw_mag(3))-u(iw_mag(flux_dim))*b0(3)
    ptotal=u(iw_e)+u(iw_mag(1))*bt(1)+u(iw_mag(2))*bt(2)+u(iw_mag(3))*bt(3)-&
      0.5_dp*(u(iw_mag(1))**2+u(iw_mag(2))**2+u(iw_mag(3))**2)
    flux(iw_mom(flux_dim))=flux(iw_mom(flux_dim))+ptotal

    ! Energy flux: v_n (e1 + ptotal) - B_n (v.B1), e1 = p/(gamma-1) + kinetic + B1^2/2
    ! (no psi term, as upstream: the cleaning of B1 exchanges heat with B1^2/2 only)
    flux(iw_e)=u(iw_mom(flux_dim))*(u(iw_e)*inv_gamma_1+0.5_dp*&
      ${RHO('u')}$*(u(iw_mom(1))**2+u(iw_mom(2))**2+u(iw_mom(3))**2)+&
      ptotal+0.5_dp*(u(iw_mag(1))**2+u(iw_mag(2))**2+u(iw_mag(3))**2))-bt(flux_dim)*&
      (u(iw_mag(1))*u(iw_mom(1))+u(iw_mag(2))*u(iw_mom(2))+u(iw_mag(3))*u(iw_mom(3)))

#:if defined('EQUISPLIT')
    ! enthalpy flux of p0; e1 does not hold p0/(gamma-1), which is static
    flux(iw_e)=flux(iw_e)+u(iw_mom(flux_dim))*u(p0_)*(inv_gamma_1+1.0_dp)
#:endif

    ! Magnetic flux
    flux(iw_mag(1))=u(iw_mom(flux_dim))*bt(1)-bt(flux_dim)*u(iw_mom(1))
    flux(iw_mag(2))=u(iw_mom(flux_dim))*bt(2)-bt(flux_dim)*u(iw_mom(2))
    flux(iw_mag(3))=u(iw_mom(flux_dim))*bt(3)-bt(flux_dim)*u(iw_mom(3))

    ! GLM psi flux
    flux(iw_mag(flux_dim))=u(psi_)
      !f_i[psi]=Ch^2*b_{i} Eq. 24e and Eq. 38c Dedner et al 2002 JCP, 175, 645
    flux(psi_)=cmax_global**2*u(iw_mag(flux_dim))

    ! Tracer flux. Note that tracers stay conservative.
#:if defined('N_TRACER')
  #:for i in range(1, N_TRACER_+1)
      flux(tracer(${i}$)) = u(tracer(${i}$)) * u(iw_mom(flux_dim))
  #:endfor
#:endif

    ! Hyperbolic TC fluxes
#:if defined('HYPERTC_ANISO')
    flux(iw_e)       = flux(iw_e) + u(iw_qvec(flux_dim))
    flux(iw_qvec(1)) = 0.0_dp
    flux(iw_qvec(2)) = 0.0_dp
    flux(iw_qvec(3)) = 0.0_dp
#:elif defined('HYPERTC')
    flux(iw_e) = flux(iw_e) + u(iw_q) * bt(flux_dim) / Bmag_tc
    flux(iw_q) = 0.0_dp
#:endif

  end subroutine get_flux
#:else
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
    real(dp)              :: ptotal
#:if defined('HYPERTC') and not defined('HYPERTC_ANISO')
    real(dp)              :: Bmag2_tc, Bmag_tc
#:endif

    ! Hyperbolic TC field geometry
#:if defined('HYPERTC') and not defined('HYPERTC_ANISO')
    Bmag2_tc = u(iw_mag(1))**2 + u(iw_mag(2))**2 + u(iw_mag(3))**2
    Bmag_tc  = sqrt(max(Bmag2_tc, smalldouble**2))
#:endif

#:if defined('MHD_ENERGY_ONLY')
    flux = 0.0_dp
#:if defined('HYPERTC_ANISO')
    flux(iw_e) = u(iw_qvec(flux_dim))
#:elif defined('HYPERTC')
    flux(iw_e) = u(iw_q) * u(iw_mag(flux_dim)) / Bmag_tc
#:endif
    return
#:endif

    ! Density flux
    flux(iw_rho)=u(iw_rho)*u(iw_mom(flux_dim))

    ! Momentum flux with pressure term
    flux(iw_mom(1))=u(iw_rho)*u(iw_mom(1))*u(iw_mom(flux_dim))-&
      u(iw_mag(flux_dim))*u(iw_mag(1))
    flux(iw_mom(2))=u(iw_rho)*u(iw_mom(2))*u(iw_mom(flux_dim))-&
      u(iw_mag(flux_dim))*u(iw_mag(2))
    flux(iw_mom(3))=u(iw_rho)*u(iw_mom(3))*u(iw_mom(flux_dim))-&
      u(iw_mag(flux_dim))*u(iw_mag(3))
    ptotal=u(iw_e)+0.5_dp*(u(iw_mag(1))**2+u(iw_mag(2))**2+u(iw_mag(3))**2)
    flux(iw_mom(flux_dim))=flux(iw_mom(flux_dim))+ptotal

    ! Energy flux
    flux(iw_e)=u(iw_mom(flux_dim))*(u(iw_e)*inv_gamma_1+0.5_dp*&
      u(iw_rho)*(u(iw_mom(1))**2+u(iw_mom(2))**2+u(iw_mom(3))**2)+&
      2.0_dp*ptotal-u(iw_e))-u(iw_mag(flux_dim))*&
      (u(iw_mag(1))*u(iw_mom(1))+u(iw_mag(2))*u(iw_mom(2))+u(iw_mag(3))*u(iw_mom(3)))

    ! Magnetic flux
    flux(iw_mag(1))=u(iw_mom(flux_dim))*u(iw_mag(1))-u(iw_mag(flux_dim))*u(iw_mom(1))
    flux(iw_mag(2))=u(iw_mom(flux_dim))*u(iw_mag(2))-u(iw_mag(flux_dim))*u(iw_mom(2))
    flux(iw_mag(3))=u(iw_mom(flux_dim))*u(iw_mag(3))-u(iw_mag(flux_dim))*u(iw_mom(3))

    ! GLM psi flux
    flux(iw_mag(flux_dim))=u(psi_)
      !f_i[psi]=Ch^2*b_{i} Eq. 24e and Eq. 38c Dedner et al 2002 JCP, 175, 645
    flux(psi_)=cmax_global**2*u(iw_mag(flux_dim))

    ! Tracer flux. Note that tracers stay conservative.
#:if defined('N_TRACER')
  #:for i in range(1, N_TRACER_+1)
      flux(tracer(${i}$)) = u(tracer(${i}$)) * u(iw_mom(flux_dim))
  #:endfor
#:endif

    ! Hyperbolic TC fluxes
#:if defined('HYPERTC_ANISO')
    flux(iw_e)       = flux(iw_e) + u(iw_qvec(flux_dim))
    flux(iw_qvec(1)) = 0.0_dp
    flux(iw_qvec(2)) = 0.0_dp
    flux(iw_qvec(3)) = 0.0_dp
#:elif defined('HYPERTC')
    flux(iw_e) = flux(iw_e) + u(iw_q) * u(iw_mag(flux_dim)) / Bmag_tc
    flux(iw_q) = 0.0_dp
#:endif

  end subroutine get_flux
#:endif
#:enddef

#:def get_cmax()
!> Returns maximum local signal speed |v_n| + c_f (fast magnetosonic) from primitive state u in direction flux_dim;
!> used in LLF/TVDLF flux estimation.
pure real(dp) function get_cmax(u, x, flux_dim) result(wC)
  ${GPU_ROUTINE_SEQ()}$
  real(dp), intent(in)  :: u(nw_phys)
  real(dp), intent(in)  :: x(1:ndim)
  integer, intent(in)   :: flux_dim

  real(dp) :: inv_rho, b2, cfast2, bt(3)

  bt(1:3) = u(iw_mag(1:3))
#:if defined('B0SPLIT')
  bt(1:3) = bt(1:3) + u(b0_:b0_+2)
#:endif
  inv_rho=1.0_dp/${RHO('u')}$
  wC=mhd_gamma*${PTH('u')}$*inv_rho
  cfast2=(bt(1)**2+bt(2)**2+bt(3)**2)*inv_rho+wC
  b2=cfast2**2-4.0_dp*wC*bt(flux_dim)**2*inv_rho
  if(b2<0.d0) b2=0.d0
  wC=sqrt(0.5_dp*(cfast2+sqrt(b2)))+abs(u(iw_mom(flux_dim)))

end function get_cmax
#:enddef  

#:def get_rho()
  pure real(dp) function get_rho(w, x) result(rho)
    ${GPU_ROUTINE_SEQ()}$
    real(dp), intent(in)  :: w(nw_phys)
    real(dp), intent(in)  :: x(1:ndim)

    rho = ${RHO('w')}$
  end function get_rho
#:enddef

#:def get_pthermal()
pure real(dp) function get_pthermal(w, x) result(pth)
  ${GPU_ROUTINE_SEQ()}$
  real(dp), intent(in)  :: w(nw_phys)
  real(dp), intent(in)  :: x(1:ndim)

  pth = gamma_1*(w(iw_e)-0.5_dp*sum(w(iw_mom(:))**2)/${RHO('w')}$ &
       -0.5_dp*(w(iw_mag(1))**2+w(iw_mag(2))**2+w(iw_mag(3))**2))#{if defined('EQUISPLIT')}# + w(p0_)#{endif}#
end function get_pthermal
#:enddef

#:def get_Rfactor()
pure real(dp) function get_Rfactor() result(Rfactor)
  ${GPU_ROUTINE_SEQ()}$
  Rfactor = 1.0d0
end function get_Rfactor
#:enddef

#:def estimate_speeds_minmax()
!> Davis (1988) min/max wave speed estimates wL = min(v_n - c_f), wR = max(v_n + c_f) (fast magnetosonic) over left/right states;
!> used in HLL flux estimation.
subroutine estimate_speeds_minmax(uL, uR, xC, flux_dim, wL, wR)
  ${GPU_ROUTINE_SEQ()}$
  real(dp), intent(in)  :: uL(nw_phys), uR(nw_phys)
  real(dp), intent(in)  :: xC(ndim)
  integer, intent(in)   :: flux_dim
  real(dp), intent(out) :: wL, wR

  real(dp) :: inv_rho, cs2, cA2, cAn2, sum2, discriminant, cfL, cfR
  real(dp) :: btL(3), btR(3)

  btL(1:3) = uL(iw_mag(1:3))
  btR(1:3) = uR(iw_mag(1:3))
#:if defined('B0SPLIT')
  btL(1:3) = btL(1:3) + uL(b0_:b0_+2)
  btR(1:3) = btR(1:3) + uR(b0_:b0_+2)
#:endif

  ! Left state
  inv_rho = 1.0_dp / ${RHO('uL')}$
  cs2 = mhd_gamma * ${PTH('uL')}$ * inv_rho
  cA2 = (btL(1)**2 + btL(2)**2 + btL(3)**2) * inv_rho
  cAn2 = btL(flux_dim)**2 * inv_rho
  sum2 = cs2 + cA2
  discriminant = max(sum2**2 - 4.0_dp*cs2*cAn2, 0.0_dp)
  cfL = sqrt(0.5_dp * (sum2 + sqrt(discriminant)))

  ! Right state
  inv_rho = 1.0_dp / ${RHO('uR')}$
  cs2 = mhd_gamma * ${PTH('uR')}$ * inv_rho
  cA2 = (btR(1)**2 + btR(2)**2 + btR(3)**2) * inv_rho
  cAn2 = btR(flux_dim)**2 * inv_rho
  sum2 = cs2 + cA2
  discriminant = max(sum2**2 - 4.0_dp*cs2*cAn2, 0.0_dp)
  cfR = sqrt(0.5_dp * (sum2 + sqrt(discriminant)))
  
  wL = min(uL(iw_mom(flux_dim)) - cfL, uR(iw_mom(flux_dim)) - cfR)
  wR = max(uL(iw_mom(flux_dim)) + cfL, uR(iw_mom(flux_dim)) + cfR)

end subroutine estimate_speeds_minmax
#:enddef

#:def write_info()
  !> Write this module's parameters to a .dat file header
  subroutine mhd_write_info(fh)
    use mod_global_parameters
    integer, intent(in)                 :: fh

    integer                             :: er
    integer, parameter                  :: n_par = 1
    double precision                    :: values(n_par)
    integer, dimension(MPI_STATUS_SIZE) :: st
    character(len=name_len)             :: names(n_par)

    call MPI_FILE_WRITE(fh, n_par, 1, MPI_INTEGER, st, er)

    names(1) = "gamma"
    values(1) = mhd_gamma
    call MPI_FILE_WRITE(fh, values, n_par, MPI_DOUBLE_PRECISION, st, er)
    call MPI_FILE_WRITE(fh, names, n_par * name_len, MPI_CHARACTER, st, er)
  end subroutine mhd_write_info
#:enddef

#:def estimate_speeds_hllc()
!> Outer signal speeds for HLLC: the same Davis (1988) fast-magnetosonic bounds
!> HLL uses, as upstream MPI-AMRVAC does.
subroutine estimate_speeds_hllc(uL, uR, xC, flux_dim, sL, sR)
  ${GPU_ROUTINE_SEQ()}$
  real(dp), intent(in)  :: uL(nw_phys), uR(nw_phys)
  real(dp), intent(in)  :: xC(ndim)
  integer,  intent(in)  :: flux_dim
  real(dp), intent(out) :: sL, sR

  call estimate_speeds_minmax(uL, uR, xC, flux_dim, sL, sR)

end subroutine estimate_speeds_hllc
#:enddef


#:def hllc_flux()
!> HLLC flux for ideal MHD after Li S., JCP 203 (2005) 344, ported from
!> upstream MPI-AMRVAC's mhd_get_lCD/mhd_get_wCD.
!> The contact speed is that of the HLL average state, s* = m_n/rho of U_hll,
!> and the magnetic field in the star region is B_hll on both sides of the
!> contact. Every slot without a star-state formula of its own (B, psi and the
!> HYPERTC heat fluxes) takes U* = U_hll, which makes its flux exactly the HLL
!> flux. For B_n and psi, which modify_face_states makes equal on both sides,
!> that is their exact flux (psi, c_h**2 B_n), as under 'hll'.
!> uL/uR are primitive on entry and conservative on exit. degenerate is set
!> when sR - sL vanishes, and F is then left for the caller to replace with
!> its LLF fallback.
subroutine hllc_flux(uL, uR, flux_l, flux_r, sL, sR, flux_dim, F, degenerate)
  ${GPU_ROUTINE_SEQ()}$
  real(dp), intent(inout) :: uL(nw_phys), uR(nw_phys)
  real(dp), intent(in)    :: flux_l(nw_flux), flux_r(nw_flux)
  real(dp), intent(in)    :: sL, sR
  integer,  intent(in)    :: flux_dim
  real(dp), intent(out)   :: F(nw_flux)
  logical,  intent(out)   :: degenerate

  real(dp) :: whll(nw_flux)
  real(dp) :: unL, unR, ds, s_star
  real(dp), parameter :: eps = 1e-14_dp

  degenerate = .false.

  ! normal velocities, cached before uL/uR are overwritten to conservative
  unL = uL(iw_mom(flux_dim))
  unR = uR(iw_mom(flux_dim))

  call to_conservative(uL)
  call to_conservative(uR)

  if (0._dp .le. sL) then
    F = flux_l
    return
  elseif (0._dp .ge. sR) then
    F = flux_r
    return
  end if

  ds = sR - sL
  if (ds <= eps*(abs(sL) + abs(sR))) then
    degenerate = .true.
    F = 0._dp
    return
  end if

  ! intermediate HLL state, and the contact speed it implies
  whll = (sR*uR(1:nw_flux) - sL*uL(1:nw_flux) + flux_l - flux_r) / ds
  s_star = whll(iw_mom(flux_dim)) / whll(iw_rho)

  if (s_star <= sL .or. s_star >= sR) then
    ! contact speed outside the fan: fall back to the HLL flux
    F = (sR*flux_l - sL*flux_r + sL*sR*(uR(1:nw_flux) - uL(1:nw_flux))) / ds
    return
  end if

  ! On the contact itself take the side of the smaller sector of the fan, as
  ! upstream does.
  if (s_star > 0._dp .or. (s_star == 0._dp .and. -sL < sR)) then
    call hllc_star_flux(uL, flux_l, sL, unL, s_star, whll, flux_dim, F)
  else
    call hllc_star_flux(uR, flux_r, sR, unR, s_star, whll, flux_dim, F)
  end if

end subroutine hllc_flux

!> Flux F_*K = F_K + s_K (U_*K - U_K) of one star state, Li (2005) Eqs. 17-31.
!> uK is conservative, unK its normal velocity.
subroutine hllc_star_flux(uK, fK, sK, unK, s_star, whll, flux_dim, F)
  ${GPU_ROUTINE_SEQ()}$
  real(dp), intent(in)  :: uK(nw_phys), fK(nw_flux)
  real(dp), intent(in)  :: sK, unK, s_star
  real(dp), intent(in)  :: whll(nw_flux)
  integer,  intent(in)  :: flux_dim
  real(dp), intent(out) :: F(nw_flux)

  real(dp) :: ustar(nw_flux)
  real(dp) :: inv_ds_star, rho_fac, bn_star, ptot_star, vdotb_hll
  integer  :: idir

  inv_ds_star = 1._dp / (sK - s_star)
  rho_fac     = (sK - unK) * inv_ds_star
  bn_star     = whll(iw_mag(flux_dim))

  ! magnetic field (Eq. 31), psi and any heat flux slots: the HLL state
  ustar = whll

  ustar(iw_rho) = uK(iw_rho) * rho_fac
#:if defined('N_TRACER')
  #:for i in range(1, N_TRACER_+1)
  ustar(tracer(${i}$)) = uK(tracer(${i}$)) * rho_fac
  #:endfor
#:endif

  ! momentum (Eqs. 20-22)
  do idir = 1, 3
     if (idir == flux_dim) then
        ustar(iw_mom(idir)) = ustar(iw_rho) * s_star
     else
        ustar(iw_mom(idir)) = (sK*uK(iw_mom(idir)) - fK(iw_mom(idir)) &
             - bn_star*whll(iw_mag(idir))) * inv_ds_star
     end if
  end do

  ! total pressure (Eq. 17) and energy (Eq. 31)
  ptot_star = uK(iw_rho)*(sK - unK)*(s_star - unK) &
       + fK(iw_mom(flux_dim)) - uK(iw_mom(flux_dim))*unK + bn_star**2
  vdotb_hll = (whll(iw_mom(1))*whll(iw_mag(1)) + whll(iw_mom(2))*whll(iw_mag(2)) &
       + whll(iw_mom(3))*whll(iw_mag(3))) / whll(iw_rho)
  ustar(iw_e) = (sK*uK(iw_e) - fK(iw_e) + s_star*ptot_star - vdotb_hll*bn_star) &
       * inv_ds_star

  F = fK + sK*(ustar - uK(1:nw_flux))

end subroutine hllc_star_flux

#:if defined('B0SPLIT')
!> hllc_flux for the split system: the Riemann problem is solved for the total
!> field B0 + B1, then the flux is put in the split form of get_flux, exact
!> because B0 is the same on both sides of the face:
!> F(e1) = F(e) - B0_t.F(B_t), F(m_i) = F_tot(m_i) + B0_n B0_i - delta_in B0^2/2.
!> uL/uR are primitive (B1) on entry and conservative (B1, e1) on exit.
subroutine hllc_flux_b0(uL, uR, xC, sL, sR, flux_dim, F, degenerate)
  use mod_global_parameters, only: cmax_global
  ${GPU_ROUTINE_SEQ()}$
  real(dp), intent(inout) :: uL(nw_phys), uR(nw_phys)
  real(dp), intent(in)    :: xC(ndim)
  real(dp), intent(in)    :: sL, sR
  integer,  intent(in)    :: flux_dim
  real(dp), intent(out)   :: F(nw_flux)
  logical,  intent(out)   :: degenerate

  real(dp) :: utL(nw_phys), utR(nw_phys), ftl(nw_flux), ftr(nw_flux)
  real(dp) :: b0(3)
  integer  :: idir

  b0(1:3) = uL(b0_:b0_+2)
  utL = uL
  utR = uR
  utL(iw_mag(1:3)) = utL(iw_mag(1:3)) + b0(1:3)
  utR(iw_mag(1:3)) = utR(iw_mag(1:3)) + b0(1:3)
  utL(b0_:b0_+2) = 0._dp
  utR(b0_:b0_+2) = 0._dp
#:if defined('EQUISPLIT')
  call add_equilibrium(utL)
  call add_equilibrium(utR)
  utL(rho0_:p0_) = 0._dp
  utR(rho0_:p0_) = 0._dp
#:endif
  call get_flux(utL, xC, flux_dim, ftl)
  call get_flux(utR, xC, flux_dim, ftr)
  ! psi cleans B1
  ftl(psi_) = cmax_global**2*uL(iw_mag(flux_dim))
  ftr(psi_) = cmax_global**2*uR(iw_mag(flux_dim))

  call hllc_flux(utL, utR, ftl, ftr, sL, sR, flux_dim, F, degenerate)

  call to_conservative(uL)
  call to_conservative(uR)
  if (degenerate) return

  do idir = 1, 3
     if (idir /= flux_dim) F(iw_e) = F(iw_e) - b0(idir)*F(iw_mag(idir))
     F(iw_mom(idir)) = F(iw_mom(idir)) + b0(flux_dim)*b0(idir)
  end do
  F(iw_mom(flux_dim)) = F(iw_mom(flux_dim)) - 0.5_dp*(b0(1)**2 + b0(2)**2 + b0(3)**2)#{if defined('EQUISPLIT')}# - uL(p0_)#{endif}#

end subroutine hllc_flux_b0
#:endif
#:enddef


#:def estimate_speeds_hlld()
!> Outer signal speeds for HLLD: the same Davis (1988) fast-magnetosonic bounds
!> HLL uses, as upstream MPI-AMRVAC does.
subroutine estimate_speeds_hlld(uL, uR, xC, flux_dim, sL, sR)
  ${GPU_ROUTINE_SEQ()}$
  real(dp), intent(in)  :: uL(nw_phys), uR(nw_phys)
  real(dp), intent(in)  :: xC(ndim)
  integer,  intent(in)  :: flux_dim
  real(dp), intent(out) :: sL, sR

  call estimate_speeds_minmax(uL, uR, xC, flux_dim, sL, sR)

end subroutine estimate_speeds_hlld
#:enddef


#:def hlld_flux()
!> HLLD flux for ideal MHD after Miyoshi T. & Kusano K., JCP 208 (2005) 315,
!> the five-wave solver upstream MPI-AMRVAC has as get_Riemann_flux_hlld.
!> The fan sL < sL* < sM < sR* < sR is resolved into the four states
!> U*L, U**L, U**R, U*R; total pressure, normal velocity sM and normal field
!> are constant across it.
!> The normal field is that of the HLL average state, bx = B_n of U_hll
!> (Li 2005 Eq. 33), as upstream and as hllc_flux; on the face states of
!> modify_face_states it is the face's B_n. Every slot without a
!> star-state formula of its own (psi, B_n, the HYPERTC heat fluxes) takes
!> U* = U** = U_hll, which makes its flux exactly the HLL flux; for B_n and
!> psi, equal on both sides after modify_face_states, that is their exact
!> flux, as under 'hll' and 'hllc'. Unlike upstream, the pole of Eqs. 44-47 (sK meeting the
!> star Alfven speed) is regularised, see hlld_star_state.
!> uL/uR are primitive on entry and conservative on exit. degenerate is set
!> when sR - sL vanishes, and F is then left for the caller to replace with
!> its LLF fallback.
subroutine hlld_flux(uL, uR, flux_l, flux_r, sL, sR, flux_dim, F, degenerate)
  ${GPU_ROUTINE_SEQ()}$
  real(dp), intent(inout) :: uL(nw_phys), uR(nw_phys)
  real(dp), intent(in)    :: flux_l(nw_flux), flux_r(nw_flux)
  real(dp), intent(in)    :: sL, sR
  integer,  intent(in)    :: flux_dim
  real(dp), intent(out)   :: F(nw_flux)
  logical,  intent(out)   :: degenerate

  real(dp) :: whll(nw_flux), usL(nw_flux), usR(nw_flux), uss(nw_flux)
  real(dp) :: unL, unR, ptL, ptR, ds, suL, suR, sM, pt_star, bx, sK2
  real(dp), parameter :: eps = 1e-14_dp

  degenerate = .false.

  ! normal velocities and total pressures, cached before uL/uR are
  ! overwritten to conservative
  unL = uL(iw_mom(flux_dim))
  unR = uR(iw_mom(flux_dim))
  ptL = uL(iw_e) + 0.5_dp*(uL(iw_mag(1))**2 + uL(iw_mag(2))**2 + uL(iw_mag(3))**2)
  ptR = uR(iw_e) + 0.5_dp*(uR(iw_mag(1))**2 + uR(iw_mag(2))**2 + uR(iw_mag(3))**2)

  call to_conservative(uL)
  call to_conservative(uR)

  if (0._dp .le. sL) then
    F = flux_l
    return
  elseif (0._dp .ge. sR) then
    F = flux_r
    return
  end if

  ds = sR - sL
  if (ds <= eps*(abs(sL) + abs(sR))) then
    degenerate = .true.
    F = 0._dp
    return
  end if

  whll = (sR*uR(1:nw_flux) - sL*uL(1:nw_flux) + flux_l - flux_r) / ds
  bx   = whll(iw_mag(flux_dim))

  ! contact speed (Eq. 38) and star total pressure (Eq. 41). suR > 0 > suL,
  ! since sL < unL and sR > unR, so the denominator cannot vanish.
  suL = uL(iw_rho)*(sL - unL)
  suR = uR(iw_rho)*(sR - unR)
  sM  = (suR*unR - suL*unL - ptR + ptL) / (suR - suL)

  if (sM <= sL .or. sM >= sR) then
    ! contact speed outside the fan: fall back to the HLL flux
    F = (sR*flux_l - sL*flux_r + sL*sR*(uR(1:nw_flux) - uL(1:nw_flux))) / ds
    return
  end if

  pt_star = (suR*ptL - suL*ptR + suL*suR*(unR - unL)) / (suR - suL)

  ! both star states are needed for either double-star state
  call hlld_star_state(uL, flux_l, sL, unL, sM, pt_star, bx, whll, flux_dim, usL)
  call hlld_star_state(uR, flux_r, sR, unR, sM, pt_star, bx, whll, flux_dim, usR)

  ! Alfven waves (Eq. 51); with bx = 0 they merge with the contact and the
  ! double-star regions have no width
  if (sM >= 0._dp) then
    sK2 = sM - abs(bx)/sqrt(usL(iw_rho))
    if (sK2 <= 0._dp) then
      call hlld_double_star_state(usL, usR, -1._dp, bx, flux_dim, uss)
      F = flux_l + sK2*uss - (sK2 - sL)*usL - sL*uL(1:nw_flux)
    else
      F = flux_l + sL*(usL - uL(1:nw_flux))
    end if
  else
    sK2 = sM + abs(bx)/sqrt(usR(iw_rho))
    if (sK2 >= 0._dp) then
      call hlld_double_star_state(usL, usR, 1._dp, bx, flux_dim, uss)
      F = flux_r + sK2*uss - (sK2 - sR)*usR - sR*uR(1:nw_flux)
    else
      F = flux_r + sR*(usR - uR(1:nw_flux))
    end if
  end if

end subroutine hlld_flux

!> Star state U*_K between the fast wave sK and the Alfven wave sK*,
!> Miyoshi & Kusano (2005) Eqs. 43-48. uK is conservative, fK its flux, unK
!> its normal velocity. The energy follows from the Rankine-Hugoniot condition
!> across sK with the flux actually used, which is Eq. 48 for ideal MHD and
!> stays consistent where the energy flux has further terms (HYPERTC).
subroutine hlld_star_state(uK, fK, sK, unK, sM, pt_star, bx, whll, flux_dim, ustar)
  ${GPU_ROUTINE_SEQ()}$
  real(dp), intent(in)  :: uK(nw_phys), fK(nw_flux)
  real(dp), intent(in)  :: sK, unK, sM, pt_star, bx
  real(dp), intent(in)  :: whll(nw_flux)
  integer,  intent(in)  :: flux_dim
  real(dp), intent(out) :: ustar(nw_flux)

  real(dp) :: rho_fac, rho_star, den, inv_den, fac_v, fac_b, vt, bt, vdotb_star
  real(dp), parameter :: eps_den = 1e-2_dp   ! see the star-state comment below
  integer  :: idir

  ! psi, B_n (= bx) and any heat flux slots: the HLL state
  ustar = whll

  rho_fac  = (sK - unK) / (sK - sM)
  rho_star = uK(iw_rho) * rho_fac
  ustar(iw_rho) = rho_star
#:if defined('N_TRACER')
  #:for i in range(1, N_TRACER_+1)
  ustar(tracer(${i}$)) = uK(tracer(${i}$)) * rho_fac
  #:endfor
#:endif

  ! tangential velocity and field (Eqs. 44-47):
  !   v*_t = v_t - fac_v*B_t,   B*_t = fac_b*B_t,
  !   fac_v = bx (sM - unK)/den,  fac_b = 1 + rho (sK - unK)(sM - unK)/den,
  !   den   = rho (sK - unK)(sK - sM) - bx^2 = rho* [(sK - sM)^2 - (sK* - sM)^2],
  ! so den has a pole where the outer speed estimate meets the star Alfven
  ! speed sK*. That is not only Miyoshi & Kusano's degenerate case (B_t = 0,
  ! where the limit fac_v = 0, fac_b = 1 is exact): with the Davis bounds it
  ! also happens at B_t /= 0, e.g. in Orszag-Tang, where |fac_v*B_t| reached
  ! 10-90 against |v| ~ 1 and mirrored faces amplified their round-off
  ! differences by bx^2/|den| ~ 1e5, breaking the point symmetry. 1/den is
  ! therefore regularised as den/(den^2 + eps^2), eps = eps_den*|pt*|: exact
  ! to O(eps^2/den^2) away from the pole, and going continuously to the
  ! degenerate limit at it. A hard switch at |den| = eps instead jumps by
  ! O(fac_v*B_t) there, so mirrored faces can still land on opposite sides.
  ! Of eps_den = 1e-4, 1e-3 and 1e-2, only 1e-2 held Orszag-Tang (256^2,
  ! koren, to t = 1) point-symmetric to round-off; the other two still lost
  ! it from t = 0.93, 1e-3 more weakly. Against 1e-4, 1e-2 moved the density
  ! by 2e-5 in L1, where hlld and hllc differ by 6e-2.
  den     = uK(iw_rho)*(sK - unK)*(sK - sM) - bx**2
  inv_den = den / max(den**2 + (eps_den*pt_star)**2, tiny(1._dp))
  fac_v   = bx*(sM - unK)*inv_den
  fac_b   = 1._dp + uK(iw_rho)*(sK - unK)*(sM - unK)*inv_den

  vdotb_star = sM*bx
  do idir = 1, 3
     if (idir == flux_dim) then
        ustar(iw_mom(idir)) = rho_star*sM
     else
        vt = uK(iw_mom(idir))/uK(iw_rho) - fac_v*uK(iw_mag(idir))
        bt = fac_b*uK(iw_mag(idir))
        ustar(iw_mom(idir)) = rho_star*vt
        ustar(iw_mag(idir)) = bt
        vdotb_star = vdotb_star + vt*bt
     end if
  end do

  ustar(iw_e) = (sK*uK(iw_e) - fK(iw_e) + pt_star*sM - bx*vdotb_star) / (sK - sM)

end subroutine hlld_star_state

!> Double-star state U**_K between the Alfven wave sK* and the contact,
!> Miyoshi & Kusano (2005) Eqs. 59-63, from both star states. side is -1 for
!> K = L and +1 for K = R. Density, normal velocity and everything without a
!> formula of its own are those of U*_K.
subroutine hlld_double_star_state(usL, usR, side, bx, flux_dim, uss)
  ${GPU_ROUTINE_SEQ()}$
  real(dp), intent(in)  :: usL(nw_flux), usR(nw_flux)
  real(dp), intent(in)  :: side, bx
  integer,  intent(in)  :: flux_dim
  real(dp), intent(out) :: uss(nw_flux)

  real(dp) :: sqL, sqR, inv_sq, sgn, sqK, vL, vR, vt, bt, vdotb_s, vdotb_ss
  integer  :: idir

  sqL    = sqrt(usL(iw_rho))
  sqR    = sqrt(usR(iw_rho))
  inv_sq = 1._dp / (sqL + sqR)
  sgn    = sign(1._dp, bx)

  if (side < 0._dp) then
     uss = usL
     sqK = sqL
  else
     uss = usR
     sqK = sqR
  end if

  ! v*_K . B*_K and v** . B**; the normal components are common to both
  vdotb_s  = 0._dp
  vdotb_ss = 0._dp
  do idir = 1, 3
     vdotb_s = vdotb_s + uss(iw_mom(idir))*uss(iw_mag(idir))/uss(iw_rho)
     if (idir == flux_dim) then
        vdotb_ss = vdotb_ss + uss(iw_mom(idir))*uss(iw_mag(idir))/uss(iw_rho)
     else
        vL = usL(iw_mom(idir))/usL(iw_rho)
        vR = usR(iw_mom(idir))/usR(iw_rho)
        vt = (sqL*vL + sqR*vR + (usR(iw_mag(idir)) - usL(iw_mag(idir)))*sgn) * inv_sq
        bt = (sqL*usR(iw_mag(idir)) + sqR*usL(iw_mag(idir)) &
             + sqL*sqR*(vR - vL)*sgn) * inv_sq
        uss(iw_mom(idir)) = uss(iw_rho)*vt
        uss(iw_mag(idir)) = bt
        vdotb_ss = vdotb_ss + vt*bt
     end if
  end do

  uss(iw_e) = uss(iw_e) + side*sqK*(vdotb_s - vdotb_ss)*sgn

end subroutine hlld_double_star_state

#:if defined('B0SPLIT')
!> hlld_flux for the split system: the Riemann problem is solved for the total
!> field B0 + B1, then the flux is put in the split form of get_flux, exact
!> because B0 is the same on both sides of the face:
!> F(e1) = F(e) - B0_t.F(B_t), F(m_i) = F_tot(m_i) + B0_n B0_i - delta_in B0^2/2.
!> uL/uR are primitive (B1) on entry and conservative (B1, e1) on exit.
subroutine hlld_flux_b0(uL, uR, xC, sL, sR, flux_dim, F, degenerate)
  use mod_global_parameters, only: cmax_global
  ${GPU_ROUTINE_SEQ()}$
  real(dp), intent(inout) :: uL(nw_phys), uR(nw_phys)
  real(dp), intent(in)    :: xC(ndim)
  real(dp), intent(in)    :: sL, sR
  integer,  intent(in)    :: flux_dim
  real(dp), intent(out)   :: F(nw_flux)
  logical,  intent(out)   :: degenerate

  real(dp) :: utL(nw_phys), utR(nw_phys), ftl(nw_flux), ftr(nw_flux)
  real(dp) :: b0(3)
  integer  :: idir

  b0(1:3) = uL(b0_:b0_+2)
  utL = uL
  utR = uR
  utL(iw_mag(1:3)) = utL(iw_mag(1:3)) + b0(1:3)
  utR(iw_mag(1:3)) = utR(iw_mag(1:3)) + b0(1:3)
  utL(b0_:b0_+2) = 0._dp
  utR(b0_:b0_+2) = 0._dp
#:if defined('EQUISPLIT')
  call add_equilibrium(utL)
  call add_equilibrium(utR)
  utL(rho0_:p0_) = 0._dp
  utR(rho0_:p0_) = 0._dp
#:endif
  call get_flux(utL, xC, flux_dim, ftl)
  call get_flux(utR, xC, flux_dim, ftr)
  ! psi cleans B1
  ftl(psi_) = cmax_global**2*uL(iw_mag(flux_dim))
  ftr(psi_) = cmax_global**2*uR(iw_mag(flux_dim))

  call hlld_flux(utL, utR, ftl, ftr, sL, sR, flux_dim, F, degenerate)

  call to_conservative(uL)
  call to_conservative(uR)
  if (degenerate) return

  do idir = 1, 3
     if (idir /= flux_dim) F(iw_e) = F(iw_e) - b0(idir)*F(iw_mag(idir))
     F(iw_mom(idir)) = F(iw_mom(idir)) + b0(flux_dim)*b0(idir)
  end do
  F(iw_mom(flux_dim)) = F(iw_mom(flux_dim)) - 0.5_dp*(b0(1)**2 + b0(2)**2 + b0(3)**2)#{if defined('EQUISPLIT')}# - uL(p0_)#{endif}#

end subroutine hlld_flux_b0
#:endif
#:enddef


#:endif
