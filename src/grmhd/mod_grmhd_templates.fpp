#:mute
#:include "../mod_gpu_directives.fpp"
#:endmute

#:if PHYS == 'grmhd'

#:if defined('N_TRACER')
#:set N_TRACER_ = N_TRACER
#:else
#:set N_TRACER_ = 0
#:endif


#:def phys_vars()

  integer, parameter :: dp = kind(0.0d0)
  integer, parameter, public              :: nw_phys=2+2*ndim+3 +${N_TRACER_}$
  integer, parameter, public              :: nw_flux=2+2*ndim+1 +${N_TRACER_}$
  
  !> Whether synge eos is used
  logical, public                         :: grmhd_eos = .false.
  ${GPU_DECLARE_COPYIN('grmhd_eos')}$

  !> Number of leading variables the MUSCL reconstruction limits (1:nw_recon).
  !> Slots nw_recon+1:nw_phys are left to fix_prim_state, which must rebuild
  !> them before the Riemann solver reads the face state.
  integer, parameter, public              :: nw_recon=nw_flux

  !> Index of the density (in the w array) as primitive or conserved
  integer, public                         :: rho_
  integer, public                         :: d_
  ${GPU_DECLARE_CREATE('rho_,d_')}$

  !> Indices of the momentum density
  integer, allocatable, public            :: mom(:)
  ${GPU_DECLARE_CREATE('mom')}$

  #:if defined('N_TRACER')
  !> Indices of the tracers
  integer, public                :: tracer(${N_TRACER_}$)
  ${GPU_DECLARE_CREATE('tracer')}$
  #:endif 

  !> Indices of the magnetic field
  integer, allocatable, public            :: mag(:)
  ${GPU_DECLARE_CREATE('mag')}$


  !> Index of the energy density
  integer, public                         :: tau_
  ${GPU_DECLARE_CREATE('tau_')}$

  !> Index of the gas pressure should equal tau_
  integer, public                         :: p_
  ${GPU_DECLARE_CREATE('p_')}$


  !> Index of the auxiliary variable mu (1/(lfac*h))
  integer, public            :: mu_
  ${GPU_DECLARE_CREATE('mu_')}$

  !> Index of the Lorentz factor
  integer, public     :: lfac_
  ${GPU_DECLARE_CREATE('lfac_')}$

  !> Index of GLM psi
  integer, public :: psi_
  ${GPU_DECLARE_CREATE('psi_')}$

  !> GLM-MHD parameter: ratio of the diffusive and advective time scales for div b
  !> taking values within [0, 1]
  double precision, public                :: grmhd_glm_alpha = 0.5d0
  ${GPU_DECLARE_COPYIN('grmhd_glm_alpha')}$


  !> Number of tracer species
  integer, public                         :: grmhd_n_tracer = 0
  ${GPU_DECLARE_COPYIN('grmhd_n_tracer')}$

  !> The adiabatic index
  double precision, public                :: grmhd_gamma = 5.d0/3.0d0
  ${GPU_DECLARE_COPYIN('grmhd_gamma')}$

  !> Helium abundance over Hydrogen
  double precision, public  :: He_abundance=0.1d0
  ${GPU_DECLARE_COPYIN('He_abundance')}$

  !> Whether particles module is added
  logical, public                         :: grmhd_particles = .false.
  ${GPU_DECLARE_COPYIN('grmhd_particles')}$

  !> switch for source user
  logical, public                         :: grmhd_source_usr = .false.
  ${GPU_DECLARE_COPYIN('grmhd_source_usr')}$

  !> Smallest gas pressure allowed: the floor fix_prim_state applies to a
  !> reconstructed face state. Zero, the default, leaves it unfloored.
  double precision, public                :: grmhd_small_pressure = 0.0d0
  !> Smallest rest-mass density allowed
  double precision, public                :: grmhd_small_density  = 1e-14_dp
  ${GPU_DECLARE_COPYIN('grmhd_small_pressure,grmhd_small_density')}$



#:enddef


#:def read_params()
    !> Read this module's parameters from a file
  subroutine read_params(files)
    use mod_global_parameters
    character(len=*), intent(in) :: files(:)
    integer                      :: n

    namelist /grmhd_list/ grmhd_eos,grmhd_gamma, &
      He_abundance, grmhd_source_usr, &
      grmhd_small_pressure, grmhd_small_density, grmhd_glm_alpha, grmhd_n_tracer

    do n = 1, size(files)
       open(unitpar, file=trim(files(n)), status="old")
       read(unitpar, grmhd_list, end=111)
111    close(unitpar)
    end do

    if (grmhd_small_pressure < 0.0d0) call mpistop(&
       "grmhd_small_pressure should be positive.")
    if (grmhd_small_density < 0.0d0) call mpistop(&
       "grmhd_small_density should be positive.")



    ${GPU_UPDATE_DEVICE('grmhd_eos, grmhd_gamma, He_abundance, grmhd_source_usr, grmhd_glm_alpha, grmhd_n_tracer')}$
    ${GPU_UPDATE_DEVICE('grmhd_small_pressure, grmhd_small_density')}$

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
    double precision :: mp,kB

    !> here no SI_UNIT used by default, to be implemented
    mp = mp_cgs
    kB = kB_cgs
    unit_velocity=const_c

    ! we assume user sets: unit_numberdensity, unit_length, He_abundance
    ! then together with light speed c, all units fixed
    unit_density=(1.0d0+4.0d0*He_abundance)*mp*unit_numberdensity
    unit_pressure=unit_density*unit_velocity**2
    unit_temperature=unit_pressure/((2.0d0+3.0d0*He_abundance)*unit_numberdensity*kB)
    unit_time=unit_length/unit_velocity
    unit_mass=unit_density*unit_length**3

    ${GPU_UPDATE_DEVICE('unit_density, unit_numberdensity, unit_temperature, unit_pressure, unit_velocity, unit_length, unit_time, unit_mass')}$
  end subroutine phys_units
#:enddef


#:def phys_init()
    !> Initialize the module
  subroutine phys_init()
    use mod_metric
    use mod_global_parameters
    integer      :: idir

    call read_params(par_files)
    call phys_units()

    call init_metric()

    phys_energy  = .true.
    phys_total_energy  = .true.
    phys_gamma = grmhd_gamma

    phys_write_info => grmhd_write_info

    phys_internal_e=.false.
    phys_partial_ionization=.false.
    need_global_cmax=.true.

    ! Whether diagonal ghost cells are required for the physics
    phys_req_diagonal = .false.

 ${GPU_UPDATE_DEVICE('physics_type, phys_energy, phys_total_energy, phys_internal_e, phys_gamma, phys_partial_ionization,need_global_cmax,phys_req_diagonal')}$

    use_particles = grmhd_particles

    ! Determine flux variables
    rho_ = var_set_rho()
    d_=rho_
    ${GPU_UPDATE_DEVICE('rho_,d_')}$

    allocate(mom(ndir))
    mom(:) = var_set_momentum(ndir)
    ! the primitive momentum slots hold the four-velocity u^i = lfac v^i
    ! (see to_primitive/to_conservative), not v^i
    do idir = 1, ndir
      write(prim_wnames(mom(idir)),"(A1,I1)") "u", idir
    end do
    ${GPU_UPDATE_DEVICE('mom')}$

    ! Set index of energy variable
    tau_ = var_set_energy()
    p_ = tau_
    ${GPU_UPDATE_DEVICE('tau_,p_')}$

    ! set b field indices
    allocate(mag(ndir))
    mag(:) = var_set_bfield(ndir)
    ${GPU_UPDATE_DEVICE('mag')}$

    psi_ = var_set_fluxvar('psi', 'psi', need_bc=.false.)
    ${GPU_UPDATE_DEVICE('psi_')}$

    !> GLM MHD uses split source addition in psi:
    any_source_split = .true.
    ${GPU_UPDATE_DEVICE('any_source_split')}$

     ! Register tracer fields
    #:if defined('N_TRACER')
    #:for i in range(1, N_TRACER_+1)
        tracer(${i}$) = var_set_fluxvar("trc", "trp", ${i}$, need_bc=.false.)
    #:endfor
    ${GPU_UPDATE_DEVICE('tracer')}$
    #:endif


    ! Set index for auxiliary variables
    ! MUST be after the possible tracers (which have fluxes)
    mu_  = var_set_auxvar('mu','mu')
    lfac_= var_set_auxvar('lfac','lfac')

    if (nwflux > nw_recon .or. mu_ <= nw_recon .or. lfac_ <= nw_recon) &
      call mpistop("grmhd phys_init: flux variables must occupy 1:nw_recon "//&
      "and the auxiliaries mu, lfac come after them")

    ${GPU_UPDATE_DEVICE('mu_,lfac_')}$




    ! set number of variables which need update ghostcells
    nwgc=nwflux+nwaux
    ${GPU_UPDATE_DEVICE('nwgc')}$




    ! Define custom flux types:
    if (.not. allocated(flux_type)) then
       allocate(flux_type(ndir, nw_flux))
       flux_type = flux_default
    else if (any(shape(flux_type) /= [ndir, nw_flux])) then
       call mpistop("phys_check error: flux_type has wrong shape")
    end if

    ! BnormLF fix:
    flux_type(:,psi_)=flux_tvdlf
    do idir=1,ndir
       flux_type(idir,mag(idir))=flux_tvdlf
    end do
    ${GPU_UPDATE_DEVICE('flux_type')}$

    nvector      = 2 ! No. vector vars
    allocate(iw_vector(nvector))
    iw_vector(1) = mom(1) - 1
    iw_vector(2) = mag(1) - 1
    ${GPU_UPDATE_DEVICE('nvector, iw_vector')}$

! use cycle, needs to be dealt with:
!    ! Initialize particles module
!    if (grmhd_particles) then
!       call particles_init()
!       phys_req_diagonal = .true.
!    end if

  end subroutine phys_init
#:enddef

#:def phys_get_dt()
  subroutine phys_get_dt(w, x, dx, dtnew)
  ${GPU_ROUTINE_SEQ()}$
    real(dp), intent(in)   :: w(nw_phys), x(1:ndim), dx(1:ndim)
    real(dp), intent(out)  :: dtnew

    dtnew = huge(1.0d0)
    
#:if defined('SOURCE_USR')
    ! TODO: user-set time step limit, also in other physics modules!!!
#:endif    

  end subroutine phys_get_dt
#:enddef 

#:def get_aux()
  !> The auxiliary variables of a conserved state, together with the pieces
  !> of the con2prim solution that to_primitive needs on top of them.
  !>
  !> This is the single definition of mu and lfac: to_primitive and set_aux
  !> both call it, so the two cannot drift apart. mu comes out of the root
  !> solve; lfac out of the velocity it implies, after that velocity has been
  !> limited to the bound v0 set by the conserved state.
  subroutine get_aux(u, mu, lfac, x, v_sqr, vel)
    use grmhd_con2prim
    use mod_metric
    ${GPU_ROUTINE_SEQ()}$
    real(dp), intent(in)  :: u(nw_phys)
    real(dp)              :: xC(3)
    real(dp), intent(out) :: mu, lfac, x, v_sqr
    real(dp), intent(out) :: vel(3)
    real(dp)              :: d, tau
    real(dp)              :: s_sqr, b_sqr, s_dot_b, v0_sqr, v_rescale
    real(dp), dimension(3):: s_u, s_d, b_u
    integer               :: i

    xC=[0.0d0, 0.0d0, 0.0d0]

    s_dot_b = 0.0d0

    do i=1, 3
      b_u(i) = u(iw_mag(i))

      s_d(i) = u(iw_mom(i))

      s_dot_b = s_dot_b + s_d(i)*b_u(i)
    end do

    call raise3_point(xC, s_d, s_u)

    call square3u(xC, b_u, b_sqr)

    s_sqr = s_u(1)*s_d(1) + s_u(2)*s_d(2) + s_u(3)*s_d(3) 

    d=u(iw_rho)

    tau=u(iw_e)

    mu=u(mu_)

    call con2prim(mu, d, tau, s_sqr, b_sqr, s_dot_b)

    x=1/(1 + mu*b_sqr/d) !(26)

    do i=1,3
      vel(i)= mu*x *(s_u(i)/d + mu*s_dot_b*b_u(i)/d**2)
    end do

    call square3u(xC, vel, v_sqr)

    v0_sqr= s_sqr/(h0**2*d**2 + s_sqr)

    if (v_sqr>v0_sqr) then
      v_rescale= sqrt(v0_sqr/v_sqr)

      vel(1) = vel(1)*v_rescale

      vel(2) = vel(2)*v_rescale

      vel(3) = vel(3)*v_rescale

      v_sqr = v0_sqr
    end if

    lfac = 1/sqrt(1-v_sqr)

  end subroutine get_aux
#:enddef

#:def set_aux()
  !> Overwrite the auxiliary slots (mu, lfac) of a conserved state with the
  !> values consistent with its other components. Nothing else in u changes.
  subroutine set_aux(u)
    ${GPU_ROUTINE_SEQ()}$
    real(dp), intent(inout) :: u(nw_phys)
    real(dp) :: mu, lfac, x, v_sqr, vel(3)

    call get_aux(u, mu, lfac, x, v_sqr, vel)

    u(lfac_) = lfac

    u(mu_) = mu

  end subroutine set_aux
#:enddef

#:def to_primitive()
  subroutine to_primitive(u)
    use grmhd_con2prim, only: ideal_eos, synge_eos
    use mod_metric
    ${GPU_ROUTINE_SEQ()}$
    real(dp), intent(inout) :: u(nw_phys)
    real(dp)                :: xC(3)
    real(dp)                :: d, x, tau, lfac
    real(dp)                :: mu
    real(dp)                :: vel(3)
    real(dp)                :: s_sqr, r_bar_sqr, q_bar, b_sqr, s_dot_b, eps, v_sqr
    real(dp), dimension(3)  :: s_u, s_d, b_u
    integer                 :: i 

    xC=[0.0d0, 0.0d0, 0.0d0]

    call get_aux(u, mu, lfac, x, v_sqr, vel)

    s_dot_b = 0.0d0

    do i=1, 3
      b_u(i) = u(iw_mag(i))

      s_d(i) = u(iw_mom(i))

      s_dot_b = s_dot_b + s_d(i)*b_u(i)
    end do

    call raise3_point(xC, s_d, s_u)

    call square3u(xC, b_u, b_sqr)

    s_sqr = s_u(1)*s_d(1) + s_u(2)*s_d(2) + s_u(3)*s_d(3) 

    d=u(iw_rho)

    tau=u(iw_e)

    r_bar_sqr = s_sqr*x**2/d**2 + mu * x * (1+x) * s_dot_b**2/d**3 !(38)

    q_bar =  tau/d - 0.5_dp*b_sqr/d - 0.5_dp* mu**2 * x**2 * (s_sqr*b_sqr/d**3-s_dot_b**2/d**3) !(39)


    eps = lfac*(q_bar - mu*r_bar_sqr) + v_sqr*lfac**2/(1 + lfac) !(42)

    if (eps<0) then
      eps=0
    end if


    u(iw_rho) = d/lfac  
    

    if (grmhd_eos) then
      u(iw_e) = synge_eos(u(iw_rho), eps)
    else
      u(iw_e) = ideal_eos(u(iw_rho), eps)
    end if 

    u(iw_mom(1)) = vel(1)*lfac

    u(iw_mom(2)) = vel(2)*lfac

    u(iw_mom(3)) = vel(3)*lfac

    u(lfac_) = lfac

    u(mu_) = mu
    
  end subroutine to_primitive
#:enddef


#:def to_conservative()
  subroutine to_conservative(u)
    use mod_metric
    ${GPU_ROUTINE_SEQ()}$
    real(dp), intent(inout) :: u(nw_phys)
    real(dp)                :: xC(3)

    real(dp)    ::  v_sqr, b_sqr, v_dot_b, v4_sqr

    real(dp)    :: E_th, E, h, p, rho
    real(dp), dimension(3)   :: v_u, v_d, b_u, b_d, v4_u, v4_d
    integer                  :: i

    xC = [0.0d0, 0.0d0, 0.0d0]

    
    do i=1, 3
      v4_u(i) = u(iw_mom(i))

      b_u(i) = u(iw_mag(i))
    end do

    call lower3_point(xC, v4_u, v4_d)

    v4_sqr = v4_u(1)*v4_d(1) + v4_u(2)*v4_d(2) + v4_u(3)*v4_d(3)

    u(lfac_) = sqrt(1 + v4_sqr)

    call lower3_point(xC, b_u, b_d)

    v_d = v4_d/u(lfac_)

    v_u = v4_u/u(lfac_)

    v_sqr = v4_sqr/u(lfac_)**2

    b_sqr = 0.0d0

    v_dot_b = 0.0d0

    do i=1,3
      b_sqr = b_sqr + b_u(i)*b_d(i)

      v_dot_b = v_dot_b + v_u(i)*b_d(i)
    end do
    

    if (grmhd_eos) then 
      p = u(iw_e)
      rho = u(iw_rho)
      E = p/rho/(grmhd_gamma-1)+sqrt((p/rho/(grmhd_gamma-1))**2+1)
      h = 0.5_dp*((grmhd_gamma+1)*E - (grmhd_gamma-1)/E)
  
      u(mu_) = 1/u(lfac_)/h
    else
      u(mu_) = 1/u(lfac_)/(1 + grmhd_gamma / (grmhd_gamma-1) / u(iw_rho) * u(iw_e))
    end if


    u(iw_rho)= u(iw_rho)*u(lfac_)

    do i=1,3
      u(iw_mom(i)) = (u(iw_rho)/u(mu_) + b_sqr)*v_d(i) - v_dot_b*b_d(i)
    end do

    u(iw_e) = u(iw_rho)*(1 / u(mu_) - 1) - u(iw_e) + 0.5_dp*b_sqr * (1 + v_sqr)&
              - 0.5_dp*v_dot_b**2

  
  end subroutine to_conservative
#:enddef

!input primitive
#:def get_flux()
  subroutine get_flux(u, xC, flux_dim, flux)
    use mod_global_parameters, only: cmax_global
    use mod_metric
    ${GPU_ROUTINE_SEQ()}$
    real(dp), intent(in)  :: u(nw_phys)
    real(dp), intent(in)  :: xC(1:ndim)
    integer, intent(in)   :: flux_dim
    real(dp), intent(out) :: flux(nw_flux)

    real(dp), dimension(3) :: v_u, v_d, tr_v, b_u, b_d
    real(dp) ::  s_d, s_u
    real(dp) :: v_sqr, b_sqr, v_dot_b
    real(dp) :: alpha, beta(3)
    integer  :: i
    real(dp) :: rho, mu, lfac, tau, p, small_b_sqr
    real(dp) :: sqrtgamma

    
    rho = u(iw_rho)
    
    mu = u(mu_)

    lfac = u(lfac_)

    p = u(iw_e)


    call get_alpha(xC, alpha)

    do i=1, 3
      call get_beta(i, xC, beta(i))

      v_u(i) = u(iw_mom(i)) / u(lfac_)

      b_u(i) = u(iw_mag(i))

      tr_v(i) = alpha*v_u(i) - beta(i)
    end do

    call lower3_point(xC, v_u, v_d)

    call lower3_point(xC, b_u, b_d)

    v_dot_b = 0.0d0

    b_sqr = 0.0d0

    v_sqr = 0.0d0

    do i=1, 3
      v_dot_b = v_dot_b + v_u(i)*b_d(i)

      b_sqr = b_sqr + b_u(i)*b_d(i)

      v_sqr = v_sqr + v_u(i)*v_d(i)
    end do


    ! density flux
    flux(iw_rho) = rho * lfac * tr_v(flux_dim)

    tau = rho * lfac / mu - p + 0.5d0*(b_sqr*(1 + v_sqr) - v_dot_b**2) - rho * lfac

    ! energy flux
    flux(iw_e) = tau * tr_v(flux_dim) + alpha * (p + 0.5d0*(b_sqr/lfac**2 + v_dot_b**2))*v_u(flux_dim) - alpha * v_dot_b * b_u(flux_dim)

    
    small_b_sqr = b_sqr/lfac**2 + v_dot_b**2

    s_u = (rho / mu * lfac + b_sqr) * v_u(flux_dim) - v_dot_b * b_u(flux_dim)

    do i=1, 3

      s_d = (rho / mu * lfac + b_sqr) * v_d(i) - v_dot_b * b_d(i)
      ! momentum flux alpha W^d_i - beta^d S_i without the pressure term
      ! (added below), with W^d_i = S_i v^d - B^d B_i/lfac^2 - (v.B) B^d v_i
      ! and S_i v^d - (v.B) B^d v_i = S^d v_i - (v.B) v^d B_i
      flux(iw_mom(i)) = alpha*(s_u*v_d(i) - b_u(flux_dim)*b_d(i)/lfac**2 &
         - v_dot_b*v_u(flux_dim)*b_d(i)) - s_d*beta(flux_dim)

      ! magnetic flux V^d B^i - V^i B^d, with the transport velocity
      ! V^i = alpha v^i - beta^i (zero for i = flux_dim)
      flux(iw_mag(i)) = (alpha*v_u(flux_dim) - beta(flux_dim))*b_u(i) &
         - (alpha*v_u(i) - beta(i))*b_u(flux_dim) - b_u(flux_dim)*beta(i)

    end do

    flux(iw_mom(flux_dim)) = flux(iw_mom(flux_dim)) + alpha*(p + 0.5_dp*(small_b_sqr))

    flux(psi_) = alpha*b_u(flux_dim) - beta(flux_dim)*u(psi_)

    #:if defined('N_TRACER')
    #:for i in range(1, N_TRACER_+1)
      flux(tracer(${i}$)) = u(tracer(${i}$)) * tr_v(flux_dim)
    #:endfor
    #:endif

    call get_sqrtgamma(xC, sqrtgamma)

    flux = flux*sqrtgamma

    end subroutine get_flux

  #:enddef


#:def get_cmax()
!> Slowest and fastest characteristic speeds lambda_-, lambda_+ (coordinate
!> speeds) of the primitive state u in direction flux_dim (paper Eqs. 69-72):
!> lambda = alpha lambda' - beta^d, where the special-relativistic lambda' is
!> limited by the light cone, |lambda'| <= sqrt(gamma^dd), before the gauge
!> is applied.
subroutine get_cminmax(u, x, flux_dim, cmin, cmax)
  use mod_metric
  ${GPU_ROUTINE_SEQ()}$
  real(dp), intent(in)  :: u(nw_phys)
  real(dp), intent(in)  :: x(1:ndim)
  integer, intent(in)   :: flux_dim
  real(dp), intent(out) :: cmin, cmax

  real(dp) :: rhoh, b_sqr, c_s_sqr, small_b_sqr, v_dot_b, v_a_sqr, v_sqr
  real(dp) :: theta, h
  real(dp) :: cms_sqr
  real(dp) :: A, B, root, c_light
  real(dp) :: v_u(3), v_d(3), b_u(3)
  real(dp) :: alpha, beta, gamma_inv
  integer  :: i

  rhoh = u(iw_rho) /u(mu_) /u(lfac_)

  if (.not. grmhd_eos) then
    c_s_sqr = grmhd_gamma*u(iw_e)/rhoh
  else 
    h = 1/(u(mu_)*u(lfac_))
    theta = u(iw_e)/u(iw_rho)
    c_s_sqr = theta*(5*h - 8*theta)/3*h/(h - theta)
  end if

  do i=1, 3
    b_u(i)=u(iw_mag(i))

    v_u(i)=u(iw_mom(i))/u(lfac_)
  end do

  call square3u(x, b_u, b_sqr)

  call lower3_point(x, v_u, v_d)

  v_dot_b = b_u(1)*v_d(1) + b_u(2)*v_d(2) + b_u(3)*v_d(3)

  v_sqr = v_u(1)*v_d(1) + v_u(2)*v_d(2) + v_u(3)*v_d(3)

  small_b_sqr = b_sqr/u(lfac_)**2 + v_dot_b**2

  v_a_sqr = small_b_sqr/(small_b_sqr + rhoh)

  cms_sqr = v_a_sqr + c_s_sqr - v_a_sqr*c_s_sqr

  cms_sqr = min(cms_sqr, 1.0d0)

  A = 1 - cms_sqr*v_sqr

  B =  (1-cms_sqr)*v_u(flux_dim)

  call get_gammainv_component_numerical(flux_dim, flux_dim, x, gamma_inv)

  root = cms_sqr*(1 - v_sqr)*( A*gamma_inv - (1-cms_sqr)*v_u(flux_dim)**2)

  root = sqrt(max(root, 0.0d0))

  ! special-relativistic speeds, limited by the light cone
  c_light = sqrt(gamma_inv)
  cmax = min(max((B + root)/A, -c_light), c_light)
  cmin = min(max((B - root)/A, -c_light), c_light)

  ! apply lapse and shift
  call get_alpha(x, alpha)

  call get_beta(flux_dim, x, beta)

  cmax = alpha*cmax - beta

  cmin = alpha*cmin - beta

end subroutine get_cminmax

!> Returns maximum local signal speed from primitive state u in direction flux_dim;
!> used in LLF/TVDLF flux estimation.
function get_cmax(u, x, flux_dim) result(wC)
  ${GPU_ROUTINE_SEQ()}$
  real(dp), intent(in)  :: u(nw_phys)
  real(dp), intent(in)  :: x(1:ndim)
  integer, intent(in)   :: flux_dim
  real(dp) :: wC
  real(dp) :: cmin, cmax

  call get_cminmax(u, x, flux_dim, cmin, cmax)

  wC = max(abs(cmin), abs(cmax))

end function get_cmax
#:enddef  



#:def addsource_local()
subroutine addsource_local(qdt, dtfactor, qtC, wCT, wCTprim, qt, wnew, x, dr, &
    qsourcesplit)
#:if defined('SOURCE_USR')
  use mod_usr, only: addsource_usr
#:endif
  use mod_global_parameters, only: cmax_global
  use mod_metric, only: get_alpha
  ${GPU_ROUTINE_SEQ()}$

  real(dp), intent(in)     :: qdt, dtfactor, qtC, qt
  real(dp), intent(in)     :: wCT(nw_phys), wCTprim(nw_phys)
  real(dp), intent(in)     :: x(1:ndim), dr(ndim)
  real(dp), intent(inout)  :: wnew(nw_phys)
  logical, intent(in)      :: qsourcesplit
  real(dp)                 :: alpha

  if (.not. qsourcesplit) then 
     !---------------------------------
     ! unsplit sources
     !---------------------------------

#:if defined('SOURCE_USR')
     call addsource_usr(qdt, qt, wCT, wCTprim, wnew, x, .false.)
#:endif

  else
     !---------------------------------
     ! split sources     
     !---------------------------------
        
    ! GLM damping -alpha kappa phi (BHAC paper Eq. 43), integrated exactly
    ! over the step; alpha is the lapse, kappa the Dedner-type rate
    ! cmax_global*grmhd_glm_alpha/dx
    call get_alpha(x, alpha)
    wnew(psi_)=wnew(psi_)*dexp(-alpha*qdt*cmax_global*grmhd_glm_alpha/minval(dr))
    
  end if

end subroutine addsource_local
#:enddef

#:def addsource_compact()
subroutine addsource_compact(qdt, dtfactor, qtC, wCTprim1, wCTprim2, wCTprim3, qt, wnew, x, dx, &
     qsourcesplit)
  use mod_metric, only: get_alpha, get_gammainv_matrix
  ${GPU_ROUTINE_SEQ()}$

  real(dp), intent(in)     :: qdt, dtfactor, qtC, qt
  real(dp), intent(in)     :: wCTprim1(nw_phys,3),wCTprim2(nw_phys,3),wCTprim3(nw_phys,3)
  real(dp), intent(in)     :: x(3), dx(3)
  real(dp), intent(inout)  :: wnew(nw_phys)
  logical, intent(in)      :: qsourcesplit
  ! .. local ..
  real(dp)                 :: laplb_cd2
  real(dp)                 :: Jdir1,Jdir2,Jdir3
  integer                  :: idir, j
  real(dp)                 :: gamma_inv(3,3)
  real(dp)                 :: dpsi(3)
  real(dp)                 :: alpha
  real(dp)                 :: source
  real(dp)                 :: sqrtgamma

  if (.not. qsourcesplit) then 
     !---------------------------------
     ! unsplit sources
     !---------------------------------

    
    ! GLM contribution to B source by finite differencing

    dpsi(1) = (wCTprim1(psi_,3)-wCTprim1(psi_,1))/dx(1)/2.0d0

    dpsi(2) = (wCTprim2(psi_,3)-wCTprim2(psi_,1))/dx(2)/2.0d0

    dpsi(3) = (wCTprim3(psi_,3)-wCTprim3(psi_,1))/dx(3)/2.0d0

    call get_gammainv_matrix(x, gamma_inv)

    call get_alpha(x, alpha)

    call get_sqrtgamma(x, sqrtgamma)
    
    do idir=1,3
      source= 0.0d0
      do j=1,3
        source = source + gamma_inv(j,idir)*dpsi(j)
      end do

      wnew(iw_mag(idir)) = wnew(iw_mag(idir)) - qdt* alpha * source*sqrtgamma
    end do



  else
     !---------------------------------
     ! split sources
     !---------------------------------

     ! Not yet implemented

  end if

end subroutine addsource_compact
#:enddef


#:def fix_prim_state()
  !> Make a reconstructed primitive face state admissible before it is handed
  !> to the Riemann solver.
  !>
  !> Two things happen here, and only the second is optional. The MUSCL
  !> reconstruction limits every slot of the state independently, including the
  !> auxiliaries mu and lfac -- but those are not independent variables, they
  !> are functions of (rho, u^i, p). A reconstructed face state therefore does
  !> not in general satisfy lfac = sqrt(1+|u|^2) or mu = 1/hW, while
  !> get_flux, get_cmax and estimate_speeds_minmax all read them. Left alone,
  !> v2 = 1-1/lfac^2 and v_n = u_n/lfac come from different sources, v_n can
  !> exceed v (even exceed 1), the radicand of the relativistic characteristic
  !> speeds goes negative and the HLL wave speeds collapse onto each other --
  !> which removes the solver's dissipation exactly where it is needed. So the
  !> auxiliaries are always recomputed from the reconstructed primitives, by
  !> the same expressions to_conservative uses.
  !>
  !> The floors are the optional part. grmhd_small_pressure defaults to zero
  !> and grmhd_small_density to 1e-14; set them in &grmhd_list. A pressure
  !> floored to exactly zero still gives the sound speed in get_cmax a zero
  !> numerator, so a positive grmhd_small_pressure is the useful
  !> configuration. Unlike srhd's, these floors are not read by con2prim.
  pure subroutine fix_prim_state(u)
    use mod_metric
    ${GPU_ROUTINE_SEQ()}$
    real(dp), intent(inout) :: u(nw_phys)
    real(dp) :: p, rho, E, h
    real(dp) :: v4_u(3), v4_sqr
    real(dp) :: xC(3)
    integer  :: i

    xC=[0.0d0,0.0d0,0.0d0]

    u(iw_rho) = max(u(iw_rho), grmhd_small_density)
    u(iw_e)   = max(u(iw_e),   grmhd_small_pressure)

    do i=1, 3
      v4_u(i) = u(iw_mom(i))
    end do

    call square3u(xC, v4_u, v4_sqr)

    u(lfac_) = sqrt(1 + v4_sqr)

    if (grmhd_eos) then 
        p = u(iw_e)
        rho = u(iw_rho)
        E = p/rho/(grmhd_gamma-1)+sqrt((p/rho/(grmhd_gamma-1))**2+1)
        h = 0.5_dp*((grmhd_gamma+1)*E - (grmhd_gamma-1)/E) 
        u(mu_) = 1/u(lfac_)/h
    else
        u(mu_) = 1/u(lfac_)/(1 + grmhd_gamma / (grmhd_gamma-1) / u(iw_rho) * u(iw_e))
    end if

  end subroutine fix_prim_state
#:enddef


#:def estimate_speeds_minmax()
!> Signed outer wave speeds for HLL: wL = min(lambda_-^L, lambda_-^R),
!> wR = max(lambda_+^L, lambda_+^R) (paper Sect. 2.9).
subroutine estimate_speeds_minmax(uL, uR, xC, flux_dim, wL, wR)
  ${GPU_ROUTINE_SEQ()}$
  real(dp), intent(in)  :: uL(nw_phys), uR(nw_phys)
  real(dp), intent(in)  :: xC(ndim)
  integer, intent(in)   :: flux_dim
  real(dp), intent(out) :: wL, wR

  real(dp) :: cmaxL, cminL, cmaxR, cminR

  call get_cminmax(uL, xC, flux_dim, cminL, cmaxL)
  call get_cminmax(uR, xC, flux_dim, cminR, cmaxR)

  wL = min(cminL, cminR)
  wR = max(cmaxL, cmaxR)

end subroutine estimate_speeds_minmax
#:enddef

#:if GEOM == 'spherical'
!> Curvature source terms for spherical coordinates, with the pressure
!> gradient folded into the flux divergence, as in this fork's srhd and mhd
!> addsource_geometry. The non-pressure spatial stress is
!>
!>   T^ij = W v^i v^j - (v.B) (B^i v^j + v^i B^j) - B^i B^j / lfac^2,
!>   W    = rho h lfac^2 + B^2,
!>
!> the same tensor get_flux builds, and the total pressure is
!> ptot = p + (B^2/lfac^2 + (v.B)^2)/2. B here is the lab-frame field: this
!> T^ij is the covariant (rho h + b^2) u^i u^j - b^i b^j expanded with
!> b^i = B^i/lfac + lfac (v.B) v^i and b^2 = B^2/lfac^2 + (v.B)^2, where the
!> lfac^2 (v.B)^2 v^i v^j pieces cancel - so W carries the lab-frame B^2, not
!> the comoving b^2, and only ptot takes b^2. With B = 0 these reduce to srhd's
!> terms (W v^i v^j = xi u^i u^j / lfac^2); with lfac = 1 and the (v.B) terms
!> dropped, to mhd's. The induction and GLM psi terms are mhd's unchanged,
!> since the induction equation is the same in both. wprim(iw_mom(:)) holds
!> the spatial four-velocity u^i = lfac*v^i, as in srhd. Every geometric
!> prefactor is the discrete dAdV = (A_upper - A_lower)/dV rather than the
!> continuous 2/r and cot(theta)/r: for the metrics fill_geometry_device
!> builds, dAdV(1) = 2*<1/r> and dAdV(2) = <cot(theta)/r> exactly, so these
!> terms are well balanced and independent of where in the cell bgeo%x sits.
#:def addsource_geometry()
subroutine addsource_geometry(qdt, wprim, wnew, x, dAdV)
  ${GPU_ROUTINE_SEQ()}$

  real(dp), intent(in)     :: qdt
  !> primitive variables (rho, spatial four-velocity, pressure, B, psi, mu,
  !> lfac) at the current stage
  real(dp), intent(in)     :: wprim(nw_phys)
  !> cell-centre coordinates (r, theta, phi); unused - every geometric factor
  !> comes from dAdV, see the note above
  real(dp), intent(in)     :: x(1:ndim)
  !> (upper minus lower face area) / cell volume, per direction
  real(dp), intent(in)     :: dAdV(1:ndim)
  real(dp), intent(inout)  :: wnew(nw_phys)
  ! .. local ..
  real(dp)                 :: v1, v2, v3, b1, b2, b3, inv_lfac2, v_dot_b
  real(dp)                 :: w_tot, ptot, inv_r, cot_r, source
  real(dp)                 :: t22, t33, t12, t13, t23

  inv_lfac2 = 1.0_dp / wprim(lfac_)**2
  v1 = wprim(iw_mom(1)) / wprim(lfac_)
  v2 = wprim(iw_mom(2)) / wprim(lfac_)
  v3 = wprim(iw_mom(3)) / wprim(lfac_)
  b1 = wprim(iw_mag(1))
  b2 = wprim(iw_mag(2))
  b3 = wprim(iw_mag(3))
  v_dot_b = v1 * b1 + v2 * b2 + v3 * b3

  w_tot = wprim(iw_rho) * wprim(lfac_) / wprim(mu_) + b1**2 + b2**2 + b3**2
  ptot  = wprim(iw_e) + 0.5_dp * ((b1**2 + b2**2 + b3**2) * inv_lfac2 + &
     v_dot_b**2)
  inv_r = 0.5_dp * dAdV(1)   ! <1/r>
  cot_r = dAdV(2)            ! <cot(theta)/r>

  t22 = w_tot * v2 * v2 - 2.0_dp * v_dot_b * b2 * v2 - b2 * b2 * inv_lfac2
  t33 = w_tot * v3 * v3 - 2.0_dp * v_dot_b * b3 * v3 - b3 * b3 * inv_lfac2
  t12 = w_tot * v1 * v2 - v_dot_b * (b1 * v2 + v1 * b2) - b1 * b2 * inv_lfac2
  t13 = w_tot * v1 * v3 - v_dot_b * (b1 * v3 + v1 * b3) - b1 * b3 * inv_lfac2
  t23 = w_tot * v2 * v3 - v_dot_b * (b2 * v3 + v2 * b3) - b2 * b3 * inv_lfac2

  ! s[m_r] = (2 ptot + T_theta,theta + T_phi,phi) / r
  source = (2.0_dp * ptot + t22 + t33) * inv_r
  wnew(iw_mom(1)) = wnew(iw_mom(1)) + qdt * source

  ! s[m_theta] = ((ptot + T_phi,phi) cot(theta) - T_r,theta) / r
  source = (ptot + t33) * cot_r - t12 * inv_r
  wnew(iw_mom(2)) = wnew(iw_mom(2)) + qdt * source

  ! s[m_phi] = -(T_r,phi + T_theta,phi cot(theta)) / r
  source = -t13 * inv_r - t23 * cot_r
  wnew(iw_mom(3)) = wnew(iw_mom(3)) + qdt * source

  ! s[B_r] = psi * 2/r (GLM divergence-cleaning coupling only)
  source = 2.0_dp * wprim(psi_) * inv_r
  wnew(iw_mag(1)) = wnew(iw_mag(1)) + qdt * source

  ! s[B_theta] = (v_r B_theta - v_theta B_r + psi cot(theta)) / r
  source = (v1 * b2 - v2 * b1) * inv_r + wprim(psi_) * cot_r
  wnew(iw_mag(2)) = wnew(iw_mag(2)) + qdt * source

  ! s[B_phi] = (v_r B_phi - v_phi B_r
  !             + (v_theta B_phi - v_phi B_theta) cot(theta)) / r
  source = (v1 * b3 - v3 * b1) * inv_r + (v2 * b3 - v3 * b2) * cot_r
  wnew(iw_mag(3)) = wnew(iw_mag(3)) + qdt * source

  ! No geometric source term for D, tau or psi: they are scalars.

end subroutine addsource_geometry
#:enddef
#:elif GEOM == 'cylindrical'
!> Curvature source terms for cylindrical (r, z, phi) coordinates, with
!> the same stress T^ij, total pressure and conventions as the spherical
!> branch above. Only m_r, m_phi, B_phi and B_r (via the GLM psi coupling)
!> pick up curvature terms; m_z and B_z do not. dAdV(1) is exactly <1/r> -
!> and, since a cylindrical radial face area is linear in r, exactly
!> 1/r_midpoint as well. It is *not* 1/x(1): bgeo%x holds the volume
!> barycentre.
#:def addsource_geometry()
subroutine addsource_geometry(qdt, wprim, wnew, x, dAdV)
  ${GPU_ROUTINE_SEQ()}$

  real(dp), intent(in)     :: qdt
  !> primitive variables (rho, spatial four-velocity, pressure, B, psi, mu,
  !> lfac) at the current stage
  real(dp), intent(in)     :: wprim(nw_phys)
  !> cell-centre coordinates (r, z, phi); unused - every geometric factor
  !> comes from dAdV, see the note above
  real(dp), intent(in)     :: x(1:ndim)
  !> (upper minus lower face area) / cell volume, per direction
  real(dp), intent(in)     :: dAdV(1:ndim)
  real(dp), intent(inout)  :: wnew(nw_phys)
  ! .. local ..
  real(dp)                 :: v1, v2, v3, b1, b2, b3, inv_lfac2, v_dot_b
  real(dp)                 :: w_tot, ptot, inv_r, source
  real(dp)                 :: t33, t13

  inv_lfac2 = 1.0_dp / wprim(lfac_)**2
  v1 = wprim(iw_mom(1)) / wprim(lfac_)
  v2 = wprim(iw_mom(2)) / wprim(lfac_)
  v3 = wprim(iw_mom(3)) / wprim(lfac_)
  b1 = wprim(iw_mag(1))
  b2 = wprim(iw_mag(2))
  b3 = wprim(iw_mag(3))
  v_dot_b = v1 * b1 + v2 * b2 + v3 * b3

  w_tot = wprim(iw_rho) * wprim(lfac_) / wprim(mu_) + b1**2 + b2**2 + b3**2
  ptot  = wprim(iw_e) + 0.5_dp * ((b1**2 + b2**2 + b3**2) * inv_lfac2 + &
     v_dot_b**2)
  inv_r = dAdV(1)   ! <1/r>

  t33 = w_tot * v3 * v3 - 2.0_dp * v_dot_b * b3 * v3 - b3 * b3 * inv_lfac2
  t13 = w_tot * v1 * v3 - v_dot_b * (b1 * v3 + v1 * b3) - b1 * b3 * inv_lfac2

  ! s[m_r] = (ptot + T_phi,phi) / r
  source = (ptot + t33) * inv_r
  wnew(iw_mom(1)) = wnew(iw_mom(1)) + qdt * source

  ! s[m_phi] = -T_r,phi / r
  source = -t13 * inv_r
  wnew(iw_mom(3)) = wnew(iw_mom(3)) + qdt * source

  ! s[B_r] = psi / r (GLM divergence-cleaning coupling only)
  source = wprim(psi_) * inv_r
  wnew(iw_mag(1)) = wnew(iw_mag(1)) + qdt * source

  ! s[B_phi] = (B_phi v_r - B_r v_phi) / r
  source = (b3 * v1 - b1 * v3) * inv_r
  wnew(iw_mag(3)) = wnew(iw_mag(3)) + qdt * source

end subroutine addsource_geometry
#:enddef
#:elif GEOM=='custom'
#:def addsource_geometry()
subroutine addsource_geometry(qdt, wprim, wnew, x, dAdV)
  use mod_metric
  ${GPU_ROUTINE_SEQ()}$

  real(dp), intent(in)     :: qdt
  !> primitive variables (rho, spatial four-velocity, pressure, B, psi, mu,
  !> lfac) at the current stage
  real(dp), intent(in)     :: wprim(nw_phys)
  !> cell-centre coordinates 
  real(dp), intent(in)     :: x(1:ndim)
  !> (upper minus lower face area) / cell volume, per direction
  real(dp), intent(in)     :: dAdV(1:ndim)
  real(dp), intent(inout)  :: wnew(nw_phys)
  ! .. local ..
  real(dp)                 :: dalpha, dbeta 
  real(dp)                 :: w_uu, w_ud, dgdk, g, dummy
  integer                  :: i, j, k
  real(dp)                 :: source_mom(3),  source_b(3), 
  real(dp)                 :: source_e, source_phi
  real(dp), dimension(3)   :: v_u, v_d, b_u, b_d
  real(dp)                 :: s_d, s_u
  real(dp)                 :: v_sqr, b_sqr, v_dot_b
  real(dp)                 :: alpha, beta
  real(dp)                 :: rho, mu, lfac, tau, p, small_b_sqr, p_tot, big_u
  real(dp), dimension(3,3) :: gamma_inv
  real(dp)                 :: tmp, stmp
  real(dp)                 :: sqrtgamma


  rho = wprim(iw_rho)
  
  mu = wprim(mu_)

  lfac = wprim(lfac_)

  p = wprim(iw_e)

  phi = wprim(phi_)

  call get_gammainv_matrix(x, gamma_inv)

  

  

  do i=1, 3

    v_u(i) = w_prim(iw_mom(i)) / lfac

    b_u(i) = wprim(iw_mag(i))

  end do

  call lower3_point(x, v_u, v_d)

  call lower3_point(x, b_u, b_d)

  v_dot_b = 0.0d0

  b_sqr = 0.0d0

  v_sqr = 0.0d0

  do i=1, 3
    v_dot_b = v_dot_b + v_u(i)*b_d(i)

    b_sqr = b_sqr + b_u(i)*b_d(i)

    v_sqr = v_sqr + v_u(i)*v_d(i)
  end do


  small_b_sqr = b_sqr/lfac**2 + v_dot_b**2

  p_tot = p + 0.5d0*small_b_sqr


  big_u = rho*lfac/mu - p + 0.5d0*(b_sqr*(1+v_sqr) - v_dot_b**2)
 


  source_mom = 0.0d0
  source_e   = 0.0d0
  source_b   = 0.0d0
  source_phi = 0.0d0

  ! precompute terms for momenta
  stmp = rho / mu * lfac + b_sqr

  call get_alpha(x, alpha)
  
  do j=1,3
    call get_beta(j,beta)

    if (.not. dalphadj_is_zero(j)) then

      call get_alpha(dummy, dalphadj=dalpha, jdir=j)

      s_u = stmp * v_u(j) - v_dot_b * b_u(j)

      source_mom(j) = source_mom(j) - big_u*dalpha

      source_e = source_e  - s_u*dalpha

      source_phi = source_phi - b_u(j)*dalpha
    end if


    do i=1,3
      s_u = stmp * v_u(i) - v_dot_b * b_u(i)

      if (.not. dbetaidj_is_zero(i,j)) then
        call get_beta(i, dummy, dbetaidj=dbeta, jdir=j)

        s_d = stmp * v_d(i) - v_dot_b * b_d(i)

        w_ud = s_d*v_u(j) - b_u(j)*b_d(i)/lfac**2 - v_dot_b*v_d(i)

        if (i==j) then
          w_ud = w_ud + p_tot

          source_phi = source_phi - phi*dbeta
        end if 

        source_e = source_e + w_ud*dbeta

        source_mom(j) = source_mom(j) + s_d* dbeta

        source_b(i) = source_b(i) - b_u(j)*dbeta

      end if


      do k=1,3
        if (dgdk_is_zero(k,i,j)) cycle

        call get_g_component(i, k, x, g, dgdk=dgdk, kdir=j)

        w_uu = s_u*v_u(k) - b_u(i)*b_u(k)/lfac**2 &
              - v_dot_b*v_u(i) + p_tot*gamma_inv(k,i)
        
        tmp =  0.5d0* w_uu*dgdk

        source_e = source_e + tmp* beta 

        source_mom(j) = source_mom(j) + tmp*alpha

        source_phi = source_phi - 0.5d0*phi*gamma_inv(k,i)*beta*dgdk

      end do
    end do
  end do  

  call get_sqrtgamma(x,sqrtgamma)

  wnew(iw_e) =  wnew(iw_e) + qdt*source_e*sqrtgamma

  wnew(phi_) = wnew(phi_) + qdt*source_phi*sqrtgamma

  do i=1,3
    wnew(iw_mom(i)) =  wnew(iw_mom(i)) + qdt*source_mom(i)*sqrtgamma

    wnew(iw_mag(i)) =  wnew(iw_mag(i)) + qdt*source_b(i)*sqrtgamma
  end do
  
end subroutine addsource_geometry
#:enddef


#:endif

#:def write_info()
  !> Write this module's parameters to a .dat file header
  subroutine grmhd_write_info(fh)
    use mod_global_parameters
    integer, intent(in)                 :: fh

    integer                             :: er
    integer, parameter                  :: n_par = 1
    double precision                    :: values(n_par)
    integer, dimension(MPI_STATUS_SIZE) :: st
    character(len=name_len)             :: names(n_par)

    call MPI_FILE_WRITE(fh, n_par, 1, MPI_INTEGER, st, er)

    names(1) = "gamma"
    values(1) = grmhd_gamma
    call MPI_FILE_WRITE(fh, values, n_par, MPI_DOUBLE_PRECISION, st, er)
    call MPI_FILE_WRITE(fh, names, n_par * name_len, MPI_CHARACTER, st, er)
  end subroutine grmhd_write_info
#:enddef

#:endif
