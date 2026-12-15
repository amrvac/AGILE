#:mute
#:include "../mod_gpu_directives.fpp"
#:endmute
module mod_amr_solution_node
  use mod_comm_lib, only: mpistop

  implicit none
  private

  public :: getnode, putnode
  public :: alloc_node, alloc_state
  public :: dealloc_node
#:if defined('B0SPLIT')
  public :: check_b0_split
#:endif

contains


  !> Get first available igrid on processor ipe
  integer function getnode(ipe)
    use mod_forest, only: igrid_inuse
    use mod_global_parameters

    integer, intent(in) :: ipe
    integer :: igrid, igrid_available
  
    igrid_available=0
  
    do igrid=1,max_blocks
       if (igrid_inuse(igrid,ipe)) cycle
  
       igrid_available=igrid
       exit
    end do
  
    if (igrid_available == 0) then
       getnode = -1
       print *, "Current maximum number of grid blocks:", max_blocks
       call mpistop&
          ("Insufficient grid blocks; increase max_blocks in meshlist")
    else
       getnode=igrid_available
       igrid_inuse(igrid,ipe)=.true.
    end if
  
    if (ipe==mype) then
       ! initialize node on host and device
       node(1:nodehi,getnode) = 0
       ${GPU_UPDATE_DEVICE('node(1:nodehi,getnode)')}$
       rnode(1:rnodehi,getnode) = zero
       ${GPU_UPDATE_DEVICE('rnode(1:rnodehi,getnode)')}$
    end if
  
  end function getnode
  
  ! put igrid on processor ipe to be not in use
  subroutine putnode(igrid,ipe)
    use mod_forest
    implicit none
  
    integer, intent(in) :: igrid, ipe
  
    igrid_inuse(igrid,ipe)=.false.
  
  end subroutine putnode
  
  !> allocate arrays on igrid node
  subroutine alloc_node(igrid)
#if defined(_OPENACC) || defined(_OPENMP)
    use gpu_utils
#endif
    use mod_forest
    use mod_global_parameters
    use mod_geometry
    use mod_physics, only: phys_set_equi_vars
    use mod_b0, only: set_B0_grid 
    
    integer, intent(in) :: igrid
  
    integer :: level, ig1,ig2,ig3, ign1,ign2,ign3, ixCoGmin1,ixCoGmin2,&
       ixCoGmin3,ixCoGmax1,ixCoGmax2,ixCoGmax3, i1,i2,i3, k
    logical :: first_alloc
    type(state), dimension(:), pointer, contiguous :: psk

    ixCoGmin1=1;ixCoGmin2=1;ixCoGmin3=1;
    ixCoGmax1=(ixGhi1-2*nghostcells)/2+2*nghostcells
    ixCoGmax2=(ixGhi2-2*nghostcells)/2+2*nghostcells
    ixCoGmax3=(ixGhi3-2*nghostcells)/2+2*nghostcells;
  
    ! set level information
    level=igrid_to_node(igrid,mype)%node%level
  
    first_alloc = .not. associated(ps(igrid)%w)
    if(first_alloc) then
       
       ! allocate arrays for solution and space
       call alloc_state(igrid, ps(igrid), ixGlo1,ixGlo2,ixGlo3,ixGhi1,ixGhi2,&
          ixGhi3, .true.)
       ! allocate arrays for one level coarser solution
       call alloc_state_coarse(igrid, psc(igrid), ixCoGmin1,ixCoGmin2,&
          ixCoGmin3,ixCoGmax1,ixCoGmax2,ixCoGmax3)
       if(.not.convert) then
        ! point the views of the integrator's other time levels at bg
        do k = 2, nlevel
          psk => ps_level(k)
          call alloc_state(igrid, psk(igrid), ixGlo1,ixGlo2,ixGlo3,ixGhi1,&
             ixGhi2,ixGhi3, .false.)
        end do
      end if
  
    end if

    ! avoid dividing by zero rho in skipped corner ghostcells when phys_req_diagonal=F
    ps(igrid)%w(:,:,:,1)=1.d0
    ps(igrid)%level=level
    psc(igrid)%level=level-1
    ! avoid dividing by zero rho in skipped corner ghostcells when phys_req_diagonal=F
    psc(igrid)%w(:,:,:,1)=1.d0
    if(phys_trac) ps(igrid)%special_values=0.d0
    if(.not.convert) then
      do k = 2, nlevel
        psk => ps_level(k)
        psk(igrid)%level=level
      end do
    end if

    ! block pointer to current block
    block=>ps(igrid)
    ig1=igrid_to_node(igrid,mype)%node%ig1
    ig2=igrid_to_node(igrid,mype)%node%ig2
    ig3=igrid_to_node(igrid,mype)%node%ig3;
    node(plevel_,igrid)=level
    node(pig1_,igrid)=ig1
    node(pig2_,igrid)=ig2
    node(pig3_,igrid)=ig3
 ${GPU_UPDATE_DEVICE('node(plevel_,igrid),node(pig1_,igrid),node(pig2_,igrid),node(pig3_,igrid)')}$
    
    ! set dx information
    rnode(rpdx1_,igrid)=dx(1,level)
    rnode(rpdx2_,igrid)=dx(2,level)
    rnode(rpdx3_,igrid)=dx(3,level)
    dxlevel(:)=dx(:,level)
 ${GPU_UPDATE_DEVICE('rnode(rpdx1_,igrid),rnode(rpdx2_,igrid),rnode(rpdx3_,igrid), dxlevel')}$

    ! uniform cartesian case as well as all unstretched coordinates
    ! determine the minimal and maximal corners
    rnode(rpxmin1_,igrid)=xprobmin1+dble(ig1-1)*dg1(level)
    rnode(rpxmin2_,igrid)=xprobmin2+dble(ig2-1)*dg2(level)
    rnode(rpxmin3_,igrid)=xprobmin3+dble(ig3-1)*dg3(level)
    rnode(rpxmax1_,igrid)=xprobmin1+dble(ig1)*dg1(level)
    rnode(rpxmax2_,igrid)=xprobmin2+dble(ig2)*dg2(level)
    rnode(rpxmax3_,igrid)=xprobmin3+dble(ig3)*dg3(level)
   if(rnode(rpxmax1_,igrid)>xprobmax1) rnode(rpxmax1_,igrid)=xprobmax1
   if(rnode(rpxmax2_,igrid)>xprobmax2) rnode(rpxmax2_,igrid)=xprobmax2
   if(rnode(rpxmax3_,igrid)>xprobmax3) rnode(rpxmax3_,igrid)=xprobmax3

 ${GPU_UPDATE_DEVICE('rnode(rpxmax1_,igrid),rnode(rpxmax2_,igrid),rnode(rpxmax3_,igrid), rnode(rpxmin1_,igrid),rnode(rpxmin2_,igrid),rnode(rpxmin3_,igrid)')}$
   
    ! Fill this block's cell metrics. A uniform block is an analytic function
    ! of rnode alone, so this runs on the device and only the positions come
    ! back; see sync_geometry_host for the rest.
    call fill_geometry_device(igrid)

#:if defined('FILL_NWEXTRA_ANALYTIC')
    ! Fill this block's analytic extra variables (past nwgc) the same way, from
    ! the positions fill_geometry_device just wrote. This is the only place
    ! they are set: getbc, prolongation and coarsening all stop at nwgc, so
    ! every block that reaches alloc_node - a fresh root, a refined child, a
    ! coarsened parent, a load-balanced arrival - gets them here and nothing
    ! overwrites them afterwards.
    call fill_nwextra_device(igrid)
#:endif

    ! initialize background non-evolving solution; both of these read
    ! ps(igrid)%x on the host, so this block is the one place in alloc_node
    ! that still needs the positions back
    if (B0field .or. number_equi_vars>0) call sync_positions_host(igrid)
    if (B0field) call set_B0_grid(igrid)
    if (number_equi_vars>0) call phys_set_equi_vars(igrid)
  
    ! find the blocks on the boundaries
    ps(igrid)%is_physical_boundary=.false.
    
    do i1=-1,1
      if(i1==0) cycle
      ign1=ig1+i1
      ! blocks at periodic boundary have neighbors in the physical domain
      ! thus threated at internal blocks with no physical boundary
      if (periodB(1)) ign1=1+modulo(ign1-1,ng1(level))
      if (ign1 > ng1(level)) then
         if(phi_ > 0 .and. poleB(2,1)) then
           ! if at a pole, the boundary is not physical boundary
           ps(igrid)%is_physical_boundary(2*1)=.false.
         else
           ps(igrid)%is_physical_boundary(2*1)=.true.
         end if
      else if (ign1 < 1) then
         if(phi_ > 0 .and. poleB(1,1)) then
           ! if at a pole, the boundary is not physical boundary
           ps(igrid)%is_physical_boundary(2*1-1)=.false.
         else
           ps(igrid)%is_physical_boundary(2*1-1)=.true.
         end if
      end if
    end do
    
    do i2=-1,1
      if(i2==0) cycle
      ign2=ig2+i2
      ! blocks at periodic boundary have neighbors in the physical domain
      ! thus threated at internal blocks with no physical boundary
      if (periodB(2)) ign2=1+modulo(ign2-1,ng2(level))
      if (ign2 > ng2(level)) then
         if(phi_ > 0 .and. poleB(2,2)) then
           ! if at a pole, the boundary is not physical boundary
           ps(igrid)%is_physical_boundary(2*2)=.false.
         else
           ps(igrid)%is_physical_boundary(2*2)=.true.
         end if
      else if (ign2 < 1) then
         if(phi_ > 0 .and. poleB(1,2)) then
           ! if at a pole, the boundary is not physical boundary
           ps(igrid)%is_physical_boundary(2*2-1)=.false.
         else
           ps(igrid)%is_physical_boundary(2*2-1)=.true.
         end if
      end if
    end do
    
    
    do i3=-1,1
      if(i3==0) cycle
      ign3=ig3+i3
      ! blocks at periodic boundary have neighbors in the physical domain
      ! thus threated at internal blocks with no physical boundary
      if (periodB(3)) ign3=1+modulo(ign3-1,ng3(level))
      if (ign3 > ng3(level)) then
         if(phi_ > 0 .and. poleB(2,3)) then
           ! if at a pole, the boundary is not physical boundary
           ps(igrid)%is_physical_boundary(2*3)=.false.
         else
           ps(igrid)%is_physical_boundary(2*3)=.true.
         end if
      else if (ign3 < 1) then
         if(phi_ > 0 .and. poleB(1,3)) then
           ! if at a pole, the boundary is not physical boundary
           ps(igrid)%is_physical_boundary(2*3-1)=.false.
         else
           ps(igrid)%is_physical_boundary(2*3-1)=.true.
         end if
      end if
    end do
    
    if(any(ps(igrid)%is_physical_boundary)) then
      phyboundblock(igrid)=.true.
    else
      phyboundblock(igrid)=.false.
   end if

   ${GPU_UPDATE_DEVICE('phyboundblock(igrid)')}$
#if defined(_OPENACC) || defined(_OPENMP)
   ! This differentiation is necessary for OpenMP, because it does not have the
   ! equivalent of acc_attach as used in copy_or_update_pointer
   ! Every time level's view goes to the device, not only the ones nlevel
   ! uses: getbc's kernels read psb(igrid) there.
   if (first_alloc) then
      ${GPU_UPDATE_DEVICE('ps(igrid), ps1(igrid), ps2(igrid), ps3(igrid), ps4(igrid), psc(igrid)')}$
   else
      ${GPU_UPDATE_DEVICE('ps(igrid)%level, psc(igrid)%level')}$
   end if

   ! Only the time levels alloc_state set up (1..nlevel, or just ps when
   ! converting) have w and is_physical_boundary associated.
   do k = 1, merge(1, nlevel, convert)
      psk => ps_level(k)
      call copy_or_update(psk(igrid)%igrid)
      call copy_or_update_pointer(psk(igrid)%w, no_update=.true.)
      call copy_or_update_pointer(psk(igrid)%is_physical_boundary, &
         no_update=(k > 1))
   end do
   call copy_or_update_pointer(psc(igrid)%w, no_update=.true.)
   ! The metrics are already resident on the device for every block (bgeo and
   ! bgeoc are allocated once in initialize_vars) and were filled above, on
   ! whichever side fill_geometry_* chose; ps1/ps2/psc share them, so there is
   ! nothing to do per state here.
#endif

 end subroutine alloc_node
  
! ---------------------------------------------------------------------------
! Per-cell geometry helpers, shared by the three kernels of
! fill_geometry_device below.  They are fypp macros rather than
! `GPU_ROUTINE_SEQ` procedures deliberately: an inlined call inside those
! kernels is what nvfortran's -Minline previously mis-hoisted, giving every
! cell of a block the position of the first one.
! ---------------------------------------------------------------------------
!
! Radial faces, face midpoint, physical extent and volume barycentre of one
! cell, from its logical centre `s` and logical spacing `d`.  Writes the
! fixed local names fL, fR, rc, ds1 and rbar.
!
! Under LOG_RADIUS the logical radial coordinate held in rnode is
! xi = ln(1 + r/r0), so the faces are the map r_of_s of the logical faces and
! every area and volume below follows unchanged.  With the default r0 = 0 that
! map is just the exponential.  Keeping rc (the midpoint of the
! faces) and ds1 (their separation) makes those expressions algebraically
! *exact* for any face pair whatsoever:  rc*ds1 is precisely
! (rR**2 - rL**2)/2, and (rc**2 + ds1**2/12)*ds1 is precisely
! (rR**3 - rL**3)/3.
!
! rbar, the volume barycentre, is what goes into bgeo%x.  It is written with
! the common factor (rR - rL) cancelled analytically, so it loses no accuracy
! however small ds1/rc becomes - the naive quotient of quartic differences
! would cancel away most of the mantissa on a fine grid.
#:def RADIAL_CELL(s, d)
             fL = ${s}$ - half*${d}$
             fR = ${s}$ + half*${d}$
#:if defined('LOG_RADIUS')
             ! r_of_s, written out because this has to be a macro rather than
             ! a GPU routine (see above).  The odd form is what makes the
             ! mesh beyond a cylindrical axis the exact mirror of the mesh
             ! inside it, which is what the pole copy in getbc assumes; it is
             ! taken only for log_r0 > 0, where s = 0 is r = 0.  With
             ! log_r0 = 0 there is no axis and s < 0 is an ordinary small
             ! radius, so the plain exponential is the only correct branch.
             ! The condition is a scalar uniform across the whole kernel.
             if (log_r0 > zero) then
                fL = dsign(one,fL)*log_r0*(dexp(dabs(fL)) - one)
                fR = dsign(one,fR)*log_r0*(dexp(dabs(fR)) - one)
             else
                fL = dexp(fL)
                fR = dexp(fR)
             end if
             ds1 = fR - fL
             rc  = half*(fL + fR)
#:else
             ! without stretching the logical coordinate *is* r, so the extent
             ! and the midpoint are exactly the two values passed in. Taking
             ! them directly rather than rebuilding them from the faces keeps a
             ! uniform build's areas and volumes bit-for-bit what they were
             ! before the faces became primary, which is what lets any change
             ! in those cases be attributed to the barycentre and the source
             ! terms alone.
             ds1 = ${d}$
             rc  = ${s}$
#:endif
#:if GEOM == 'cylindrical'
             ! r_bar = 2/3 * (rR**3 - rL**3)/(rR**2 - rL**2)
             rbar = (2.0d0/3.0d0)*(fL*fL + fL*fR + fR*fR)/(fL + fR)
#:else
             ! r_bar = 3/4 * (rR**4 - rL**4)/(rR**3 - rL**3)
             rbar = 0.75d0*(fL + fR)*(fL*fL + fR*fR)/(fL*fL + fL*fR + fR*fR)
#:endif
#:enddef

! Polar volume barycentre of one cell, from its centre `s` and spacing `d`.
! Writes the fixed local names uu and tbar.
!
!   theta_bar = theta_c + cot(theta_c) * (sin(u) - u*cos(u))/sin(u),  u = d/2
!
! which is the sin(theta)-weighted centroid with the common factor sin(u)
! already cancelled - again so that the O(d**2) offset is not computed as the
! difference of two O(1) quantities.  The expression is correctly
! antisymmetric about theta = 0, which is what the mirrored ghost cells
! beyond the polar axis rely on.
#:def POLAR_BARYCENTRE(s, d)
             uu = half*${d}$
             if (dabs(dsin(${s}$)) < smalldouble) then
                ! a cell centred exactly on the axis has no weighted centroid.
                ! It cannot arise with the usual staggering, where centres sit
                ! at odd multiples of d/2 away from theta = 0, but the guard
                ! costs nothing and a division by zero on the device does not
                ! announce itself.
                tbar = ${s}$
             else
                tbar = ${s}$ + dcos(${s}$)*(dsin(uu) - uu*dcos(uu)) &
                     /(dsin(uu)*dsin(${s}$))
             end if
#:enddef

  !> Build block igrid's cell metrics directly on the device.
  !>
  !> A uniform block is an analytic function of nothing but its corner and its
  !> spacing, both of which alloc_node has just put in rnode, so there is no
  !> reason to compute a dozen block-sized arrays on the CPU and ship them
  !> across the bus every time a node is (re)allocated - which, with AMR, is
  !> most regrids. Everything is built here instead, for whichever coordinate
  !> system the build selected, and nothing is handed back to the host - see
  !> sync_positions_host and sync_geometry_host in mod_geometry for that.
  !>
  !> Two things about this routine are worth knowing before editing it.
  !>
  !> First, the cell *faces* are primary and everything else is derived from
  !> them, via the RADIAL_CELL macro above.  That is what lets one body serve
  !> both the uniformly spaced coordinate systems and the logarithmically
  !> stretched ones: a log-radial grid is uniform in xi = ln(r), so it is still
  !> exactly what this routine assumes - an analytic function of the block's
  !> corner and a constant spacing - and only the step from logical faces to
  !> physical ones differs.
  !>
  !> Second, the position written into bgeo%x is the volume *barycentre* of the
  !> cell, not the midpoint of its faces.  The solution is stored as a cell
  !> average, and a cell average equals the point value at the barycentre to
  !> second order, because the linear term of the Taylor expansion integrates
  !> to zero only about that point.  So the barycentre is where the state, the
  !> initial condition and any position-dependent source term belong.  The
  !> consequence to remember is that x +/- dx/2 is *not* a cell face any more:
  !> the two places that need a face position rebuild it from rnode instead
  !> (the face coordinates in mod_finite_volume, and calc_x's corner grid).
  !> Only the radial direction, and spherical's polar direction, are affected -
  !> phi and cylindrical z carry uniform weight, so their barycentres are their
  !> midpoints.
  !>
  !> x uses the two-sided form (measured from rnode's lower corner in the mesh
  !> and its upper corner in the outer ghost layer, so the overlapping ghost
  !> cells of neighbouring blocks agree to the last bit), while the volumes and
  !> cell sizes use the one-sided form over the extended range that the old
  !> code called xext.
  subroutine fill_geometry_device(igrid)
    use mod_global_parameters

    integer, intent(in) :: igrid

    integer          :: ix1,ix2,ix3
    integer          :: ixCoGmax1,ixCoGmax2,ixCoGmax3
    ! last cell in each direction whose centre is measured from the lower corner
    integer          :: iup1,iup2,iup3
    ! cell spacing of the block and of its coarse representative
    double precision :: d1,d2,d3, c1,c2,c3
    double precision :: xmin1,xmin2,xmin3, xmax1,xmax2,xmax3
    ! logical cell centre (p) and extended-range logical cell centre (e)
    double precision :: p1,p2,p3, e1,e2
#:if GEOM != 'Cartesian'
    ! written by RADIAL_CELL: the two radial faces, their midpoint, the
    ! physical radial extent, and the radial volume barycentre
    double precision :: fL,fR, rc,ds1, rbar
#:endif
#:if GEOM == 'spherical'
    ! written by POLAR_BARYCENTRE: half the polar spacing, and the polar
    ! volume barycentre
    double precision :: uu, tbar
#:endif

    d1=rnode(rpdx1_,igrid); d2=rnode(rpdx2_,igrid); d3=rnode(rpdx3_,igrid)
    c1=2.0d0*d1; c2=2.0d0*d2; c3=2.0d0*d3
    xmin1=rnode(rpxmin1_,igrid); xmin2=rnode(rpxmin2_,igrid)
    xmin3=rnode(rpxmin3_,igrid)
    xmax1=rnode(rpxmax1_,igrid); xmax2=rnode(rpxmax2_,igrid)
    xmax3=rnode(rpxmax3_,igrid)

    iup1=ixMhi1-nghostcells; iup2=ixMhi2-nghostcells; iup3=ixMhi3-nghostcells

    ixCoGmax1=(ixGhi1-2*nghostcells)/2+2*nghostcells
    ixCoGmax2=(ixGhi2-2*nghostcells)/2+2*nghostcells
    ixCoGmax3=(ixGhi3-2*nghostcells)/2+2*nghostcells

    ! ---- positions, and (curvilinear only) the face areas built from them ----
    ! The three "if (ix==ixGlo)" branches fill the lower face of the first
    ! cell in each direction, which the flux update reaches as surfaceC(ix-1,.)
    ! That lower face is just fL of the first cell, which the loop already has.
    ! A Cartesian build has no face areas to fill: its flux update divides by
    ! the uniform rnode spacing instead, so surfaceC is never allocated.
    ! The cell centre is measured from the block's lower corner inside the
    ! mesh, and from its upper corner in the outer ghost layer, so that the
    ! overlapping ghost cells of two neighbouring blocks come out identical to
    ! the last bit.
    ${GPU_PARALLEL_LOOP("collapse(3) private(p1,p2,p3" + (", fL,fR,rc,ds1,rbar" if GEOM != 'Cartesian' else "") + (", uu,tbar" if GEOM == 'spherical' else "") + ")")}$
    do ix3=ixGlo3,ixGhi3
       do ix2=ixGlo2,ixGhi2
          do ix1=ixGlo1,ixGhi1
             if (ix1 <= iup1) then
                p1 = xmin1 + (dble(ix1-nghostcells)-half)*d1
             else
                p1 = xmax1 + (dble(ix1-ixMhi1)-half)*d1
             end if
             if (ix2 <= iup2) then
                p2 = xmin2 + (dble(ix2-nghostcells)-half)*d2
             else
                p2 = xmax2 + (dble(ix2-ixMhi2)-half)*d2
             end if
             if (ix3 <= iup3) then
                p3 = xmin3 + (dble(ix3-nghostcells)-half)*d3
             else
                p3 = xmax3 + (dble(ix3-ixMhi3)-half)*d3
             end if

#:if GEOM == 'Cartesian'
             ! uniform weight in every direction, so the barycentre of a cell
             ! is its midpoint and the logical coordinate is the physical one
             bgeo%x(ix1,ix2,ix3,1,igrid) = p1
             bgeo%x(ix1,ix2,ix3,2,igrid) = p2
             bgeo%x(ix1,ix2,ix3,3,igrid) = p3
#:else
             @:RADIAL_CELL(p1, d1)
  #:if GEOM == 'cylindrical'
             ! 3D cylindrical is (r, z, phi): set_coordinate_system fixes
             ! r_=1, z_=2, phi_=3, so the z and phi faces are named directly.
             ! z and phi carry uniform weight; only r is barycentred.
             bgeo%x(ix1,ix2,ix3,1,igrid) = rbar
             bgeo%x(ix1,ix2,ix3,2,igrid) = p2
             bgeo%x(ix1,ix2,ix3,3,igrid) = p3

             bgeo%surfaceC(ix1,ix2,ix3,1,igrid) = dabs(fR)*d2*d3
             bgeo%surfaceC(ix1,ix2,ix3,2,igrid) = rc*ds1*d3
             bgeo%surfaceC(ix1,ix2,ix3,3,igrid) = ds1*d2
             if (ix1==ixGlo1) bgeo%surfaceC(ixGlo1-1,ix2,ix3,1,igrid) = &
                  dabs(fL)*d2*d3
             ! the z and phi face areas do not depend on the index being
             ! stepped back, so the extra plane repeats the same expression
             if (ix2==ixGlo2) bgeo%surfaceC(ix1,ixGlo2-1,ix3,2,igrid) = rc*ds1*d3
             if (ix3==ixGlo3) bgeo%surfaceC(ix1,ix2,ixGlo3-1,3,igrid) = ds1*d2
  #:else
             @:POLAR_BARYCENTRE(p2, d2)
             bgeo%x(ix1,ix2,ix3,1,igrid) = rbar
             bgeo%x(ix1,ix2,ix3,2,igrid) = tbar
             bgeo%x(ix1,ix2,ix3,3,igrid) = p3

             ! the polar factors stay on the coordinate midpoint p2, not on
             ! tbar: 2*sin(p2)*sin(d2/2) is exactly cos(theta_L) - cos(theta_R),
             ! so these areas and volumes are already exact as written
             bgeo%surfaceC(ix1,ix2,ix3,1,igrid) = fR*fR &
                  *two*dsin(p2)*dsin(half*d2)*d3
             bgeo%surfaceC(ix1,ix2,ix3,2,igrid) = rc*ds1*dsin(p2+half*d2)*d3
             bgeo%surfaceC(ix1,ix2,ix3,3,igrid) = rc*ds1*d2
             if (ix1==ixGlo1) bgeo%surfaceC(ixGlo1-1,ix2,ix3,1,igrid) = &
                  fL*fL*two*dsin(p2)*dsin(half*d2)*d3
             if (ix2==ixGlo2) bgeo%surfaceC(ix1,ixGlo2-1,ix3,2,igrid) = &
                  rc*ds1*dsin(p2-half*d2)*d3
             if (ix3==ixGlo3) bgeo%surfaceC(ix1,ix2,ixGlo3-1,3,igrid) = rc*ds1*d2
  #:endif
#:endif
          end do
       end do
    end do

#:if GEOM != 'Cartesian'
    ! ---- volumes and cell sizes, over the extended range ----
    ! Curvilinear only: in a Cartesian build every one of these is the uniform
    ! rnode spacing, which its kernels read from rnode directly, so none of
    ! dx, dvolume or ds is allocated there.
    ! dx is the extent of the cell in the same units as the matching component
    ! of x, so its radial entry is the physical width ds1, not the logical one.
    ! ds is the physical extent of the cell in each direction, taken through
    ! its volume barycentre, the point x stands for: (dr, rbar dtheta,
    ! rbar sin(theta_bar) dphi), or (dr, dz, rbar dphi). Central differences
    ! of cell values over ds (the source terms' dx) are then physical
    ! derivatives at x, consistent with geometric factors evaluated at x.
    ! It is not the CFL length: setdt takes that from dvolume and surfaceC,
    ! which on an axis is a third below this extent.
    ${GPU_PARALLEL_LOOP("collapse(3) private(e1,e2,fL,fR,rc,ds1,rbar" + (",uu,tbar" if GEOM == 'spherical' else "") + ")")}$
    do ix3=ixGextmin3,ixGextmax3
       do ix2=ixGextmin2,ixGextmax2
          do ix1=ixGextmin1,ixGextmax1
             e1 = xmin1 + (dble(ix1-nghostcells)-half)*d1
             e2 = xmin2 + (dble(ix2-nghostcells)-half)*d2
             @:RADIAL_CELL(e1, d1)

             bgeo%dx(ix1,ix2,ix3,1,igrid) = ds1
             bgeo%dx(ix1,ix2,ix3,2,igrid) = d2
             bgeo%dx(ix1,ix2,ix3,3,igrid) = d3

#:if GEOM == 'cylindrical'
             bgeo%dvolume(ix1,ix2,ix3,igrid) = dabs(rc)*ds1*d2*d3
             bgeo%ds(ix1,ix2,ix3,1,igrid)  = ds1
             bgeo%ds(ix1,ix2,ix3,2,igrid)  = d2
             bgeo%ds(ix1,ix2,ix3,3,igrid)  = rbar*d3
#:else
             bgeo%dvolume(ix1,ix2,ix3,igrid) = (rc*rc+ds1*ds1/12.0d0)*ds1 &
                  *two*dabs(dsin(e2))*dsin(half*d2)*d3
             @:POLAR_BARYCENTRE(e2, d2)
             bgeo%ds(ix1,ix2,ix3,1,igrid)  = ds1
             bgeo%ds(ix1,ix2,ix3,2,igrid)  = rbar*d2
             bgeo%ds(ix1,ix2,ix3,3,igrid)  = rbar*dsin(tbar)*d3
#:endif
          end do
       end do
    end do
#:endif

    ! ---- the one-level-coarser representative ----
    ! Its positions are measured from the lower corner throughout - there is no
    ! neighbouring coarse block whose ghost cells have to match - and its
    ! spacing is doubled, so one loop covers positions, volumes and areas.
    ! As above, only the positions exist in a Cartesian build.
    ${GPU_PARALLEL_LOOP("collapse(3) private(p1,p2,p3" + (", fL,fR,rc,ds1,rbar" if GEOM != 'Cartesian' else "") + (", uu,tbar" if GEOM == 'spherical' else "") + ")")}$
    do ix3=1,ixCoGmax3
       do ix2=1,ixCoGmax2
          do ix1=1,ixCoGmax1
             p1 = xmin1 + (dble(ix1-nghostcells)-half)*c1
             p2 = xmin2 + (dble(ix2-nghostcells)-half)*c2
             p3 = xmin3 + (dble(ix3-nghostcells)-half)*c3

#:if GEOM == 'Cartesian'
             bgeoc%x(ix1,ix2,ix3,1,igrid) = p1
             bgeoc%x(ix1,ix2,ix3,2,igrid) = p2
             bgeoc%x(ix1,ix2,ix3,3,igrid) = p3
#:else
             @:RADIAL_CELL(p1, c1)

             bgeoc%dx(ix1,ix2,ix3,1,igrid) = ds1
             bgeoc%dx(ix1,ix2,ix3,2,igrid) = c2
             bgeoc%dx(ix1,ix2,ix3,3,igrid) = c3
             ! nothing reads the coarse ds today, but leaving it
             ! uninitialised would be a trap for whoever first does
             bgeoc%ds(ix1,ix2,ix3,1,igrid)  = ds1
             bgeoc%ds(ix1,ix2,ix3,2,igrid)  = c2
             bgeoc%ds(ix1,ix2,ix3,3,igrid)  = c3

  #:if GEOM == 'cylindrical'
             bgeoc%x(ix1,ix2,ix3,1,igrid) = rbar
             bgeoc%x(ix1,ix2,ix3,2,igrid) = p2
             bgeoc%x(ix1,ix2,ix3,3,igrid) = p3

             bgeoc%dvolume(ix1,ix2,ix3,igrid)    = dabs(rc)*ds1*c2*c3
             bgeoc%surfaceC(ix1,ix2,ix3,1,igrid) = dabs(fR)*c2*c3
             bgeoc%surfaceC(ix1,ix2,ix3,2,igrid) = rc*ds1*c3
             bgeoc%surfaceC(ix1,ix2,ix3,3,igrid) = ds1*c2
             if (ix1==1) bgeoc%surfaceC(0,ix2,ix3,1,igrid) = dabs(fL)*c2*c3
             if (ix2==1) bgeoc%surfaceC(ix1,0,ix3,2,igrid) = rc*ds1*c3
             if (ix3==1) bgeoc%surfaceC(ix1,ix2,0,3,igrid) = ds1*c2
  #:else
             @:POLAR_BARYCENTRE(p2, c2)
             bgeoc%x(ix1,ix2,ix3,1,igrid) = rbar
             bgeoc%x(ix1,ix2,ix3,2,igrid) = tbar
             bgeoc%x(ix1,ix2,ix3,3,igrid) = p3

             bgeoc%dvolume(ix1,ix2,ix3,igrid) = (rc*rc+ds1*ds1/12.0d0)*ds1 &
                  *two*dabs(dsin(p2))*dsin(half*c2)*c3
             bgeoc%surfaceC(ix1,ix2,ix3,1,igrid) = fR*fR &
                  *two*dsin(p2)*dsin(half*c2)*c3
             bgeoc%surfaceC(ix1,ix2,ix3,2,igrid) = rc*ds1*dsin(p2+half*c2)*c3
             bgeoc%surfaceC(ix1,ix2,ix3,3,igrid) = rc*ds1*c2
             if (ix1==1) bgeoc%surfaceC(0,ix2,ix3,1,igrid) = &
                  fL*fL*two*dsin(p2)*dsin(half*c2)*c3
             if (ix2==1) bgeoc%surfaceC(ix1,0,ix3,2,igrid) = &
                  rc*ds1*dsin(p2-half*c2)*c3
             if (ix3==1) bgeoc%surfaceC(ix1,ix2,0,3,igrid) = rc*ds1*c2
  #:endif
#:endif
          end do
       end do
    end do

    ! Nothing is copied back here. alloc_node runs on every regrid, mostly for
    ! blocks no host routine will look at, so the fetch belongs at the sites
    ! that actually read the geometry: sync_positions_host before host code
    ! that needs ps(igrid)%x, sync_geometry_host before output.

  end subroutine fill_geometry_device

#:if defined('FILL_NWEXTRA_ANALYTIC')
  !> Fill this block's extra w-variables on the device from usr_set_nwextra.
  !>
  !> The `nwextra` variables (registered by var_set_extravar) are not advected,
  !> carry no boundary condition, and here are taken to be analytic functions
  !> of position alone. Rather than exchange them through getbc or interpolate
  !> them in prolongation and coarsening - all of which stop at nwgc - they are
  !> re-derived from the user's usr_set_nwextra in every cell of every block,
  !> the full ixG range with ghost cells included. `alloc_node` is the sole
  !> caller: it runs for every block that comes into existence (a fresh root, a
  !> refined child, a coarsened parent, a load-balanced arrival), right after
  !> fill_geometry_device has written this block's positions, and nothing
  !> overwrites the extra slots afterwards.
  !>
  !> Filling the ghost cells this way is also what lets a build with such a
  !> variable reach the polar axis: bgeo%x in the ghost layer beyond theta=0
  !> (or r=0) carries the mirrored coordinate, so evaluating the user's
  !> analytic field there reproduces on its own the sign flips a vector picks
  !> up across the axis, with no entry in typeboundary and no pole branch in
  !> getbc.
  !>
  !> This flag is set by config_schema.toml's `implies` for phys='ffhd', whose
  !> frozen field b1,b2,b3 is exactly such a variable.
  !>
  !> Runs on the device: bgeo%x and bg(1)%w are both resident for all
  !> max_blocks from initialize_vars, so the kernel indexes them directly.
  !> mod_variables tracks nwextra and, via var_set_extravar, the w indices
  !> iw_extra(1:nwextra) the extra variables actually occupy - this routine
  !> makes no assumption about where in w they live.
  subroutine fill_nwextra_device(igrid)
    use mod_global_parameters
#:if defined('B0SPLIT')
    use mod_usr, only: usr_b0_field, usr_j0_field#{if defined('EQUISPLIT')}#, usr_equilibrium#{endif}#
#:else
    use mod_usr, only: usr_set_nwextra
#:endif

    integer, intent(in) :: igrid

    integer          :: ix1, ix2, ix3, iwx
    ! wx is sized by the compile-time max_nw, not the runtime nwextra: a
    ! variable-length private array in a GPU parallel loop is a fragile
    ! corner across OpenACC compilers. Only wx(1:nwextra) is passed and used.
    double precision :: xloc(1:ndim), wx(max_nw)

    ${GPU_PARALLEL_LOOP("collapse(3) private(xloc, wx, iwx)")}$
    do ix3 = ixGlo3, ixGhi3
       do ix2 = ixGlo2, ixGhi2
          do ix1 = ixGlo1, ixGhi1
             xloc(1:ndim) = bgeo%x(ix1,ix2,ix3,1:ndim,igrid)
#:if defined('B0SPLIT')
             call usr_b0_field(xloc, wx(1:3))
             call usr_j0_field(xloc, wx(4:6))
#:if defined('EQUISPLIT')
             call usr_equilibrium(xloc, wx(7), wx(8))
#:endif
#:else
             call usr_set_nwextra(xloc, wx(1:nwextra))
#:endif
             do iwx = 1, nwextra
                bg(1)%w(ix1,ix2,ix3, iw_extra(iwx), igrid) = wx(iwx)
             end do
          end do
       end do
    end do

  end subroutine fill_nwextra_device
#:endif

#:if defined('B0SPLIT')
  !> Stop unless usr_j0_field is the curl of usr_b0_field and div B0 = 0, at
  !> every cell centre of the starting grid. Both are needed for J0 x B0 to be
  !> the divergence of the B0 B0 stress.
  subroutine check_b0_split()
    use mod_global_parameters
#:if defined('EQUITHERMAL')
    use mod_physics_vars, only: rho0_, p0_
#:endif

    double precision, parameter :: tol = 1.0d-5
    integer          :: iigrid, igrid, ix1, ix2, ix3, idir
    double precision :: xloc(1:ndim), h(1:ndim), err_j, err_div, err_f
    double precision :: ej_mype, ed_mype, ef_mype, et_mype, err(4)

    ej_mype = 0.0d0
    ed_mype = 0.0d0
    ef_mype = 0.0d0
    et_mype = 0.0d0
    ${GPU_PARALLEL_LOOP_GANG("private(igrid) reduction(max:ej_mype,ed_mype,ef_mype,et_mype)")}$
    do iigrid = 1, igridstail
       igrid = igrids(iigrid)
       ${GPU_LOOP_VECTOR("collapse(3) reduction(max:ej_mype,ed_mype,ef_mype,et_mype) private(xloc, h, idir, err_j, err_div, err_f)")}$
       do ix3 = ixMlo3, ixMhi3
          do ix2 = ixMlo2, ixMhi2
             do ix1 = ixMlo1, ixMhi1
                do idir = 1, ndim
                   xloc(idir) = bgeo%x(ix1,ix2,ix3,idir,igrid)
                end do
                h(1) = bgeo%x(ix1+1,ix2,ix3,1,igrid) - xloc(1)
                h(2) = bgeo%x(ix1,ix2+1,ix3,2,igrid) - xloc(2)
                h(3) = bgeo%x(ix1,ix2,ix3+1,3,igrid) - xloc(3)
                call b0_split_error(xloc, h, err_j, err_div)
                ej_mype = max(ej_mype, err_j)
                ed_mype = max(ed_mype, err_div)
#:if defined('EQUISPLIT')
                call equi_split_error(xloc, h, err_f)
                ef_mype = max(ef_mype, err_f)
#:endif
#:if defined('EQUITHERMAL')
                if (min(bg(1)%w(ix1,ix2,ix3,rho0_,igrid), bg(1)%w(ix1,ix2,ix3,p0_,igrid)) <= 0.0d0) &
                   et_mype = 1.0d0
#:endif
             end do
          end do
       end do
    end do

    call MPI_ALLREDUCE([ej_mype, ed_mype, ef_mype, et_mype], err, 4, MPI_DOUBLE_PRECISION, MPI_MAX, &
       icomm, ierrmpi)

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
    if (err(4) > 0.0d0) call mpistop("mhd_equi_thermal: rho0 and p0 must be positive")
  #:if not defined('COOLING') and not defined('HYPERTC')
    if (mype == 0) write(*,'(a)') &
       ' WARNING: mhd_equi_thermal has no effect without cooling or conduction'
  #:endif
#:endif

  end subroutine check_b0_split

  !> Errors of J0 = curl B0 and div B0 = 0 at x, relative to the size of the
  !> field gradients. The derivatives are fourth-order differences of
  !> usr_b0_field over 1 % of the cell size dxc, so they do not see the mesh.
  pure subroutine b0_split_error(x, dxc, err_j, err_div)
    use mod_global_parameters, only: ndim
    use mod_usr, only: usr_b0_field, usr_j0_field
    ${GPU_ROUTINE_SEQ()}$
    double precision, intent(in)  :: x(1:ndim), dxc(1:ndim)
    double precision, intent(out) :: err_j, err_div

    double precision :: b(3), bs(3), j0(3), curl(3)
    double precision :: g(3,3), xs(1:ndim), scl(3), h, div, bmag, gmag, ref, wgt
    integer          :: i, k, n

    ! physical length of a unit step in each coordinate
    scl(1:3) = 1.0d0
#:if GEOM == 'cylindrical'
    scl(3) = x(1)
#:elif GEOM == 'spherical'
    scl(2) = x(1)
    scl(3) = x(1)*sin(x(2))
#:endif

    call usr_b0_field(x, b)
    call usr_j0_field(x, j0)
    bmag = sqrt(b(1)**2 + b(2)**2 + b(3)**2)

    ! g(i,k): derivative of component i along direction k
    gmag = 0.0d0
    ref  = 0.0d0
    do k = 1, 3
       h = 1.0d-2*dxc(k)
       g(1:3,k) = 0.0d0
       ! xs is rebuilt for every point: nvfortran with -Minline gets a reused
       ! xs wrong on the GPU
       do n = -2, 2
          if (n == 0) cycle
          do i = 1, ndim
             xs(i) = x(i)
             if (i == k) xs(i) = x(i) + n*h
          end do
          call usr_b0_field(xs, bs)
          if (abs(n) == 1) wgt = n*8.0d0/12.0d0
          if (abs(n) == 2) wgt = -0.5d0*n/12.0d0
          g(1:3,k) = g(1:3,k) + wgt*bs(1:3)/(h*scl(k))
       end do
       gmag = max(gmag, abs(g(1,k)), abs(g(2,k)), abs(g(3,k)))
       ref = max(ref, bmag/abs(dxc(k)*scl(k)))
    end do

#:if GEOM == 'cylindrical'
    ! (r, z, phi)
    curl(1) = g(2,3) - g(3,2)
    curl(2) = g(3,1) + b(3)/x(1) - g(1,3)
    curl(3) = g(1,2) - g(2,1)
    div     = g(1,1) + b(1)/x(1) + g(2,2) + g(3,3)
    gmag    = max(gmag, bmag/x(1))
#:elif GEOM == 'spherical'
    h       = cos(x(2))/scl(3)
    curl(1) = g(3,2) + h*b(3) - g(2,3)
    curl(2) = g(1,3) - g(3,1) - b(3)/x(1)
    curl(3) = g(2,1) + b(2)/x(1) - g(1,2)
    div     = g(1,1) + 2.0d0*b(1)/x(1) + g(2,2) + h*b(2) + g(3,3)
    gmag    = max(gmag, bmag/x(1), bmag*abs(h))
#:else
    curl(1) = g(3,2) - g(2,3)
    curl(2) = g(1,3) - g(3,1)
    curl(3) = g(2,1) - g(1,2)
    div     = g(1,1) + g(2,2) + g(3,3)
#:endif

    ! the second term covers the round-off of the differences in a uniform field
    ref = max(gmag, abs(j0(1)), abs(j0(2)), abs(j0(3))) + 1.0d-6*ref + tiny(1.0d0)
    err_j   = max(abs(curl(1) - j0(1)), abs(curl(2) - j0(2)), abs(curl(3) - j0(3)))/ref
    err_div = abs(div)/ref

  end subroutine b0_split_error

#:if defined('EQUISPLIT')
  !> Error of -grad p0 + rho0 g + J0 x B0 = 0 at x, relative to the largest of
  !> the three forces; grad p0 is taken as in b0_split_error
  pure subroutine equi_split_error(x, dxc, err_f)
    use mod_global_parameters, only: ndim
    use mod_usr, only: usr_b0_field, usr_j0_field, usr_equilibrium
#:if defined('GRAVITY')
    use mod_usr, only: gravity_field
    use mod_physics_vars, only: nw_phys
#:endif
    ${GPU_ROUTINE_SEQ()}$
    double precision, intent(in)  :: x(1:ndim), dxc(1:ndim)
    double precision, intent(out) :: err_f

    double precision :: b(3), j0(3), jxb(3), xs(1:ndim), scl(3)
    double precision :: rho0, p0, rs, ps, h, gradp, grav, wgt, ref, res
    integer          :: i, k, n
#:if defined('GRAVITY')
    double precision :: w(nw_phys)

    w = 0.0d0
#:endif
    scl(1:3) = 1.0d0
#:if GEOM == 'cylindrical'
    scl(3) = x(1)
#:elif GEOM == 'spherical'
    scl(2) = x(1)
    scl(3) = x(1)*sin(x(2))
#:endif

    call usr_b0_field(x, b)
    call usr_j0_field(x, j0)
    call usr_equilibrium(x, rho0, p0)
    jxb(1) = j0(2)*b(3) - j0(3)*b(2)
    jxb(2) = j0(3)*b(1) - j0(1)*b(3)
    jxb(3) = j0(1)*b(2) - j0(2)*b(1)
#:if GEOM == 'cylindrical'
    ! (r, z, phi) is left-handed
    jxb(1:3) = -jxb(1:3)
#:endif

    ref = tiny(1.0d0)
    res = 0.0d0
    do k = 1, 3
       h     = 1.0d-2*dxc(k)
       gradp = 0.0d0
       do n = -2, 2
          if (n == 0) cycle
          do i = 1, ndim
             xs(i) = x(i)
             if (i == k) xs(i) = x(i) + n*h
          end do
          call usr_equilibrium(xs, rs, ps)
          if (abs(n) == 1) wgt = n*8.0d0/12.0d0
          if (abs(n) == 2) wgt = -0.5d0*n/12.0d0
          gradp = gradp + wgt*ps/(h*scl(k))
       end do
       grav = 0.0d0
#:if defined('GRAVITY')
       grav = rho0*gravity_field(w, x, k)
#:endif
       res = max(res, abs(-gradp + grav + jxb(k)))
       ref = max(ref, abs(gradp), abs(grav), abs(jxb(k)), 1.0d-6*p0/abs(dxc(k)*scl(k)))
    end do
    err_f = res/ref

  end subroutine equi_split_error
#:endif
#:endif

  !> allocate memory to physical state of igrid node
  subroutine alloc_state(igrid, s, ixGmin1,ixGmin2,ixGmin3,ixGmax1,ixGmax2,&
     ixGmax3, alloc_once_for_ps)
    use mod_global_parameters
    type(state) :: s
    integer, intent(in) :: igrid, ixGmin1,ixGmin2,ixGmin3,ixGmax1,ixGmax2,&
       ixGmax3
    logical, intent(in) :: alloc_once_for_ps
    integer             :: ixGsmin1,ixGsmin2,ixGsmin3,ixGsmax1,ixGsmax2,&
       ixGsmax3
  
    !allocate(s%w(ixG^S,1:nw))
    if (s%istep > size(bg)) call mpistop("alloc_state: time level beyond &
       &the nlevel that bg was allocated with (see time_levels)")
    s%w => bg(s%istep)%w(:,:,:,:,igrid)
    s%igrid=igrid
    s%w=0.d0
    s%ixGmin1=ixGmin1;s%ixGmin2=ixGmin2;s%ixGmin3=ixGmin3;s%ixGmax1=ixGmax1
    s%ixGmax2=ixGmax2;s%ixGmax3=ixGmax3;
     ixGsmin1 = ixGmin1-1; ixGsmax1 = ixGmax1; ixGsmin2 = ixGmin2-1
     ixGsmax2 = ixGmax2; ixGsmin3 = ixGmin3-1; ixGsmax3 = ixGmax3
    if(stagger_grid) then
      allocate(s%ws(ixGsmin1:ixGsmax1,ixGsmin2:ixGsmax2,ixGsmin3:ixGsmax3,&
         1:nws))
      s%ws=0.d0
      if(record_electric_field) then
        allocate(s%we(ixGsmin1:ixGsmax1,ixGsmin2:ixGsmax2,ixGsmin3:ixGsmax3,&
           1:nws))
        s%we=0.d0
      end if
      s%ixGsmin1=ixGsmin1;s%ixGsmin2=ixGsmin2;s%ixGsmin3=ixGsmin3
      s%ixGsmax1=ixGsmax1;s%ixGsmax2=ixGsmax2;s%ixGsmax3=ixGsmax3;
    end if
    if(alloc_once_for_ps) then
      ! allocate extra variables for ps state
      if(nw_extra>0) allocate(s%wextra(ixGmin1:ixGmax1,ixGmin2:ixGmax2,&
         ixGmin3:ixGmax3,1:nw_extra))
      ! All of this block's geometry lives in bgeo, one array per quantity for
      ! all blocks; point this block's views at its slice of them.
      call point_at_geometry(s, bgeo, igrid, ixGmin1,ixGmin2,ixGmin3,ixGmax1,&
         ixGmax2,ixGmax3, ixGextmin1,ixGextmin2,ixGextmin3,ixGextmax1,&
         ixGextmax2,ixGextmax3)
      ! allocate physical boundary flag
      allocate(s%is_physical_boundary(2*ndim))
      if(local_timestep) then
        allocate(s%dt(ixGmin1:ixGmax1,ixGmin2:ixGmax2,ixGmin3:ixGmax3))
      endif
  
      if(B0field) then
        allocate(s%B0(ixGmin1:ixGmax1,ixGmin2:ixGmax2,ixGmin3:ixGmax3,1:ndir,&
           0:ndim))
        allocate(s%J0(ixGmin1:ixGmax1,ixGmin2:ixGmax2,ixGmin3:ixGmax3,&
           7-2*ndir:3))
      end if
      if(number_equi_vars > 0) then
        allocate(s%equi_vars(ixGmin1:ixGmax1,ixGmin2:ixGmax2,ixGmin3:ixGmax3,&
           1:number_equi_vars,0:ndim))
      endif
  
      ! allocate space for special values for each block state
      if(phys_trac) then
        ! special_values(1) Tcoff local
        ! special_values(2) Tmax local
        ! special_values(3:2+ndim) Bdir local
        allocate(s%special_values(ndim+2))
      end if
    else
      ! share common info from ps states to save memory
      if(nw_extra>0) s%wextra=>ps(igrid)%wextra
      s%x=>ps(igrid)%x
      s%dx=>ps(igrid)%dx
      s%ds=>ps(igrid)%ds
      s%dvolume=>ps(igrid)%dvolume
      s%surfaceC=>ps(igrid)%surfaceC
      s%is_physical_boundary=>ps(igrid)%is_physical_boundary
      if(B0field) then
        s%B0=>ps(igrid)%B0
        s%J0=>ps(igrid)%J0
      end if
      if(number_equi_vars > 0) then
        s%equi_vars=>ps(igrid)%equi_vars
      endif
      if(phys_trac) s%special_values=>ps(igrid)%special_values
   end if

  end subroutine alloc_state

  !> Point the metric components of state s at block igrid's slice of geo.
  !> Bounds remapping is what keeps the index ranges (which start below 1 for
  !> the face areas, and for the volumes when nghostcells is odd) intact: a
  !> plain pointer assignment would silently rebase them to 1.
  subroutine point_at_geometry(s, geo, igrid, ixGmin1,ixGmin2,ixGmin3,ixGmax1,&
     ixGmax2,ixGmax3, ixGextmin1,ixGextmin2,ixGextmin3,ixGextmax1,ixGextmax2,&
     ixGextmax3)
    use mod_physicaldata, only: state, geo_t
    use mod_global_parameters, only: ndim

    type(state), intent(inout) :: s
    type(geo_t), intent(inout), target :: geo
    integer, intent(in) :: igrid, ixGmin1,ixGmin2,ixGmin3,ixGmax1,ixGmax2,&
       ixGmax3, ixGextmin1,ixGextmin2,ixGextmin3,ixGextmax1,ixGextmax2,&
       ixGextmax3

    s%x(ixGmin1:ixGmax1,ixGmin2:ixGmax2,ixGmin3:ixGmax3,1:ndim) => &
       geo%x(:,:,:,:,igrid)

    ! A Cartesian build allocates nothing but the positions, so the metric
    ! views are left unassociated rather than remapped onto an unallocated
    ! array.  That is deliberate: any host reader that turns out to need one
    ! after all faults here instead of quietly reading nonsense.
#:if GEOM != 'Cartesian'
    s%ds(ixGextmin1:ixGextmax1,ixGextmin2:ixGextmax2,ixGextmin3:ixGextmax3,&
       1:ndim) => geo%ds(:,:,:,:,igrid)
    s%dvolume(ixGextmin1:ixGextmax1,ixGextmin2:ixGextmax2,&
       ixGextmin3:ixGextmax3) => geo%dvolume(:,:,:,igrid)
    s%surfaceC(ixGmin1-1:ixGmax1,ixGmin2-1:ixGmax2,ixGmin3-1:ixGmax3,1:ndim) &
       => geo%surfaceC(:,:,:,:,igrid)
    s%dx(ixGextmin1:ixGextmax1,ixGextmin2:ixGextmax2,ixGextmin3:ixGextmax3,&
       1:ndim) => geo%dx(:,:,:,:,igrid)
#:endif

  end subroutine point_at_geometry

  !> allocate memory to one-level coarser physical state of igrid node
  subroutine alloc_state_coarse(igrid, s, ixGmin1,ixGmin2,ixGmin3,ixGmax1,&
     ixGmax2,ixGmax3)
    use mod_global_parameters
    type(state) :: s
    integer, intent(in) :: igrid, ixGmin1,ixGmin2,ixGmin3,ixGmax1,ixGmax2,&
       ixGmax3
    integer             :: ixGsmin1,ixGsmin2,ixGsmin3,ixGsmax1,ixGsmax2,&
       ixGsmax3
  
!    allocate(s%w(ixGmin1:ixGmax1,ixGmin2:ixGmax2,ixGmin3:ixGmax3,1:nw))
    s%w => bgc(1)%w(:,:,:,:,igrid)


    s%igrid=igrid
    s%w=0.d0
    s%ixGmin1=ixGmin1;s%ixGmin2=ixGmin2;s%ixGmin3=ixGmin3;s%ixGmax1=ixGmax1
    s%ixGmax2=ixGmax2;s%ixGmax3=ixGmax3;
     ixGsmin1 = ixGmin1-1; ixGsmax1 = ixGmax1; ixGsmin2 = ixGmin2-1
     ixGsmax2 = ixGmax2; ixGsmin3 = ixGmin3-1; ixGsmax3 = ixGmax3
    if(stagger_grid) then
      allocate(s%ws(ixGsmin1:ixGsmax1,ixGsmin2:ixGsmax2,ixGsmin3:ixGsmax3,&
         1:nws))
      s%ws=0.d0
      s%ixGsmin1=ixGsmin1;s%ixGsmin2=ixGsmin2;s%ixGsmin3=ixGsmin3
      s%ixGsmax1=ixGsmax1;s%ixGsmax2=ixGsmax2;s%ixGsmax3=ixGsmax3;
    end if
    if(B0fieldAllocCoarse) then
      allocate(s%B0(ixGmin1:ixGmax1,ixGmin2:ixGmax2,ixGmin3:ixGmax3,1:ndir,&
         0:ndim))
    end if
    ! coarse representatives take their geometry from bgeoc, see alloc_state;
    ! they need no extra layer, so their "extended" range is just ixG
    call point_at_geometry(s, bgeoc, igrid, ixGmin1,ixGmin2,ixGmin3,ixGmax1,&
       ixGmax2,ixGmax3, ixGmin1,ixGmin2,ixGmin3,ixGmax1,ixGmax2,ixGmax3)
    ! allocate physical boundary flag
    allocate(s%is_physical_boundary(2*ndim))

  end subroutine alloc_state_coarse

  subroutine dealloc_state(igrid, s,dealloc_x)
    use mod_global_parameters
    integer, intent(in) :: igrid
    type(state) :: s
    logical, intent(in) :: dealloc_x
  
    deallocate(s%w)
    if(stagger_grid) then
      deallocate(s%ws)
      if(record_electric_field) deallocate(s%we)
    end if
    if(dealloc_x) then
      if(nw_extra>0) deallocate(s%wextra)
      ! the geometry in bgeo outlives the block, only drop the views on it
      nullify(s%x,s%ds,s%dvolume,s%surfaceC,s%dx)
      deallocate(s%is_physical_boundary)
      if(B0field) then
        deallocate(s%B0)
        deallocate(s%J0)
      end if
      if(number_equi_vars > 0) then
        deallocate(s%equi_vars)
      end if
    else
      nullify(s%x,s%dx,s%ds,s%dvolume,s%surfaceC)
      nullify(s%is_physical_boundary)
      if(B0field) nullify(s%B0,s%J0)
      if(number_equi_vars > 0) then
        nullify(s%equi_vars)
      end if
      if(nw_extra>0) nullify(s%wextra)
    end if
  end subroutine dealloc_state
  
  subroutine dealloc_state_coarse(igrid, s)
    use mod_global_parameters
    integer, intent(in) :: igrid
    type(state) :: s
  
    deallocate(s%w)
    if(stagger_grid) then
      deallocate(s%ws)
    end if
    if(B0fieldAllocCoarse) then
      deallocate(s%B0)
    end if
    ! the geometry in bgeoc outlives the block, only drop the views on it
    nullify(s%x,s%ds,s%dvolume,s%surfaceC,s%dx)
    deallocate(s%is_physical_boundary)
  end subroutine dealloc_state_coarse
  
  subroutine dealloc_node(igrid)
    use mod_global_parameters

    integer, intent(in) :: igrid

    integer :: k
    type(state), dimension(:), pointer, contiguous :: psk

    if (igrid==0) then
       call mpistop("trying to delete a non-existing grid in dealloc_node")
    end if
  
    call dealloc_state(igrid, ps(igrid),.true.)
    call dealloc_state_coarse(igrid, psc(igrid))
    if(.not.convert) then
      do k = 2, nlevel
        psk => ps_level(k)
        call dealloc_state(igrid, psk(igrid),.false.)
      end do
    end if
  
  end subroutine dealloc_node

end module mod_amr_solution_node
