#:mute
#:include "../mod_gpu_directives.fpp"
#:endmute
module mod_errest
  use mod_comm_lib, only: mpistop
  implicit none
  private

  public :: errest, forcedrefine_grid_io

contains

  !> Do all local error estimation which determines (de)refinement
  subroutine errest
    use mod_forest, only: refine, coarsen
    use mod_global_parameters

    if (igridstail==0) return

    select case (refine_criterion)
    case (1)
       ! all refinement solely based on user routine usr_refine_grid
    case (3)
       ! Error estimation is based on Lohner's scheme
       call lohner_grid()
    case default
       call mpistop("Unknown error estimator")
    end select

    if ( refine_usr ) then
       call forcedrefine_grid()
    end if

    ${GPU_UPDATE_HOST("refine, coarsen")}$

  end subroutine errest

#:if defined('B0SPLIT')
#! As upstream, the criterion sees the total field and its energy
#:set EB0 = lambda i, k: 'bg(1)%w({0}, b0_+{1}, igrid)*(0.5d0*bg(1)%w({0}, b0_+{1}, igrid)+bg(1)%w({0}, iw_mag({2}), igrid))'.format(i, k, k+1)
#:set WTOT = lambda i: '(bg(1)%w(' + i + ', iflag, igrid)+fbg*bg(1)%w(' + i + ', ibg, igrid)+febg*(' + '+'.join(EB0(i, k) for k in range(3)) + '))'
#:else
#:set WTOT = lambda i: 'bg(1)%w(' + i + ', iflag, igrid)'
#:endif
  subroutine lohner_grid()
    use mod_forest, only: coarsen, refine
    use mod_global_parameters
#:if defined('B0SPLIT')
    use mod_physics_vars, only: b0_
#:endif

    integer                            :: igrid, iigrid
    integer                            :: iflag, idims1, idims2, level
    integer                            :: ix1, ix2, ix3
    double precision                   :: threshold, error, numerator, denominator
    logical                            :: refineflag, coarsenflag
    double precision, parameter        :: epsilon=1.0d-6
#:if defined('B0SPLIT')
    integer                            :: ibg
    double precision                   :: fbg, febg
#:endif

    ${GPU_PARALLEL_LOOP_GANG("private(igrid,level,threshold,refineflag,coarsenflag)")}$
    do iigrid=1,igridstail; igrid=igrids(iigrid);

      level       = node(plevel_,igrid)
      threshold   = refine_threshold(level)

      refineflag  = .false.
      coarsenflag = .true.
      ${GPU_LOOP_VECTOR("collapse(3) reduction(.or.:refineflag) reduction(.and.:coarsenflag) private(error,numerator,denominator,iflag,idims1,idims2" + (",ibg,fbg,febg)" if defined('B0SPLIT') else ")"))}$
      do ix3 = ixMlo3, ixMhi3
         do ix2 = ixMlo2, ixMhi2
            do ix1 = ixMlo1, ixMhi1

               error = zero
               ${GPU_LOOP_SEQ()}$
               do iflag = 1, nw
                  if(w_refine_weight(iflag)==0.d0) cycle
#:if defined('B0SPLIT')
                  ibg  = iflag
                  fbg  = 0.0d0
                  febg = 0.0d0
                  if (iflag >= iw_mag(1) .and. iflag <= iw_mag(3)) then
                     ibg = b0_ + iflag - iw_mag(1)
                     fbg = 1.0d0
                  else if (iflag == iw_e) then
                     febg = 1.0d0
                  end if
#:endif

                  numerator   = zero
                  denominator = zero
                  ${GPU_LOOP_SEQ()}$
                  do idims1 = 1, ndim
                     do idims2 = 1, ndim

                        numerator = numerator + &
                             ( &
                             ( ${WTOT('ix1+kr(1,idims2)+kr(1,idims1), ix2+kr(2,idims2)+kr(2,idims1), ix3+kr(3,idims2)+kr(3,idims1)')}$    &
                             - ${WTOT('ix1-kr(1,idims2)+kr(1,idims1), ix2-kr(2,idims2)+kr(2,idims1), ix3-kr(3,idims2)+kr(3,idims1)')}$ )  &
                             - &
                             ( ${WTOT('ix1+kr(1,idims2)-kr(1,idims1), ix2+kr(2,idims2)-kr(2,idims1), ix3+kr(3,idims2)-kr(3,idims1)')}$    &
                             - ${WTOT('ix1-kr(1,idims2)-kr(1,idims1), ix2-kr(2,idims2)-kr(2,idims1), ix3-kr(3,idims2)-kr(3,idims1)')}$ )  &
                             )**2

                        denominator = denominator + &
                             ( &
                             abs( &
                             ${WTOT('ix1+2*kr(1,idims1), ix2+2*kr(2,idims1), ix3+2*kr(3,idims1)')}$ &
                             - ${WTOT('ix1, ix2, ix3')}$ &
                             ) &
                             + abs( &
                             ${WTOT('ix1, ix2, ix3')}$ &
                             - ${WTOT('ix1-2*kr(1,idims1), ix2-2*kr(2,idims1), ix3-2*kr(3,idims1)')}$ &
                             ) &
                             + amr_wavefilter(level) * ( &
                             ( abs( ${WTOT('ix1+kr(1,idims1)+kr(1,idims2), ix2+kr(2,idims1)+kr(2,idims2), ix3+kr(3,idims1)+kr(3,idims2)')}$ )   &
                             + abs( ${WTOT('ix1-kr(1,idims1)+kr(1,idims2), ix2-kr(2,idims1)+kr(2,idims2), ix3-kr(3,idims1)+kr(3,idims2)')}$ ) ) &
                             + &
                             ( abs( ${WTOT('ix1+kr(1,idims1)-kr(1,idims2), ix2+kr(2,idims1)-kr(2,idims2), ix3+kr(3,idims1)-kr(3,idims2)')}$ )   &
                             + abs( ${WTOT('ix1-kr(1,idims1)-kr(1,idims2), ix2-kr(2,idims1)-kr(2,idims2), ix3-kr(3,idims1)-kr(3,idims2)')}$ ) ) &
                             ) &
                             )**2
                     end do
                  end do

                  error = error + w_refine_weight(iflag) * sqrt( numerator / max( denominator, epsilon ) )

               end do

               if (error > threshold) then
                  refineflag = .true.
               end if
               if (error > derefine_ratio(level) * threshold) then
                  coarsenflag = .false.
               end if

            end do
         end do
      end do

      if (refineflag .and. level < refine_max_level) refine(igrid,mype)=.true.
      if (coarsenflag .and. level > 1) coarsen(igrid,mype)=.true.

    end do

  end subroutine lohner_grid

  subroutine forcedrefine_grid()
    #:if defined('REFINE_USR')
    use mod_usr, only: usr_refine_grid
    #:endif
    use mod_forest, only: coarsen, refine
    use mod_physics_vars, only: nw_phys
    use mod_global_parameters

    integer :: igrid, iigrid
    integer :: level
    logical :: refineflag, coarsenflag, norefineflag, nocoarsenflag
    double precision :: qt
    integer :: ix1, ix2, ix3
    logical :: rf, cf, nrf, ncf
    double precision :: wloc(1:nw_phys), xloc(1:ndim)

    if (time_advance) then
       qt=global_time+dt
    else
       qt=global_time
    end if

    ${GPU_PARALLEL_LOOP_GANG("private(igrid,level,refineflag,coarsenflag,norefineflag,nocoarsenflag)")}$
    do iigrid=1,igridstail; igrid=igrids(iigrid);

       level=node(plevel_,igrid)

       refineflag = .false.
       coarsenflag = .true.
       norefineflag = .true.
       nocoarsenflag = .false.

#:if defined('REFINE_USR')
       ! the user rule sets per-cell flags
       ${GPU_LOOP_VECTOR("collapse(3) private(rf, cf, nrf, ncf, wloc, xloc) reduction(.or.:refineflag) reduction(.and.:coarsenflag) reduction(.and.:norefineflag) reduction(.or.:nocoarsenflag)")}$
       do ix3 = ixMlo3, ixMhi3
          do ix2 = ixMlo2, ixMhi2
             do ix1 = ixMlo1, ixMhi1
                rf = .false.
                cf = .true.
                nrf = .true.
                ncf = .false.
                ! Copy into fixed-size private arrays: passing the strided
                ! sections directly makes the compiler malloc a temporary on
                ! the device heap for every cell.
                wloc = bg(1)%w(ix1, ix2, ix3, 1:nw_phys, igrid)
                xloc = bgeo%x(ix1, ix2, ix3, 1:ndim, igrid)
                call usr_refine_grid(level, qt, wloc, xloc, rf, cf, nrf, ncf)
                refineflag = refineflag .or. rf
                coarsenflag = coarsenflag .and. cf
                norefineflag = norefineflag .and. nrf
                nocoarsenflag = nocoarsenflag .or. ncf
             end do
          end do
       end do
#:endif

       if (coarsenflag) then
          if (level>1) then
             refine(igrid,mype)=.false.
             coarsen(igrid,mype)=.true.
          else
             refine(igrid,mype)=.false.
             coarsen(igrid,mype)=.false.
          end if
       end if

       if (nocoarsenflag) then
          coarsen(igrid,mype)=.false.
       end if

       if (refineflag) then
          if (level<refine_max_level) then
             refine(igrid,mype)=.true.
             coarsen(igrid,mype)=.false.
          else
             refine(igrid,mype)=.false.
             coarsen(igrid,mype)=.false.
          end if
       end if

       if (norefineflag) then
         refine(igrid,mype)=.false.
       end if

    end do
  end subroutine forcedrefine_grid

  subroutine forcedrefine_grid_io(igrid,w)
    use mod_forest, only: coarsen, refine
    use mod_global_parameters

    integer, intent(in)          :: igrid
    double precision, intent(in) :: w(ixGlo1:ixGhi1,ixGlo2:ixGhi2,&
       ixGlo3:ixGhi3,nw)

    integer                   :: level, my_levmin, my_levmax
    logical, dimension(ixGlo1:ixGhi1,ixGlo2:ixGhi2,&
       ixGlo3:ixGhi3) :: refineflag

    level=node(plevel_,igrid)

    if (level_io > 0) then
       my_levmin = level_io
       my_levmax = level_io
    else
       my_levmin = max(1,level_io_min)
       my_levmax = min(refine_max_level,level_io_max)
    end if

    if (level>my_levmax) then
      refine(igrid,mype)=.false.
      coarsen(igrid,mype)=.true.
    elseif (level<my_levmin) then
      refine(igrid,mype)=.true.
      coarsen(igrid,mype)=.false.
    end if

    if (level==my_levmin .or. level==my_levmax) then
      refine(igrid,mype)=.false.
      coarsen(igrid,mype)=.false.
    end if

    if(refine(igrid,mype).and.level>=refine_max_level)refine(igrid,&
       mype)=.false.
    if(coarsen(igrid,mype).and.level<=1)coarsen(igrid,mype)=.false.

  end subroutine forcedrefine_grid_io

end module mod_errest
