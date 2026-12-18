#:mute
#:include "../mod_gpu_directives.fpp"
#:endmute
#! Background splitting for mhd (mhd_b0_split): B = B0(x) + B1 with a static
#! B0. The grid holds B1 and e1 = p/(gamma-1) + rho v^2/2 + B1^2/2.
#!
#! This file is included after mod_mhd_templates.fpp and replaces some of its
#! routines. The ordinary routine stays available as mhd_<name>.
#:if PHYS == 'mhd' and defined('B0SPLIT')

#:set NW_STATIC = 6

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

#:endif
