!----------------------------------------------------------------------------
! This file is part of UCLALES.
!
! UCLALES is free software; you can redistribute it and/or modify
! it under the terms of the GNU General Public License as published by
! the Free Software Foundation; either version 3 of the License, or
! (at your option) any later version.
!
! UCLALES is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
! GNU General Public License for more details.
!
! You should have received a copy of the GNU General Public License
! along with this program.  If not, see <http://www.gnu.org/licenses/>.
!
! Copyright 1999-2007, Bjorn B. Stevens, Dep't Atmos and Ocean Sci, UCLA
!----------------------------------------------------------------------------
!
program ucla_les

  use mpi_interface, ONLY : myid

  implicit none

  real :: t1, t2

  call cpu_time(t1)
  call driver
  call cpu_time(t2)

  if (myid == 0) THEN
    print "(/,' ',49('-')/,' ',A16,F10.1,' s')", '  Execution time: ', t2-t1
    stop ' ..... Normal termination'
  ENDIF

contains

  !----------------------------------------------------------------------
  ! Subroutine Driver:  This is the main program driver.  It calls routines
  ! to read the model initialization file, and configure memory and pointes.
  ! It also calls the routines which initialize the model and timestep it.
  !
  subroutine driver

    use grid, only          : define_grid, define_vars, level, lev_sb, nxp, nyp, nzp, nxpart
    use init, only          : initialize
    use step, only          : stepper,cntlat,strtim
    use mpi_interface, only : init_mpi, define_decomp,                    &
         init_alltoall_reorder, appl_finalize
    USE mcrp_ice, ONLY : init_micro_ice
    USE mo_salsa_init, ONLY : define_salsa, salsa_initialize

    implicit none

    integer ierror

    call init_mpi

    call define_parm

    IF (level >= 4) CALL define_salsa(level) ! Read SALSA namelist etc.

    IF (level >= 4) CALL salsa_initialize(cntlat,strtim)

    IF (level == 0) CALL init_micro_ice(lev_sb) ! Read SB namelist

    call define_decomp(nxp, nyp, nxpart)

    call define_grid

    call init_alltoall_reorder(nxp, nyp, nzp)

    call define_vars

    call initialize

    call stepper

    call appl_finalize(ierror)

    return
  end subroutine driver

  !
  ! ----------------------------------------------------------------------
  ! Subroutine Read_nl: Driver for reading model namelist
  !
  subroutine define_parm

    use sgsm, only : csx, prndtl
    use srfc, only : isfctyp, zrough, zrough_t, ubmin, dthcon, drtcon, &
                    wtrChlA, ifPOCadd, wtrIsop, wtrMtrp, ssa_param
    use step, only : timmax, istpfl, corflg, frqanl, anl_start, frqhis, frqrst, &
         strtim, cntlat, lsvarflg
    use grid, only : deltaz, deltay, deltax, nzp, nyp, nxp, nxpart, &
         dtlong, dzrat,dzmax, th00, umean, vmean, isgstyp, naddsc, addscnme, level, lev_sb, &
         filprf, expnme, iradtyp, igrdtyp, nfpt, distim, spongeinit, runtype, CCN, &
         prog_cloud, ntot, dpg, sigmag, kappa, &
         Tspinup, sst, sed_aero, sed_cloud, sed_precp, sed_ice, &
         nudge_theta, nudge_theta_time, nudge_theta_zmin, nudge_theta_zmax, nudge_theta_tau, &
         nudge_rv, nudge_rv_time, nudge_rv_zmin, nudge_rv_zmax, nudge_rv_tau,  &
         nudge_u, nudge_u_time, nudge_u_zmin, nudge_u_zmax, nudge_u_tau,  &
         nudge_v, nudge_v_time, nudge_v_zmin, nudge_v_zmax, nudge_v_tau,  &
         nudge_ccn, nudge_ccn_time, nudge_ccn_zmin, nudge_ccn_zmax, nudge_ccn_tau, &
         no_b_bins, no_prog_cld, no_prog_prc, no_prog_ice, no_prog_snw, &
         anl_include, anl_exclude, out_an_list, parallel, defl_level, &
         user_an_list, ifSeaSpray, ifSeaVOC, sea_tspinup,   &
         zrand, zrndamp, zrndampq, zrandnorm, zrandopt
    use init, only : us, vs, ts, rts, ps, hs, ipsflg, itsflg,iseed, hfilin, sound_in_file
    use stat, only : ssam_intvl, savg_intvl, csflg, cs_start, cs_include, cs_exclude, &
         ps_include, ps_exclude, ts_include, ts_exclude, out_cs_list, out_ps_list, out_ts_list, &
         user_cs_list, user_ps_list, user_ts_list, wbinlim
    USE forc, ONLY : case_name, sfc_albedo, RadPrecipBins, RadSnowBins, &
         div, zmaxdiv, xka, fr0, fr1, alpha, rc_limit, rt_limit
    USE radiation, ONLY : radsounding, useMcICA, RadNewSetup, radsounding_pmax, &
         RadConstSZA, rad_lwp, rad_reff, rad_nlev, rad_iwp, rad_ieff, rad_ilev
    use modcross, only : frqcross, lcross, lxy, lxz, lyz, xcross, ycross, zcross, crossvars
    use mpi_interface, only : myid, appl_abort

    implicit none

    namelist /model/  &
         expnme    ,       & ! experiment name
         nxpart    ,       & ! whether partition in x direction?
         naddsc    ,       & ! Number of additional scalars
         addscnme  ,       & ! Input file name for initializing additional scalars
         savg_intvl,       & ! output statistics frequency
         ssam_intvl,       & ! integral accumulate/ts print frequency
         csflg, cs_start,  & ! Column statistics flag and time to start saving data
         corflg , cntlat , & ! coriolis flag
         nfpt   , distim , & ! rayleigh friction points, dissipation time
         spongeinit      , & ! sponge back to initial profile or bulk values
         level  , lev_sb, CCN, & ! Microphysical model, Number of CCN per kg of air
         prog_cloud, ntot, dpg, sigmag, kappa, & ! Aerosol description for prognostic clouds
         iseed  , zrand  , zrndamp, zrndampq, zrandnorm, zrandopt, & ! random seed
         nxp    , nyp    , nzp   ,  & ! number of x, y, z points
         deltax , deltay , deltaz , & ! delta x, y, z (meters)
         dzrat  , dzmax  , igrdtyp, & ! stretched grid parameters
         timmax , dtlong , istpfl , & ! timestep control
         runtype, hfilin , filprf , & ! type of run (INITIAL or HISTORY)
         frqhis , frqanl , frqrst , & ! freq of history/anal/restart writes
         anl_start,                 & ! time to start saving analysis files
         frqcross, lcross,          & ! cross section frequency and master flag
         crossvars,                 & ! list of variables
         lxy, lxz, lyz,             & ! flags for x-y, x-z and y-z cross sections
         zcross, ycross, xcross,    & ! fixed coordinate(s) for cross sections
         parallel, defl_level,      & ! Parallel IO for analysis, cross section and column outputs, and optional compression
         iradtyp, strtim ,          & ! radiation type flag
         isfctyp, ubmin  , zrough , & ! surface parameterization type
         zrough_t,                  & ! temperature roughness height
         ifSeaSpray, ifSeaVOC,      & ! marine emissions
         sea_tspinup,               & ! spinup time for marine emissions
         wtrChlA, ifPOCadd,         & ! chlorophyll alpha sea surface concentrations, if organic fraction is additive
         wtrIsop, wtrMtrp,          & ! sea surface concentrations of isoprene and monoterpenes
         ssa_param,                 & ! option for sea-spray aerosol source function parameterization
         sst    , dthcon , drtcon , & ! SSTs, surface flx parameters
         isgstyp, csx    , prndtl , & ! SGS model type, parameters
         ipsflg , itsflg ,          & ! sounding flags
         sound_in_file,             & ! sounding input file name
         hs     , ps     , ts    ,  & ! sounding heights, pressure, temperature
         us     , vs     , rts   ,  & ! sounding E/W winds, water vapor
         umean  , vmean  , th00,    & ! gallilean E/W wind, basic state
         Tspinup,                   & ! Length of spinup period in seconds
         nudge_theta, nudge_theta_time, nudge_theta_zmin, nudge_theta_zmax, nudge_theta_tau, & ! Temperature nudging
         nudge_rv, nudge_rv_time, nudge_rv_zmin, nudge_rv_zmax, nudge_rv_tau, & ! Water vapor mixing ratio nudging
         nudge_u, nudge_u_time, nudge_u_zmin, nudge_u_zmax, nudge_u_tau, & ! Horizontal wind nudging
         nudge_v, nudge_v_time, nudge_v_zmin, nudge_v_zmax, nudge_v_tau, & ! Horizontal wind nudging
         nudge_ccn, nudge_ccn_time, nudge_ccn_zmin, nudge_ccn_zmax, nudge_ccn_tau, & ! Aerosol number concentration nudging
         radsounding, case_name, & ! Name of the radiation sounding file and case name
         lsvarflg,               & ! Read large scale forcings from external data files
         div, zmaxdiv,           & ! Divergence and maximum altitude
         xka, fr0, fr1, alpha,   & ! Parameters for GCSS radiation
         rc_limit, rt_limit,     & ! Inversion height thresholds for GCSS radiation
         sfc_albedo,         & ! Surface albedo
         useMcICA,           & ! Use the Monte Carlo Independent Column Approximation method (T/F)
         RadNewSetup,        & ! use the new radiation setup method (T/F),
         radsounding_pmax,   & ! optional pressure limit (hPa) for radiation soundings
         RadPrecipBins,      & ! add precipitation bins to cloud water (0, 1, 2, 3,...)
         RadSnowBins,        & ! add snow bins to cloud ice (0, 1, 2, 3,...)
         RadConstSZA,        & ! Optional fixed solar zenith angle for radiation (values between -180.0 and 180.0 degrees)
         rad_lwp, rad_reff, rad_nlev, & ! Optional liquid clouds above the LES domain
         rad_iwp, rad_ieff, rad_ilev, & ! Optional ice clouds above the LES domain
         sed_aero, sed_cloud, sed_precp, sed_ice, & ! Sedimentation (T/F)
         no_b_bins,          & ! no prognostic b-bins for aerosol, cloud or ice (level 4 or 5)
         no_prog_cld,        & ! no prognostic cloud (level 4 or 5)
         no_prog_prc,        & ! no prognostic rain (level 4 or 5)
         no_prog_ice,        & ! ... or ice (level 5)
         no_prog_snw,        & ! ... or snow (level 5)
         out_an_list,        & ! Output statistics about selected LES and microphysical processes - 4D analysis files
         out_cs_list,        & ! - column statistics
         out_ps_list,        & ! - profile statistics
         out_ts_list,        & ! - time series statistics
         anl_include, anl_exclude, & ! Include and exclude list for analysis outputs
         cs_include, cs_exclude,   & ! - column statistics
         ps_include, ps_exclude,   & ! - profile statistics
         ts_include, ts_exclude,   & ! - time series statistics
         user_an_list,       & ! User-defined outputs, 4D analysis files
         user_cs_list,       & ! - column statistics
         user_ps_list,       & ! - profile statistics
         user_ts_list,       & ! - time series statistics
         wbinlim               ! Vertical velocity bins
    !
    ! read namelist from specified file
    !
    open  (1,status='old',file='NAMELIST')
    read  (1, nml=model)
    close (1)

    ! The default history file is the same as the default restart file (*.rst)
    if (runtype == 'HISTORY' .AND. LEN_TRIM(hfilin)==0) hfilin=TRIM(filprf)//'.rst'

    !
    ! write file variable control to standard output
    !
    if (myid == 0) then
       if (runtype == 'HISTORY') then
          write (*,601) expnme, hfilin, timmax
       else
          write (*,600) expnme, timmax
       end if
       write (*,602) filprf, frqhis, frqrst, frqanl, Tspinup
       !
       ! do some cursory error checking in namelist variables
       !

       if (min(nxp,nyp) < 5) then
          if (myid == 0) print *, '  ABORTING: min(nxp,nyp) must be > 4.'
          call appl_abort(0)
       endif

       if (nzp < 3 ) then
          if (myid == 0) print *, '  ABORTING: nzp must be > 2 '
          call appl_abort(0)
       endif

       if (cntlat < -90. .or. cntlat > 90.) then
          if (myid == 0) print *, '  ABORTING: central latitude out of bounds.'
          call appl_abort(0)
       endif
    end if

600 format(//' ',49('-')/,' ',/,'  Initial Experiment: ',A50 &
         /,'  Final Time:         ',F8.1,' s'              )
601 format(//' ',49('-')/,' ',/,'  Restart Experiment: ',A50 &
         /,'  Restart File: ',A30,                           &
         /,'  Final Time: ',F10.1,' s'              )
602 format('  Output File Stem:   ',A50                      &
         /,'  History Frequency:  ',F7.1,                    &
         /,'  Restart Frequency:  ',F7.1,                    &
         /,'  Analysis Frequency: ',F7.1,                    &
         /,'  Model spinup period: ',F7.1)

    return
  end subroutine define_parm

end program ucla_les

