!========================================================================
!========= Biome Ecological strategy simulator (BiomeE) =================
!=======================   Main program   ===============================
!========================== 12-30-2019 ==================================
!========================================================================
!
! This work was financially supported by US Forest Service and Princeton
! Environment Institute. The technical details of this model can be found
! in:
!
! Weng, E., Dybzinski, R., Farrior, C. E., and Pacala, S. W.: Competition
! alters predicted forest carbon cycle responses to nitrogen availability
! and elevated CO2: simulations using an explicitly competitive, game-
! theoretic vegetation demographic model, Biogeosciences, 16, 4577–4599,
! https://doi.org/10.5194/bg-16-4577-2019, 2019.
!
! Weng, E. S., Farrior, C. E., Dybzinski, R., Pacala, S. W., 2017.
! Predicting vegetation type through physiological and environmental
! interactions with leaf traits: evergreen and deciduous forests in an
! earth system modeling framework. Global Change Biology,
! doi: 10.1111/gcb.13542.
!
! Weng, E. S., Malyshev, S., Lichstein, J. W., Farrior, C. E.,
! Dybzinski, R., Zhang, T., Shevliakova, E., Pacala, S. W., 2015.
! Scaling from individual trees to forests in an Earth system modeling
! framework using a mathematically tractable model of height-structured
! competition. Biogeosciences, 12: 2655–2694, doi:10.5194/bg-12-2655-2015.
!
!
! Contact Ensheng Weng (wengensheng@gmail.com) for questions.
!
! (Lase updated 12/30/2017, 07/24/2022, 01/03/2023)
!========================================================================

!------------------------------------------------------------------------
! Processes included in this simulator are:
!     Photosynthesis, transpiration, plant respiration, Plant hydraulics
!     Plant growth: Allometry and allocation; Phenology
!     Demography: Reproduction, Mortality
!     Population dynamics
!     Soil respiration, Soil C-N dynamics
!     Soil water dynamics: soil surface evaporation, infiltration, runoff
!
!----------------------------- END ----------------------------------

!---------------
module BiomeE_mod
  use datatypes
  use model_utils
  use io_mod
  use esdvm
  use restart_mod
#ifdef DO_ANIMAL
  use animal_mod
#endif

  implicit none
  private

  ! ------ public subroutines ---------
  public :: BiomeE_main

  contains

!================== BiomeE Driver ===========================================
  subroutine BiomeE_main() ! Weng 03/20/2023, main BiomeE module
    implicit none

    call BiomeE_initialization()
    call BiomeE_run()
    call BiomeE_end()
  end subroutine BiomeE_main

!----------------------------------------------------------------------------
  subroutine BiomeE_initialization()
    ! Weng 08/08/2022, for model initialization
    implicit none
    type(vegn_tile_type), pointer :: vegn => NULL()
    type(vegn_tile_type), pointer :: pveg => NULL()
    integer :: i, n_cycles

#ifdef HistCO2
    hist_yrs = Max(CO2_yr1 - CO2_yr0, 0) + 1 ! inclusive of both end years
    n_cycles = ceiling(real(spin_yrs)/real(data_yrs))
    spin_yrs = n_cycles * data_yrs
    model_run_years = max(spin_yrs + hist_yrs + post_yrs, model_run_years)
#endif

    ! Setup total days of model run (forcing data have been read in)
    n_cycles = ceiling(real(model_run_years)/real(data_yrs))
    totdays  = n_cycles * data_days
    totyears = n_cycles * data_yrs
    if(output_days > 0)then
      skipped_days = totdays - output_days
    else
      skipped_days = totdays - data_days
    endif

    ! ------ Land grid, vegetation tiles, and plant cohorts ------
    allocate(land)
    land%nTiles = 0

    ! Initial PFTs and cohort settings: needed in both cases. For a restart they are
    ! used to reset the vegetation ("zero cohorts") and, with the initial cohorts
    ! (initialCC) read from the restart file, to recover missing PFTs.
#ifdef DO_Climate_VEG
    ! Update init_cohort_* arrays, 09/09/2025
    call Climate_envelope_vars(forcingData,steps_per_day)
    call Set_PFTs_from_Data()
#endif
    if(init_cohort_Indiv(1)<0.0) &
    call Assign_Std_Cohorts (init_cohort_sps,init_cohort_N)
#ifdef DO_ANIMAL
    call initialize_AFT_pars()   ! populate aftdata(:) from aft_* module arrays
#endif

    if (do_restart_read) then
      ! ---- Restore full model state from restart file ----
      call read_restart(land)
      ! Keep the cohort IDs unique: new cohorts get IDs above the existing ones
      MaxCohortID = 0
      vegn => land%firstVegn
      do while (associated(vegn))
        if (vegn%n_cohorts > 0) MaxCohortID = max(MaxCohortID, maxval(vegn%cohorts(1:vegn%n_cohorts)%ccID))
        vegn => vegn%next
      enddo
      ! Rebuild canopy layers and zero flux accumulators
      vegn => land%firstVegn
      do while (associated(vegn))
        call vegn_RelayerCohorts(vegn)
        call vegn_sum_tile(vegn)
        call Zero_diagnostics(vegn)
        vegn => vegn%next
      enddo
    else
      ! ---- Original (spin-up) initialization path ----

      do i =1, N_VegTile
        allocate(vegn)
        call initialize_vegn_tile(vegn)
#ifdef DO_ANIMAL
        call initialize_ani_tile(vegn) ! allocate and init animal cohorts
#endif
        call Zero_diagnostics(vegn)
        vegn%Tc_pheno = forcingData(1)%Tair
        vegn%tileID = i
        land%nTiles = land%nTiles + 1
        if(i==1)then
          land%firstVegn => vegn
          pveg => vegn
        else
          pveg%next => vegn
          vegn%prev => pveg
          pveg      => vegn
        endif
        vegn => NULL()
      enddo
      vegn => land%firstVegn
      pveg => NULL()

    endif ! do_restart_read

    ! ------ Start a new random number series ------
    call RANDOM_SEED()

  end subroutine BiomeE_initialization

!----------------------------------------------------------------------------
  subroutine BiomeE_run()
    ! Weng 08/08/2022, for model run
    implicit none
    type(vegn_tile_type), pointer :: vegn => NULL()
    type(climate_data_type) :: climateData
    integer :: i, k, idays, idata, jdata, idoy
    integer :: n_steps, n_yr, year0, year1
    integer :: MonthDays(0:12)
    real    :: r_d
    logical :: new_annual_cycle
#ifdef DroughtMIP
    logical :: BaseLineClimate = .True.
#endif

#ifdef HistCO2
    real    :: dtCO2(SC_Yrs) ! CO2 increases for future CO2
    integer :: i0_hist      ! index of CO2 at the year of CO2_yr0
    integer :: i_hist, i_Sc ! indexes for historical and future CO2 concentration arrays
    integer :: i_Sc0         ! scenario index of the first post year
    real    :: CO2_base      ! CO2 of the last historical year, baseline of dtCO2

    ! Initial CO2_Hist index
    i0_hist = Max(CO2_yr0 - 1699, 1)
    i_hist  = i0_hist
    ! Scenario index of the first post year (CO2_yr1+1); CO2_Future(i) is year 2020+i
    i_Sc0 = Min(Max(CO2_yr1 + 1 - 2020, 1), SC_Yrs)
    i_Sc  = i_Sc0

    ! CO2 increase of the future scenario relative to the last historical year (CO2_yr1),
    ! for scaling the increase (CO2_mp). The first post year has i_Sc = i_Sc0, so the
    ! increase starts from zero after the historical period.
    ! CO2_Hist(i) is year 1699+i, CO2_Future(i) is year 2020+i
    if(CO2_yr1 >= 2021)then
      CO2_base = CO2_Future(Min(CO2_yr1 - 2020, SC_Yrs))
    else
      CO2_base = CO2_Hist(Max(CO2_yr1 - 1699, 1))
    endif
    do i = 1, SC_Yrs
      dtCO2(i) = CO2_Future(i) - CO2_base
    enddo
#endif

    !----------------------
    n_yr    = 1
    idoy    = 0
    MonthDays = MonthDOY
    n_steps = 0
    do idays = 1, totdays ! Total days for model run
      idoy = idoy + 1
      ! Leap year or not (CRU data has 365 days/yr; use year number for calendar check)
      if(idoy == 1)then
        jdata = MOD(n_steps, datalines) + 1
        year0 = forcingData(jdata)%year
        if(MOD(year0,4)==0 .and. (MOD(year0,100)/=0 .or. MOD(year0,400)==0)) then
          MonthDays(2:12) = MonthDOY(2:12)+1 ! leap year
        else
          MonthDays = MonthDOY ! non-leap year
        endif
      endif

      land%Tc_daily = 0.0 ! Zero daily mean temperature
      ! Fast-step update (hourly or half-hourly)
      do i=1,steps_per_day
        n_steps = n_steps + 1
        idata = MOD(n_steps-1, datalines) + 1
        climateData = forcingData(idata)
        ! Set up scenarios for rainfall and CO2 concentration
        climateData%rain = forcingData(idata)%rain * Sc_prcp
        climateData%Tair = forcingData(idata)%Tair + Sc_dT
#ifdef HistCO2
        climateData%CO2 = CO2_Hist(i_hist)
        if(n_yr > spin_yrs + hist_yrs .and. CO2Tag == 'eCO2') then
          climateData%CO2 = CO2_Hist(i_hist) + CO2_mp * dtCO2(i_Sc) 
        endif
#else
        if(fixedCO2) climateData%CO2 = CO2_c ! ppm
        if(CO2Tag == 'eCO2') climateData%CO2 = climateData%CO2 + dCO2 ! forcingData(idata)%eCO2
#endif
        land%Tc_daily = land%Tc_daily + climateData%Tair - 273.16

        vegn => land%firstVegn
        do while(ASSOCIATED(vegn))
          vegn%CO2_c = climateData%CO2 ! * 1.0e6
          call vegn_CNW_budget_fast(vegn,climateData)
          call vegn_hourly_sum(vegn,climateData) ! sum hourly vegn fluxes, and sum hourly to daily
          call hourly_diagnostics(vegn,climateData,n_yr,idoy,i,idays)
          vegn => vegn%next
        enddo
      enddo ! steps_per_day
      land%Tc_daily = land%Tc_daily/steps_per_day

      ! Daily update
      vegn => land%firstVegn
      do while(ASSOCIATED(vegn))
        vegn%Tc_daily = land%Tc_daily
        call vegn_daily_update(vegn,dt_daily_yr)
#ifdef DO_ANIMAL
        call ani_daily_update(vegn, dt_daily_yr)  ! animal feeding, mortality
#endif
        call daily_diagnostics(vegn,n_yr,idoy,idays,MonthDays)
        call vegn_daily_sum(vegn) ! Sum daily to yearly
        vegn => vegn%next
      enddo

      ! Annual update
      ! Southern hemisphere has been shifted up for 182 days with "ShiftSHdata"
      ! Check if the next step is a new year
      year0 = forcingData(idata)%year  ! Current step year
      idata = MOD(n_steps, datalines) + 1 ! Next step idata
      year1 = forcingData(idata)%year  ! Nex step year
      new_annual_cycle = ((year0 /= year1) .OR. (MOD(n_steps,datalines)==0))
      if(new_annual_cycle)then
        idoy = 0
        vegn => land%firstVegn
        do while(ASSOCIATED(vegn))
          ! Update plant hydraulic states, for the last year
          call vegn_hydraulic_states(vegn,real(seconds_per_year))

          ! Fire disturbance
          if(do_fire) call vegn_fire(vegn)
          if(do_harvest) call vegn_harvest (vegn)

#ifdef SingleTreeTest
          call vegn_SingleCohort_annual_update(vegn)
          call annual_diagnostics(vegn,n_yr)
#else
          call annual_diagnostics(vegn,n_yr)
          call vegn_demographics(vegn,real(seconds_per_year))
#endif

#ifdef DO_ANIMAL
          call ani_reproduction(vegn)             ! births before diagnostics reset accumulators
          call ani_annual_diagnostics(vegn, n_yr) ! write CSV and reset animal annual accumulators
#endif
          ! Case studies
          if(do_RecoverSP .and. MOD(n_yr, FreqY0)==0) &
          call vegn_species_recovery(vegn) ! for competition
          ! if(update_annualLAImax) call vegn_annualLAImax_update(vegn)

          ! --------- Cohort management ---------
          ! calculate the number of cohorts with indivs>mindensity
          k = 0
          do i = 1, vegn%n_cohorts
            if (vegn%cohorts(i)%nindivs > 0.5*min_nindivs) k=k+1
          enddo
          if(k==0)then
            write(*,*)"zero cohorts, reset!"
            call reset_vegn_initial(vegn)
          endif
          call Remove_old_grasses(vegn)
          !call vegn_gap_fraction_update(vegn) !for CROWN_GAP_FILLING
          call vegn_RelayerCohorts(vegn)
          call vegn_mergecohorts(vegn)
          call vegn_Remove_empty_cc(vegn)
          ! Summarize tile and zero annual reporting variables
          call vegn_sum_tile(vegn)
          call Zero_diagnostics(vegn)

#ifdef DBEN_runs
          !! Reset vegetation to initial conditions, for DBEN
          CALL RANDOM_NUMBER(r_d)
          if((n_yr==yr_ResetVeg).or.(n_yr>yr_ResetVeg .and. r_d<envi_fire_prb)) &
          call reset_vegn_initial(vegn)
#endif
          vegn => vegn%next
        enddo

        ! update the years of model run
        n_yr = n_yr + 1

#ifdef HistCO2
        ! Next Year's i_hist and i_SC
        ! The first historical year (n_yr = spin_yrs+1) uses CO2_yr0, so advance from the second year
        if(n_yr > spin_yrs+1 .and. n_yr <= spin_yrs+hist_yrs) i_hist = Min(i_hist + 1, CO2Yrs)
        ! The first post year (n_yr = spin_yrs+hist_yrs+1) uses i_Sc0, so advance from the second
        if(n_yr > spin_yrs + hist_yrs + 1) i_Sc = min(i_Sc + 1, SC_Yrs)
#endif

#ifdef DroughtMIP
        if(n_yr == yr_Baseline + 1 .and. BaseLineClimate)then
          call setup_forcingdata(Scefile)
          n_steps = 0
          BaseLineClimate = .False.
        endif
#endif

      endif
    enddo
  end subroutine BiomeE_run

!----------------------------------------------------------------------------
subroutine BiomeE_end
  type(vegn_tile_type), pointer :: vegn => null()
  type(vegn_tile_type), pointer :: pveg => null()
  logical :: is_open

  call flush_annual_diagnostics_buffers()

  !------------ Write restart checkpoint (before closing output files)
  if (do_restart_write) call write_restart(land)

  !------------ Close output files (only if opened)
  inquire(unit=fno1, opened=is_open); if (is_open) close(fno1)
  inquire(unit=fno2, opened=is_open); if (is_open) close(fno2)
  inquire(unit=fno3, opened=is_open); if (is_open) close(fno3)
  inquire(unit=fno4, opened=is_open); if (is_open) close(fno4)
  inquire(unit=fno5, opened=is_open); if (is_open) close(fno5)
  inquire(unit=fno6, opened=is_open); if (is_open) close(fno6)
#ifdef DO_ANIMAL
  inquire(unit=fno7, opened=is_open); if (is_open) close(fno7)
#endif

  !------------ Release vegetation tiles/cohorts
  if (associated(land)) then
    vegn => land%firstVegn
    do while (associated(vegn))
      pveg => vegn%next

      if (allocated(vegn%cohorts)) deallocate(vegn%cohorts)

      if (allocated(vegn%initialCC)) deallocate(vegn%initialCC)

#ifdef DO_ANIMAL
      if (allocated(vegn%ani_cohorts)) deallocate(vegn%ani_cohorts)
#endif

      deallocate(vegn)
      vegn => pveg
    enddo
    deallocate(land)
    nullify(land)
    nullify(vegn)
  endif

  !------------ Release forcing data
  if (allocated(forcingData)) deallocate(forcingData)
end subroutine BiomeE_end

!----------------------------------------------------------------------------
end module BiomeE_mod
