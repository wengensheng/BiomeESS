! The subroutines are from LM3PPA, the version used in Weng et al. 2017, GCB
! This simulator can simulate evolutionarily stable strategy (ESS) of LMA
! and reproduce the forest succession patterns shown in Weng et al.,
! 2016 Global Change Biology along the graidient of temperature.

module soil_mod
  use datatypes
  use model_utils
  implicit none
  private

! ------ public subroutines ---------
  public :: Soil_BGC, SoilWater_psi_K, SoilWaterDynamics, &
            SoilWaterTranspUpdate, SoilWaterSupply
!public :: soil_data_beta

!---------------------------------
! ==== module data ===========================================================
  real, public :: &
  cpw = 1952.0, & ! specific heat of water vapor at constant pressure
  clw = 4218.0, & ! specific heat of water (liquid)
  csw = 2106.0    ! specific heat of water (ice)

  contains ! -=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-

! =========================================================================
! =============== Soil Biogeochemical Cycle ===============================
! =========================================================================
! Nitrogen mineralization and immoblization with microbial C & N pools
! it's a new decomposition model with coupled C & N pools and variable
! carbon use efficiency

! Discussion with J. Hickman about "Birch effects":
! For realistically representing SOM decomposition at different soil water
! conditions, we'd better consider to add a couple of processes:
! 1) the base decomposition rate (organic matter consumption rate per unit of
!    microbes) as a function of soil moisture to represent the physiological
!    activity of microbes ()
! 2) microbial mortality at drought (dry conditions increase microbial
!    mortality rates and reduce reproduction, and thus reduce microbes)
! 3) accumulation of fast-turnover organic matter (from dead microbes,
!    fine roots, exudates, etc.)
! Reference:
! https://www.science.org/doi/10.1126/science.add7833
! Li et al., 2010, Adding an empirical factor to better represent the rewetting
! pulse mechanism in a soil biogeochemical modelGeoderma 159 (2010) 440–451
! The influence of precipitation pulses on soil respiration – Assessing the “Birch effect” by stable carbon isotopes
! https://www.sciencedirect.com/science/article/pii/S0038071710002282

  subroutine Soil_BGC (vegn, tsoil, thetaS)
    implicit none
    type(vegn_tile_type), intent(inout) :: vegn
    real, intent(in) :: tsoil   ! soil temperature, deg K
    real, intent(in) :: thetaS  ! soil moisture, (ws-wltpt)/(fldcap-wltpt)

    ! ---- local var -------------
    real :: d_C(5), d_N(5), newM(5)
    real :: CUEf0, CUEs0
    real :: extraN, N_m          ! Mineralized nitrogen
    real :: K_rf, K_dn           ! Runoff loss rate, and denitrification rate
    real :: dN_SOM4, dN_SOM5     ! Dissolved organic N loss, kg N m-2 step-1
    real :: d_Ngas, d_Nmin       ! N losses with different format, kg N m-2 step-1
    real :: A                    ! Decomp rate reduction due to moisture and temperature
    !real :: McrbMax = 0.2       ! kgC m-2, Maximum microbial biomass (as a function of SON)
    !real :: fm_dcmp = 1.0
    !real :: fm_grow = 1.0       ! microbial growth rate, !Test for microbial controls on decomposition
    integer :: i
    ! Initialize arrays (important when some pools are disabled/commented)
    d_C  = 0.0
    d_N  = 0.0
    newM = 0.0
    ! Default microbial CUE for fast and slow SOM
    CUEf0 = CUEmax0        ! 0.4
    CUEs0 = CUEmax0 * 0.5  ! 0.2

    ! Environmental scalar
    A = A_function(tsoil, thetaS)

    ! Put litters into soil to start decomposition processes
    do i = 1, 2
      d_C(i) = vegn%SOC(i) * K0SOM(i) * dt_fast_yr
      d_N(i) = vegn%SON(i) * K0SOM(i) * dt_fast_yr

      vegn%SOC(i)   = vegn%SOC(i)   - d_C(i)
      vegn%SON(i)   = vegn%SON(i)   - d_N(i)
      vegn%SOC(3+i) = vegn%SOC(3+i) + d_C(i)
      vegn%SON(3+i) = vegn%SON(3+i) + d_N(i)
    end do

    !For microbial controlled decomposition (Birch effect) ! Weng, 02/05/2025
    !McrbMax = Max(2.0E-5,(vegn%SON(4)+vegn%SON(5))*CN0SOM(3)/2.0)
    !fm_dcmp = 1.0 ! 1.0 - exp(-5.0 * Max(0.05,vegn%SOC(3)/McrbMax))
    !fm_grow = 1.0 ! Max(0.0,1.0 - vegn%SOC(3)/McrbMax)

    !! Turnover of SOM3 (microbial), commented, 01/18/2026
    !d_C(3) = vegn%SOC(3) * K0SOM(3) * fm_dcmp * dt_fast_yr ! * A
    !d_N(3) = vegn%SON(3) * K0SOM(3) * fm_dcmp * dt_fast_yr ! * A
    ! NOTE: d_C(3) and d_N(3) stay at 0.0 when SOM3 turnover is disabled.

    ! Turnover rates of SOM4 and SOM5 (included SOM3, 01/18/2026)
    do i = 3, 5   ! 4-->3, 01/18/2026
      !d_C(i) = vegn%SOC(i) * (1.0 - exp(-A*K0SOM(i)*dt_fast_yr))
      d_C(i) = vegn%SOC(i) * K0SOM(i) * dt_fast_yr * A   ! * fm_dcmp
      d_N(i) = vegn%SON(i) * K0SOM(i) * dt_fast_yr * A   ! * fm_dcmp
    end do

    ! New microbes grown from SOM decomposition
    ! "d_N(i)/CN0SOM(3)" --> "d_N(i)*CN0SOM(3)", found by Qi Yang (06/16/2025)
    newM(4) = min(CUEf0 * d_C(4), d_N(4) * CN0SOM(3))     ! * fm_grow
    newM(5) = min(CUEs0 * d_C(5), d_N(5) * CN0SOM(3))     ! * fm_grow
    newM(3) = (newM(4) + newM(5)) * (1.0 - f_M2SOM)

    ! Update C pools
    vegn%SOC(3) = vegn%SOC(3) - d_C(3) + newM(3)
    vegn%SOC(4) = vegn%SOC(4) - d_C(4) + newM(4) * f_M2SOM  ! + d_C(3) ! moved d_C(3) out
    vegn%SOC(5) = vegn%SOC(5) - d_C(5) + newM(5) * f_M2SOM

    ! Update N pools
    vegn%SON(3) = vegn%SON(3) - d_N(3) + newM(3) / CN0SOM(3)
    vegn%SON(4) = vegn%SON(4) - d_N(4) + newM(4) / CN0SOM(3) * f_M2SOM  ! + d_N(3) ! moved d_N(3) out
    vegn%SON(5) = vegn%SON(5) - d_N(5) + newM(5) / CN0SOM(3) * f_M2SOM

    ! Mineralized nitrogen and heterotrophic respiration, kg m-2 step-1 (as C and N)
    N_m     = d_N(3) + d_N(4) + d_N(5) - (newM(4) + newM(5)) / CN0SOM(3)
    vegn%rh = d_C(3) + d_C(4) + d_C(5) - (newM(4) + newM(5))

    ! ------- DON and mineralN losses ----------
    K_dn = A * K_DeNitr * dt_fast_yr
    !K_rf = fdsvN * (1.0 - exp(-etaN*vegn%runoff/fdsvN)) ! fdsvN is the max. loss rate when runoff is extremely high
    !K_rf = fdsvN * vegn%runoff / (vegn%runoff + vegn%soilwater + vegn%W0_WILT)
    K_rf = fdsvN * etaN*vegn%runoff / (fdsvN + etaN*vegn%runoff + zero_thld)

    ! Organic and mineral nitrogen losses: assume it is proportional to decomposition rates
    dN_SOM4 = fDON * d_N(4) * K_rf + vegn%SON(4) * rho_SON * A * dt_fast_yr
    dN_SOM5 = fDON * d_N(5) * K_rf + vegn%SON(5) * rho_SON * A * dt_fast_yr
    d_Ngas  = vegn%mineralN * K_dn
    d_Nmin  = vegn%mineralN * (K_rf - K_dn * K_rf)

    ! Daily nitrogen losses
    vegn%dNorg_daily = vegn%dNorg_daily + dN_SOM4 + dN_SOM5
    vegn%dNgas_daily = vegn%dNgas_daily + d_Ngas
    vegn%dNmin_daily = vegn%dNmin_daily + d_Nmin

    ! Update N pools
    vegn%SON(4) = vegn%SON(4) - dN_SOM4
    vegn%SON(5) = vegn%SON(5) - dN_SOM5
    vegn%mineralN = vegn%mineralN + N_m - (d_Ngas + d_Nmin)
    vegn%Nm_Soil  = vegn%Nm_Soil  + N_m

    ! Check if soil C/N is lower than CN0
    do i = 4, 5
      extraN = vegn%SON(i) - vegn%SOC(i) / CN0SOM(i)
      if (extraN > 0.0) then
        vegn%SON(i)   = vegn%SON(i)   - extraN
        vegn%mineralN = vegn%mineralN + extraN
        vegn%Nm_Soil  = vegn%Nm_Soil  + extraN
      endif
    enddo

    ! ---------------- CH4 module (MVP) ----------------
    if(Do_CH4)then
      call Soil_CH4 (vegn, thetaS)
    endif

  end subroutine Soil_BGC

! =========================================================================
  subroutine Soil_CH4 (vegn, thetaS)
    implicit none
    type(vegn_tile_type), intent(inout) :: vegn
    real, intent(in) :: thetaS  ! soil moisture, (ws-wltpt)/(fldcap-wltpt)

    ! ---- local var -------------
    real :: wfps, f_ana
    real :: CH4_prodC
    real :: CH4_oxidC

    ! ---------------- CH4 module (MVP) ----------------
    ! thetaS assumed 0-1 wetness proxy (WFPS-like)
      wfps = max(0.0, min(1.0, thetaS))

      ! anaerobic fraction from wetness
      f_ana = max(0.0, min(1.0, (wfps - CH4_wfps0)/(CH4_wfps1 - CH4_wfps0)))

      ! CH4 production from heterotrophic respiration carbon (anaerobic partition)
      CH4_prodC = vegn%rh * CH4_alpha * f_ana

      ! CH4 oxidation (simple scaling; oxidation returns CO2)
      CH4_oxidC = CH4_prodC * CH4_beta_ox * (1.0 - f_ana)

      ! Store diagnostics (as C)
      vegn%ch4_prod = CH4_prodC
      vegn%ch4_oxid = CH4_oxidC
      vegn%ch4_emit = vegn%ch4_prod - vegn%ch4_oxid

      ! Adjust vegn%rh to conserve carbon and Keep it as CO2 flux
      vegn%rh = vegn%rh - vegn%ch4_emit
  end subroutine Soil_CH4

! =========================================================================
! =============== soil water subroutines ==================================
! =========================================================================
! Weng, 2017-10-27
subroutine SoilWaterDynamics(forcing, vegn)    !outputs
    ! All of inputs, the unit of water is 'mm',
    ! Soil moisture (soil water content) is a ratio
    implicit none

    type(vegn_tile_type),  intent(inout) :: vegn
    type(climate_data_type), intent(in)  :: forcing

    !----- local var --------------
    real, dimension(soil_L) :: WaterBudgetL, W_def, W_add, LeakW
    real :: W_refill, fw1, rhocp, H2OLv, slope, psyc
    real :: kappa  = 0.75  ! light extinction coefficient of corwn layers
    real :: dV     = 0.1   ! a small number
    real :: Rnet, Rland    ! net radiation, and soil surface radiation, W/m2
    real :: RH, Uwind      ! relative humidity (0~1); wind speed (m/s)
    real :: TairK, Tair    ! temperature (K and C)
    real :: P_air, Dair    ! Air pressure and VPD, (pa)
    real :: rLAI, rSoil, rAero  ! resistance, s m-1
    real :: Esoil          ! Soil surface evaporation, W/m2
    integer :: i

    ! Forcing variables
    Rnet  = forcing%radiation * 0.9 ! assuming 10% reflectance
    Uwind = max(forcing%windU,dV)   ! forcing%windU+dV ! in case U is zero.
    TairK = forcing%Tair
    Tair  = forcing%Tair - 273.16
    P_air = forcing%P_air
    RH    = Max(0.01, min(0.99, forcing%RH)) ! Check forcing's unit of humidity

    ! --------- Soil surface evaporation --------
    Rland = Rnet * exp(-kappa*vegn%LAI)
    rhocp = cpair * P_air * mol_air / (Rgas*TairK)
    H2OLv = H2oLv0 - 2.365e3 * Tair
    Dair  = esat(Tair) * (1.0 - RH)
    slope = (esat(Tair + dV) - esat(Tair)) / dV
    psyc  = P_air * cpair * mol_air / (H2OLv*mol_h2o)

    ! Resistances (made-up, need an updated scheme, Decker et al. 2017)
    rLAI  = 10. * vegn%LAI**2
    rAero = 30./(Uwind + 0.5) + rLAI
    fw1   = Max(vegn%wcl(1)-vegn%WILTPT,0.001) / (vegn%FLDCAP-vegn%WILTPT)
    rSoil = 60. * exp(min(1.0/fw1, 80.)) ! 15. * exp(0.12/fw1)
    !rSoil=360000.0 * exp(-20.0*vegn%wcl(1)/vegn%FLDCAP)  ! s m-1
    !rSoil = exp(8.206-4.255*vegn%fldcap) ! s m-1, Liu Yanlan et al. 2017, PNAS
    !rSoil=3.0E+10 * (vegn%FLDCAP-vegn%wcl(1))**16 ! Kondo et al. 1990

    Esoil = (slope*Rland + rhocp*Dair/rAero)/    &
            (slope + psyc*(1.0+rSoil/rAero)) *   &
            max(vegn%wcl(1),zero_thld)/vegn%FLDCAP ! (vegn%wcl(1)-ws0)/(vegn%FLDCAP-ws0)

    vegn%evap = min(Esoil/H2OLv * step_seconds, &
            0.2*vegn%wcl(1) * thksl(1) *1000.) ! mm step-1

    ! Water budget for each soil layer
    WaterBudgetL = 0.0
    WaterBudgetL(1) = WaterBudgetL(1) - vegn%evap

    !! soil water refill by precipitation, water released by plants, and leaking
    !! from upper to lower layers
    W_refill =  max(0.0, forcing%rain*step_seconds) + vegn%W_return
    vegn%W_return = 0.0
    LeakW(:) = 0.0
    do i=1, soil_L
      ! for non-leak setting (WaterLeakRate = 0.0) when rainfall is zero
      if(W_refill <= 0.0 .and. WaterLeakRate <= 0.0) exit

      ! Precipitation refill
      W_def(i) = max(vegn%FLDCAP-vegn%wcl(i), 0.0) * thksl(i)*1000.
      W_add(i) = min(W_refill, W_def(i))

      ! Water leaking, a hack for additional soil water loss!
      LeakW(i) = Max(vegn%wcl(i)-vegn%WILTPT,0.0)*thksl(i)*1000. * &
      WaterLeakRate * step_seconds/86400.

      ! Water changes in layer i
      WaterBudgetL(i) = WaterBudgetL(i) + W_add(i) - LeakW(i)

      ! Next layer
      W_refill = W_refill - W_add(i) + LeakW(i)
    enddo
    vegn%runoff = Max(W_refill,0.0) ! total runoff, mm step-1

    ! Total soil water
    vegn%wcl(:)       = vegn%wcl(:) +  WaterBudgetL(:)/(thksl(:)*1000.0)
    vegn%freewater(:) = max(0.0,((vegn%wcl(:)-vegn%WILTPT)*thksl(:)*1000.0)) ! kg/m2, or mm
    vegn%soilwater    = sum(vegn%freewater(:))

    ! Calculate thetaS of topSL layers
    vegn%thetaS = sum(vegn%freewater(1:topSL)) / vegn%W0topSL ! free water of topSL layers
  end subroutine SoilWaterDynamics

!======================================================================
  subroutine SoilWater_psi_K(vegn)
    !@sum leaf and stem equilibrium water potential
    !@+   Weng, 03/20/2022
    implicit none
    type(vegn_tile_type), intent(inout) :: vegn

    !------local var -----------
    real :: psi_sat_ref,k_sat_ref,v_sat,chb
    integer :: i

    !! Soil Water psi and K
    psi_sat_ref = soilpars(vegn%soiltype)%psi_sat_ref
    k_sat_ref   = soilpars(vegn%soiltype)%k_sat_ref
    v_sat       = soilpars(vegn%soiltype)%vwc_sat
    chb         = soilpars(vegn%soiltype)%chb
    do i=1, soil_L
      vegn%psi_soil(i) = calc_soil_psi(psi_sat_ref,chb,v_sat,vegn%wcl(i))
      vegn%K_soil(i)   = calc_soil_K  (k_sat_ref,  chb,v_sat,vegn%wcl(i))
    enddo
  end subroutine SoilWater_psi_K

!==========================================
! Weng, 03/21/2022
  real function calc_soil_psi(psi_sat_ref,chb,V_sat,Vwc) result(psi)
  !Calculate soil water potential (psi, MPa)
  real,intent(in):: psi_sat_ref
  real,intent(in):: chb          ! Parameter for scaling
  real,intent(in):: V_sat        ! Saturated soil water (Vol/Vol)
  real,intent(in):: Vwc          ! Soil water content
  !---------------------
  psi = psi_sat_ref*1.0e-6 * ((V_sat/max(Vwc,1.0e-6))**chb)    ! MPa
  end function calc_soil_psi

!==========================================
! Weng, 03/21/2022
  real function calc_soil_K(k_sat_ref,chb,V_sat,Vwc) result(K)
  !Calculate soil water conductivity (K, kg H2O/(m2 MPa s))
  real,intent(in):: k_sat_ref
  real,intent(in):: chb          ! Parameter for scaling
  real,intent(in):: V_sat        ! Saturated volumetric water content (vwc_sat)
  real,intent(in):: Vwc          ! Soil water content
  !---------------------
  k = 18./1000. * k_sat_ref * (Vwc/V_sat)**(2.*chb+3.)! kg H2O/(m2 MPa s)

  end function calc_soil_K

!========================================================================
! Weng 2017-10-18 ! compute available water for photosynthesis
! Updated 04/25/2023, Weng
!========================================================================
! Calculate soil water uptake by plants and supply for transpiration
  subroutine SoilWaterSupply(vegn) ! forcing,
    !type(climate_data_type),intent(in):: forcing
    type(vegn_tile_type), target, intent(inout) :: vegn

    !----- local var --------------
    type(cohort_type),pointer :: cc
    real :: freewater(soil_L)
    real :: thetaS(soil_L)   ! soil moisture index (0~1: (ws-wltpt)/(fldcap-wltpt)
    real :: dpsiSR(soil_L)   ! pressure difference between soil and root, MPa
    real :: LayerTot(soil_L) ! potential water uptake, kg H2O s-1 m-2
    real :: fWup(soil_L)     ! fraction to the actual soil water
    real :: totRA(soil_L)            ! Total root area in a soil layer
    real :: Wdemand  ! water needed to refill plant water pools, kg H2O m-2
    real :: Wsurplus ! plant water above capacity (e.g., after tissue loss), kg H2O m-2
    real :: Wnet     ! net water moved from soil to plants, kg H2O m-2
    real :: Wfree    ! total free soil water, kg H2O m-2
    real :: fFill    ! fraction of the refill demand that soil water can meet
    real :: dW_lf, dW_sw ! deficits of leaf and stem water, kg H2O tree-1
    integer :: i,j

    ! Calculating soil water availability for transpiration in next step
    totRA = 0.0
    do i=1, soil_L ! Calculate water uptake potential layer by layer
      freewater(i) = max(0.0, ((vegn%wcl(i)-vegn%WILTPT) * thksl(i) * 1000.0)) ! kg/m2, or mm
      thetaS(i)    = freewater(i)/((vegn%FLDCAP-vegn%WILTPT)*thksl(i)*1000.0)
      ! The difference of water potential between roots and soil
      !dpsiSR(i) = 1.2 * Min(1.0,3.333*thetaS(i)) ! thetaS(i)**2 ! *1.0e6  MPa
      !dpsiSR(i) = 1.2 * thetaS(i)**2 ! *1.0e6  MPa
      dpsiSR(i) = 1.2 * sqrt(thetaS(i)) ! *1.0e6  MPa

      ! Water uptake capacity
      LayerTot(i) = 0.0 ! Potential water uptake per layer by all cohorts
      do j = 1, vegn%n_cohorts
        cc => vegn%cohorts(j)
        totRA(i)   = totRA(i) + cc%ArootL(i)
        ! Potential water uptake per soil layer by all cohorts
        associate ( sp => spdata(cc%species) )
          cc%WupL(i) = sp%Kw_root*vegn%K_soil(i)/(sp%Kw_root+vegn%K_soil(i)) * &
          cc%ArootL(i) * dpsiSR(i) * step_seconds
          !cc%WupL(i) = cc%ArootL(i) * sp%root_perm * thetaS(i) * (step_seconds/3600.0)
          LayerTot(i) = LayerTot(i) + cc%WupL(i) * cc%nindivs
        end associate
      enddo

      ! Adjust cc%WupL(i) according to soil available water
      if(LayerTot(i)>1.0E-12)then
        fWup(i) = max(0.0, min(1.0, (0.2*freewater(i))/(LayerTot(i))))
      else
        fWup(i) = 0.0
      endif
      do j = 1, vegn%n_cohorts
        cc => vegn%cohorts(j)
        cc%WupL(i) = fWup(i) * cc%WupL(i) ! kg tree-1 step-1
      enddo ! cohort for each layer
    enddo    ! all layers

    ! total water suplly for next step's transpiration
    do j = 1, vegn%n_cohorts
      cc => vegn%cohorts(j)
      cc%W_supply = sum(cc%WupL(:))

      !------- Error check -----------------
      if(isnan(cc%W_supply))then
        write(*,*)'cc%WupL(:)',cc%WupL(:)
        stop '"cc%WupL" is an NaN'
      endif
    enddo

    ! Refill plant water pools from soil water (for non-hydro only)
    Wdemand  = 0.0
    Wsurplus = 0.0
    do j = 1, vegn%n_cohorts
      cc => vegn%cohorts(j)
      dW_lf = cc%Wmax_l - cc%W_lf
      dW_sw = cc%Wmax_s - cc%W_sw
      Wdemand  = Wdemand  + (max(0.0, dW_lf) + max(0.0, dW_sw)) * cc%nindivs
      Wsurplus = Wsurplus - (min(0.0, dW_lf) + min(0.0, dW_sw)) * cc%nindivs
    enddo
    ! At most 80% of free water: the other 20% is left for transpiration (see fWup)
    Wfree = sum(freewater(:))
    fFill = 1.0
    if(Wdemand > 0.0) fFill = min(1.0, (0.8*Wfree + Wsurplus)/Wdemand)

    do j = 1, vegn%n_cohorts
      cc => vegn%cohorts(j)
      dW_lf = cc%Wmax_l - cc%W_lf
      dW_sw = cc%Wmax_s - cc%W_sw
      if(dW_lf > 0.0) dW_lf = fFill * dW_lf
      if(dW_sw > 0.0) dW_sw = fFill * dW_sw
      cc%W_lf = cc%W_lf + dW_lf
      cc%W_sw = cc%W_sw + dW_sw
    enddo

    ! Take water from soil layers in proportion to their free water;
    ! a net surplus goes to the first layer
    Wnet = fFill * Wdemand - Wsurplus
    if(Wnet > 0.0 .and. Wfree > 0.0)then
      do i=1, soil_L
        vegn%wcl(i) = vegn%wcl(i) - Wnet * (freewater(i)/Wfree) / (thksl(i)*1000.0)
      enddo
    else
      vegn%wcl(1) = vegn%wcl(1) - Wnet / (thksl(1)*1000.0)
    endif

  end subroutine SoilWaterSupply

! ============================================================================
! 07/07/2022, Weng
! Update soil water by deducting transpiration
  subroutine SoilWaterTranspUpdate(vegn)
    type(vegn_tile_type), target,intent(inout) :: vegn

    !----- local var --------------
    type(cohort_type),pointer :: cc
    real :: WaterBudgetL(soil_L)
    real :: W_supply, fsupply ! fraction of transpiration from a soil layer
    integer :: i,j

    ! Soil water conditions
    ! call SoilWaterSupply(vegn)

    ! Water uptaken by roots in each soil layer
    WaterBudgetL = 0.0
    do j = 1, vegn%n_cohorts
      cc => vegn%cohorts(j)
      W_supply = sum(cc%WupL)
      if(W_supply > 0.0)then
        do i=1,soil_L
          fsupply = cc%WupL(i)/W_supply
          WaterBudgetL(i) = WaterBudgetL(i) - fsupply * cc%transp * cc%nindivs
        enddo
      endif
    enddo ! all cohorts
    ! Deduct soil water
    do i=1,soil_L
      vegn%wcl(i) = vegn%wcl(i) + WaterBudgetL(i)/(thksl(i)*1000.0)
    enddo
  end subroutine SoilWaterTranspUpdate


! ==============From LM3, but not used in BiomeE =============================
! =============== just for reference =========================================
! ============================================================================
#ifdef USE_LM3_Legacy
! compute uptake-related properties
  subroutine soil_data_beta(soil, vegn, soil_beta, soil_water_supply, &
    soil_uptake_T )
    type(soil_tile_type), intent(in)    :: soil
    type(vegn_tile_type), target, intent(inout) :: vegn
    real, intent(out) :: soil_beta(:) ! relative water availability, used only in VEGN_PHOT_SIMPLE treatment
    real, intent(out) :: soil_water_supply(:) ! max rate of water supply to roots, kg/(indiv s)
    real, intent(out) :: soil_uptake_T(:) ! an estimate of temperature of the water
    ! taken up by transpiration. In case of 'linear' uptake it is an exact
    ! value; in case of 'darcy*' treatments the actual uptake profile
    ! is calculated only in step 2, so the value returned is an estimate

    ! ---- local vars -----------
    integer :: k, l
    real    :: dz(soil_L)    ! thicknesses of layers
    real, dimension(num_l) :: &
    uptake_frac_max, & ! normalized root distribution
    vegn_uptake_term, &
    vlc, vsc, & ! volumetric fractions of water and ice in the layer
    root_length, & ! vertical distribution of volumetric root length, m/m3
    VRL, & ! volumetric root length
    u, du ! uptake and its derivative (the latter is not used)
    real :: z  !  soil depth
    real :: psi_wp,psi_sat_ref,chb,V_sat ! added by Weng, 2017-10-29
    logical :: uptake_oneway = .TRUE. ! added by Weng
    logical :: uptake_from_sat = .true.
    type (cohort_type), pointer :: cc

    dz = thksl ! Weng
    do l = 1, num_l
      vlc(l) = max(0., soil%prog(l)%wl / (rho_h2o*dz(l)))
      vsc(l) = max(0., soil%prog(l)%ws / (rho_h2o*dz(l)))
    enddo

    ! calculate volumetric root length for the entire tile
    VRL(:) = 0.0
    do k = 1, vegn%n_cohorts
      cc=>vegn%cohorts(k)
      call cohort_root_properties(cc, dz(1:num_l), cc%root_length(1:num_l), &
      cc%K_r, cc%r_r)
      VRL(:) = VRL(:)+cc%root_length(1:num_l)*cc%nindivs
    enddo

    ! calculate characteristic half-distance between roots, m
    where (VRL(:) > 0)
      vegn%root_distance(1:num_l) = 1.0/sqrt(PI*VRL(:))
      elsewhere
      vegn%root_distance(1:num_l) = 1.0 ! the value doesn't matter since uptake is 0 anyway
    end where

    do k = 1, vegn%n_cohorts
      cc=>vegn%cohorts(k)
      call cohort_uptake_profile (cc, dz(1:num_l), uptake_frac_max, vegn_uptake_term )

      do l = 1, num_l
        cc%uptake_frac(l) = uptake_frac_max(l) &
                          * max(0.0, min(1.0,(vlc(l)-soil%w_wp(l)) / &
                           (0.75*(soil%w_fc(l)-soil%w_wp(l)))))
      enddo
      soil_beta(k) = sum(cc%uptake_frac(:))
      if (soil_beta(k) /= 0) then
        cc%uptake_frac(:) = cc%uptake_frac(:) / soil_beta(k)
      else
        cc%uptake_frac(:) = uptake_frac_max(:)
      endif

      ! calculate total water supply
      psi_sat_ref = soilpars(vegn%soiltype)%psi_sat_ref
      v_sat       = soilpars(vegn%soiltype)%vwc_sat
      chb         = soilpars(vegn%soiltype)%chb
      psi_wp      = calc_soil_psi(psi_sat_ref,chb,V_sat,vegn%FILDCAP)
      call darcy2d_uptake_lin ( soil, psi_wp, vegn%root_distance, cc%root_length, &
      cc%K_r, cc%r_r, uptake_oneway, uptake_from_sat, u, du)
      soil_water_supply(k) = max(0.0,sum(u))
      soil_uptake_T(k) = soil%uptake_T

    enddo
  end subroutine soil_data_beta
! ============================================================================
  subroutine darcy2d_uptake_lin ( soil, psi_x0, R, VRL, K_r, r_r,uptake_oneway, &
    uptake_from_sat, u, du )
    type(soil_tile_type), intent(in) :: soil
    real, intent(in) :: &
    psi_x0,    & ! water potential inside roots (in xylem) at zero depth, m
    R(:),      & ! characteristic half-distance between roots, m
    VRL(:),    & ! Volumetric Root Length (root length per unit volume), m/m3
    K_r,       & ! permeability of the root membrane per unit area, kg/(m3 s)
    r_r          ! radius of fine roots, m
    logical, intent(in) :: &
    uptake_oneway, & ! if true, then the roots can only take up water, but
    ! never loose it to the soil
    uptake_from_sat   ! if false, uptake from saturated soil is prohibited
    real, intent(out) :: &
    u(:), &      ! layer-by-layer distribution of uptake, kg/(m2 s)
    du(:)        ! derivative of u w.r.t. root water potential, kg/(m3 s)
    ! ---- local vars
    integer :: i,k
    real :: psi_x     ! water potential inside roots (psi_x0+z), m
    real :: psi_soil  ! water potential of soil, m
    real :: psi_sat   ! saturation soil water potential, m
    real :: K_sat     ! hydraulic conductivity of saturated soil, kg/(m2 s)

    real :: psi_root  ! water potential at the root/soil interface, m
    real :: psi_root0 ! initial guess of psi_root, m

    ! soil layer depth
    real     :: dz(soil_L)  ! thicknesses of layers
    real     :: zfull(soil_L)

    dz(:) = thksl(:)   ! thicknesses of layers
    ! Weng, made up, 04/24/2026
    zfull(1) = 0.0
    do i = 2, soil_l
      zfull(i) = zfull(i-1) + dz(i-1)
    enddo

    ! calculate some hydraulic properties common for all soil layers
    psi_sat = soil%pars%psi_sat_ref/soil%pars%alpha
    K_sat   = soil%pars%k_sat_ref*soil%pars%alpha**2

    u = 0; du = 0
    do k = 1, num_l
      psi_x    = psi_x0 + zfull(k)
      psi_soil = soil%psi(k)
      psi_root0= soil%psi(k) ! change it later to prev. time step value
      if ( soil%prog(k)%ws > 0 ) &
      cycle ! skip layers with ice
      if ( uptake_oneway.and.psi_x > soil%psi(k) ) &
      cycle ! skip layers where roots would loose water
      if ( .not.(uptake_from_sat).and.psi_soil >= psi_sat ) &
      cycle ! skip layers where the soil is saturated

      ! calculates soil term of uptake expression
      call darcy2d_flow_lin (psi_x, psi_soil, psi_root0, K_sat, psi_sat, soil%pars%chb, &
      K_r, r_r, R(k), u(k), du(k), psi_root)

      ! scale by volumetric root length and thickness of layer to get total
      ! uptake from the current soil layer
      u(k)  = VRL(k)*dz(k)*u(k)
      du(k) = VRL(k)*dz(k)*du(k)
    enddo

  end subroutine darcy2d_uptake_lin

! ============================================================================
! given soil and root parameters, calculate the flux of water toward root
! per unit root length, and its derivative w.r.t. xylem water potential
! this version calculates fluxes linearized around psi_root0
  subroutine darcy2d_flow_lin (psi_x, psi_soil, psi_root0, K_sat, psi_sat, b, K_r, &
    r_r, R, u, du, psi_root)
    real, intent(in) :: &
    psi_x,    & ! xylem water potential, m
    psi_soil, & ! soil water potential, m
    psi_root0,& ! value of psi_root we linearize around, m
    K_sat,    & ! saturated soil hydraulic conductivity, kg/(m2 s)
    psi_sat,  & ! saturates soil water potential, m
    b,        & ! power of soil moisture characteristic function
    K_r,      & ! root membrane permeability per unit area, kg/(m3 s)
    r_r,      & ! radius of root, m
    R           ! characteristic radial half-distance between roots, m
    real, intent(out) :: &
    u,        & ! uptake, kg/(m s)
    du,       & ! derivative of uptake w.r.t psi_x, kg/(m2 s)
    psi_root    ! water potential at the root/soil interface, m

    ! ---- local vars
    real :: u_soil0 ! flux through soil for psi_root = psi_root0
    real :: du_soil ! its derivative w.r.t. psi_root
    real :: C_r !
    real :: n
    real :: K_root  ! root membrane permeability per unit length, kg/(m2 s)

    C_r=2*PI/(log(R/r_r))
    n = -(1+3/b)
    K_root = 2*PI*r_r*K_r

    ! calculate flux through soil for psi_root = psi_root0
    u_soil0 = C_r*K_sat*&
    (psi_sat/n* &
    (  (min(psi_soil ,psi_sat)/psi_sat)**n   &
    -(min(psi_root0,psi_sat)/psi_sat)**n )   &
    + max(0.0, psi_soil  - psi_sat)          &
    - max(0.0, psi_root0 - psi_sat)          )
    ! and its derivative w.r.t. psi_root at psi_root0
    du_soil=-C_r*K_sat*(min(psi_root0,psi_sat)/psi_sat)**(n-1)

    ! flux through soil+membrane
    u  = K_root/(-du_soil+K_root)*(u_soil0+du_soil*(psi_x-psi_root0))
    ! and its derivative w.r.t. psi_x
    du = K_root/(-du_soil+K_root)*du_soil
    ! water potential at the root-soil interface
    psi_root = psi_x + u/K_root
  end subroutine

! ============================================================================
! returns properties of the fine roots
  subroutine cohort_root_properties(cohort, dz, vrl, K_r, r_r)
    type(cohort_type), intent(in)  :: cohort
    real, intent(in)  :: dz(:)
    real, intent(out) :: &
    vrl(:), & ! volumetric fine root length, m/m3
    K_r,    & ! root membrane permeability per unit area, kg/(m3 s)
    r_r       ! radius of fine roots, m

    integer :: sp, l
    real :: factor, z
    real :: vbr ! volumetric biomass of fine roots, kg C/m3

    sp = cohort%species

    factor = 1.0/(1.0-exp(-sum(dz)/cohort%root_zeta))
    z = 0
    do l = 1, size(dz)
      ! calculate the volumetric fine root biomass density [kgC/m3] for current layer
      ! NOTE: sum(brv*dz) must be equal to cohort%OrganC(I_RT), which is achieved by normalizing
      ! factor
      vbr = cohort%OrganC(I_RT) * &
      (exp(-z/cohort%root_zeta) - exp(-(z+dz(l))/cohort%root_zeta))*factor/dz(l)
      ! calculate the volumetric fine root length
      vrl(l) = vbr*spdata(sp)%srl

      z = z + dz(l)
    enddo

    K_r = spdata(sp)%root_perm
    r_r = spdata(sp)%root_r

  end subroutine

! ============================================================================
! calculates vertical distribution of active roots: given layer thicknesses,
! returns fraction of active roots per level
  subroutine cohort_uptake_profile(cohort, dz, uptake_frac_max, vegn_uptake_term)
    type(cohort_type), intent(in)  :: cohort
    real, intent(in)  :: dz(:)
    real, intent(out) :: uptake_frac_max(:)
    real, intent(out) :: vegn_uptake_term(:)

    real, parameter :: res_scaler = mol_air/mol_h2o  ! scaling factor for water supply
    ! NOTE: there is an inconsistency there between the
    ! units of stomatal conductance [mol/(m2 s)], and the units of humidity deficit [kg/kg],
    ! in the calculations of water demand. Since the uptake options other than LINEAR can't
    ! use res_scaler, in this code the units of humidity deficit are converted to mol/mol,
    ! and the additional factor is introduced in res_scaler to ensure that the LINEAR uptake
    ! gives the same results.

    integer :: l
    real    :: z, sum_rf

    !linear scaling, LM3V
    z = 0
    do l = 1, size(dz)
      uptake_frac_max(l) = (exp(-z/cohort%root_zeta)    &
      - exp(-(z+dz(l))/cohort%root_zeta))
      uptake_frac_max(l) = &
      max( uptake_frac_max(l), 0.0)
      z = z + dz(l)
    enddo

    sum_rf = sum(uptake_frac_max)
    if(sum_rf>0) &
    uptake_frac_max(:) = uptake_frac_max(:)/sum_rf

    if (cohort%OrganC(I_RT) <= 0) then
      vegn_uptake_term(:) = 0.0
    else
      vegn_uptake_term(:) = uptake_frac_max(:) * &
      res_scaler * spdata(cohort%species)%root_r * cohort%OrganC(I_RT)
    endif

  end subroutine
#endif
! ================================================

end module soil_mod
