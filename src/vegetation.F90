!---------------
module esdvm
 use datatypes
 use model_utils
 use io_mod
 use soil_mod
 implicit none
 private

 !Core functions
 public :: initialize_vegn_tile
 public :: vegn_CNW_budget_fast,vegn_daily_update, vegn_demographics
 public :: vegn_phenology, vegn_fire, vegn_hydraulic_states, vegn_harvest
 public :: vegn_RelayerCohorts, vegn_mergecohorts,vegn_Remove_empty_cc
 public :: Remove_old_grasses, reset_old_grasses

 !----------- For specific experiments -------------------
 public :: vegn_SingleCohort_annual_update
 public :: vegn_annualLAImax_update, vegn_gap_fraction_update
 public :: reset_vegn_initial, vegn_species_recovery
 public :: MaxCohortID ! reset after reading a restart file

 integer :: MaxCohortID = 0

 contains

!========================================================================
!==================== BiomeE surbroutines ===============================
!========================================================================
subroutine vegn_CNW_budget_fast(vegn, forcing)
  ! hourly carbon, nitrogen, and water dynamics, Weng 2016-11-25
  ! include Nitrogen uptake and carbon budget
  ! C_growth is calculated here to drive plant growth and reproduciton
  implicit none
  type(vegn_tile_type), intent(inout) :: vegn
  type(climate_data_type),intent(in):: forcing

  !-------local var -------
  real :: tair, tsoil ! temperature of soil, degC
  real :: thetaS ! soil wetness, unitless

  ! Climatic variable
  tair   = forcing%Tair  - 273.16  ! degC
  tsoil  = forcing%tsoil - 273.16  ! degC
  thetaS = vegn%thetaS ! (vegn%wcl(2)-vegn%WILTPT)/(vegn%FLDCAP-vegn%WILTPT)
  vegn%annualPET = vegn%annualPET + potentialET(forcing) * step_seconds ! Potential ET, kg m-2 step-1

  ! Water supply for leaves
  ! Soil water parameters (psi and conductivity for each layer)
  call SoilWater_psi_K(vegn)
#ifdef Hydro_test
  ! Update plant hydraulic status, fluxes, and water supply for transpiration
  call Plant_water_dynamics_linear(vegn)
  ! Photosynsthesis
  call vegn_photosynthesis(forcing, vegn)
  ! Phloem transport, Mazen Nakad, 10/08/2023
  ! call vegn_Phloem_transport(forcing,vegn)
#else
  ! Water supply from soil directly
  call SoilWaterSupply(vegn)
  call vegn_photosynthesis(forcing, vegn)
  call SoilWaterTranspUpdate(vegn)
#endif
  ! Soil water dynamics: infiltration and surface evap.
  call SoilWaterDynamics(forcing,vegn)
  ! Plant Respiration
  call vegn_respiration(forcing,vegn)
  ! Nitrogen deposition
  call Vegn_N_deposition(forcing,vegn,dt_fast_yr) ! Hourly N deposition
  !! Nitrogen uptake
  call vegn_N_uptake(vegn, forcing%tsoil)
  ! Nitrogen fixation
  call vegn_N_fixation(forcing,vegn)
  ! Soil organic matter decomposition
  call Soil_BGC(vegn, forcing%tsoil, thetaS)
end subroutine vegn_CNW_budget_fast

!==========================================================================
subroutine vegn_daily_update(vegn, deltat)
  implicit none
  type(vegn_tile_type), intent(inout) :: vegn
  real, intent(in) :: deltat ! dt_daily_yr, 1.0/365.0

  call vegn_age(vegn,deltat) ! Update vegn age
  call vegn_phenology(vegn)
  call vegn_growth(vegn)
  ! Turnover of leaves and fine roots
  call vegn_tissue_turnover(vegn)
  call SoilWater_psi_K(vegn)
  call grass_thinning(vegn) ! Added 12/03/2025
  !call vegn_daily_starvation(vegn)
  call vegn_cohort_update(vegn)
  call vegn_sum_tile(vegn)  ! Update tile variables
end subroutine vegn_daily_update

!==========================================================================
subroutine vegn_demographics(vegn, deltat)
  implicit none
  type(vegn_tile_type), intent(inout) :: vegn
  real, intent(in) :: deltat ! seconds of a year

  ! For the incoming year
  call vegn_annual_starvation(vegn) ! turn it off for grass run
  call vegn_nat_mortality(vegn, deltat)
  call vegn_reproduction(vegn)

end subroutine vegn_demographics

!==========================================================================
!=============== Plant physiology =========================================
!=============== Hourly subroutines =======================================
! Weng 2017-10-18:compute stomatal conductance, photosynthesis and respiration
! updates cc%An_op and cc%An_cl, from LM3
subroutine vegn_photosynthesis(forcing, vegn)
  use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
  implicit none

  type(climate_data_type), intent(in)    :: forcing
  type(vegn_tile_type), target,    intent(inout) :: vegn

  !----- local var --------------
  type(cohort_type), pointer :: cc
  real :: rad_top      ! downward PAR radiation at the top of the canopy, W/m2
  real :: rad_net      ! net PAR radiation absorbed by the canopy, W/m2
  real :: Tair, TairK  ! air temperature, degC and degK
  real :: cana_q       ! specific humidity in canopy air space, kg/kg
  real :: cana_co2     ! CO2 concentration in canopy air space, mol CO2/mol dry air
  real :: p_surf       ! surface pressure, Pa
  real :: water_supply ! water supply per m2 of leaves (mol H2O m-2 leaf s-1)
  real :: fc           ! wet and snow-covered fraction of leaves
  real :: psyn         ! net photosynthesis, mol C/(m2 leaf s)
  real :: resp         ! leaf respiration, mol C/(m2 leaf s)
  real :: wd, transp   ! mol H2O per m2 of leaf per second
  real :: wd1          ! kg H2O per tree per time step
  real :: f_light(CLmax) ! Fraction of total light over each layer
  real :: fgap           ! gap fraction of a crown layer, 0~1
  integer :: i, layer, nlayers, ncoh

  ncoh = vegn%n_cohorts
  nlayers = min(int(vegn%CAI + 1.0), CLmax)

  ! ---- Light supply for photosynthesis ---------------------------------
  ! Initialize kp (light extinction "strength" per crown layer).
  vegn%kp = 0.0
  do i = 1, ncoh
    cc => vegn%cohorts(i)
    layer = max(1, min(cc%layer, 9))
    ! Accumulate per-layer projected crown area * extinction
    vegn%kp(layer) = vegn%kp(layer) + cc%extinct * cc%Acrown * cc%nindivs
  end do

  ! Light fraction (f_light) reaching each layer.
  ! f_light(1) is at canopy top; f_light(i) propagates through the above layers.
  f_light = 0.0
  f_light(1) = 1.0
  do i = 2, nlayers
    ! All light passes through the gaps; the rest is attenuated by leaves
    fgap = min(max(vegn%f_gap(i-1), 0.0), 1.0)
    f_light(i) = f_light(i-1) * (fgap + (1.0 - fgap) * exp(-vegn%kp(i-1) * vegn%LAI_L(i-1)))
  end do

  ! ---- Photosynthesis loop across cohorts -----------------------------
  do i = 1, ncoh
    cc => vegn%cohorts(i)
    associate (sp => spdata(cc%species))

      if (cc%status == LEAF_ON .and. cc%Aleaf > zero_thld) then
        layer = max(1, min(cc%layer, nlayers))

        ! Ensure forcing%radiation is total SW (W m-2); convert to PAR with f_PAR.
        rad_top = f_light(layer) * f_PAR * forcing%radiation
        rad_net = f_light(layer) * f_PAR * forcing%radiation * 0.9

        p_surf = forcing%P_air
        TairK  = forcing%Tair
        Tair   = forcing%Tair - 273.16   ! degC (esat expects degC)

        cana_q   = (esat(Tair) * forcing%RH * mol_h2o) / (p_surf * mol_air)   ! kg/kg
        cana_co2 = forcing%CO2 * 1.0e-6                                        ! ppm -> mol/mol

        ! Water supply: convert W_supply (kg H2O / tree / step) to mol H2O m-2 leaf s-1.
        water_supply = max(0.0, cc%W_supply) / (cc%Aleaf * step_seconds * mol_h2o)

        fc = 0.0   ! assume no wet/snow cover effect

        call gs_Leuning(rad_top, rad_net, TairK, cana_q, cc%LAI, &
                        p_surf, water_supply, cc%species, sp%pt, &
                        cana_co2, cc%extinct, fc, cc%layer,      &
                        psyn, resp, wd, transp)

        ! Store outputs. acl (resp) is returned negative (-Rd/lai); gpp = psyn - resp = Ag/lai.
        cc%An_op  = psyn
        cc%An_cl  = -resp
        cc%gpp    = (psyn - resp) * mol_C * cc%Aleaf * step_seconds
        cc%transp = transp * mol_h2o * cc%Aleaf * step_seconds
        cc%w_scale = transp / max(wd, zero_thld)


        ! For drought mortality diagnostics (accumulate potential demand)
        wd1 = wd * mol_h2o * cc%Aleaf * step_seconds
        cc%totDemand = cc%totDemand + wd1
        cc%dailyWdmd = cc%dailyWdmd + wd1

      else
        ! No leaves => zero photosynthesis & transpiration
        cc%An_op   = 0.0
        cc%An_cl   = 0.0
        cc%gpp     = 0.0
        cc%transp  = 0.0
        cc%w_scale = 1.0
      end if

      ! NaN checks using ieee_is_nan for portability
      !if (ieee_is_nan(cc%gpp)) then
      !  write(*,*) 'Error: cc%gpp is NaN for cohort ', i, ' species ', cc%species
      !  stop 1
      !end if
      !if (ieee_is_nan(cc%transp)) then
      !  write(*,*) 'Error: transp is NaN, wd, transp, lai = ', wd, transp, cc%LAI
      !  stop 1
      !end if

    end associate
  end do

end subroutine vegn_photosynthesis

!============================================================================
subroutine gs_Leuning(rad_top, rad_net, tl, ea, lai, &
                   p_surf, ws, pft, pt, ca, kappa, f_w, layer, &
                   apot, acl, wd, transp)
  ! Note: included Yang Qi's corrections on:
  ! lai_eq, Ag_l, and gs_w (02/11/2026)
  use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
  implicit none

  ! ---- arguments
  real,    intent(in)   :: rad_top   ! PAR dn on top of the canopy, w/m2
  real,    intent(in)   :: rad_net   ! PAR net on top of the canopy, w/m2
  real,    intent(in)   :: tl        ! leaf temperature, degK
  real,    intent(in)   :: ea        ! specific humidity in the canopy air, kg/kg
  real,    intent(in)   :: lai       ! leaf area index
  real,    intent(in)   :: p_surf    ! surface pressure, Pa
  real,    intent(in)   :: ws        ! water supply, mol H20/(m2 of leaf s)
  integer, intent(in)   :: pft       ! species
  integer, intent(in)   :: pt        ! physiology type (C3 or C4)
  real,    intent(in)   :: ca        ! CO2 in canopy air, mol/mol dry air
  real,    intent(in)   :: kappa     ! canopy extinction coefficient
  real,    intent(in)   :: f_w       ! fraction of leaf wet/snow-covered
  integer, intent(in)   :: layer     ! canopy layer index
  real,    intent(out)  :: apot      ! net photosynthesis, mol C/(m2 leaf s)
  real,    intent(out)  :: acl       ! leaf respiration, mol C/(m2 leaf s)
  real,    intent(out)  :: wd, transp ! mol H2O/(m2 leaf s)

  ! ---- local vars
  ! photosynthesis
  real :: vm
  real :: kc, ko          ! Michaelis-Menten constants for CO2 and O2
  real :: ci
  real :: capgam          ! CO2 compensation point
  real :: k_ci
  real :: coef0, coef1
  real :: phi_Vm          ! Vm acclimation factor
  real :: vm_eff
  real :: Resp

  ! conductance related
  real :: b
  real :: ds              ! humidity deficit, kg/kg
  real :: hl              ! saturated specific humidity at leaf temp, kg/kg
  real :: do1

  ! new average computations
  real :: lai_eq
  real :: light_top
  real :: par_net
  real :: Ag
  real :: An
  real :: Ag_l
  real :: Ag_rb
  real :: anbar
  real :: gsbar
  real :: w_scale

  ! soil water stress
  real :: Ed, an_w, gs_w

  ! protected/clamped values
  real :: kappa_eff, f_w_eff, arg

  b   = 0.01
  do1 = 0.09 ! kg/kg

  ! Clamp wet fraction and kappa (extra safety)
  f_w_eff   = min(1.0, max(0.0, f_w))
  kappa_eff = max(kappa, ext_min)

  ! Convert Solar influx from W/(m^2) to mol_of_quanta/(m^2 s) PAR
  light_top = rad_top * rad_phot ! for the light_crit check
  par_net   = rad_net * rad_phot ! for lai_eq and leaf photosynthesis rate

  ! Humidity deficit, kg/kg
  call qscomp(tl, p_surf, hl)
  ds = max(hl - ea, 0.0)

  ! Guard LAI to avoid division by zero
  if (lai <= lai_min) then
     apot   = 0.0
     acl    = 0.0
     wd     = 0.0
     transp = 0.0
     return
  endif

  associate ( sp => spdata(pft) )
    !  ko=0.25   *exp(1400.0*(1.0/288.2-1.0/tl))*p_sea/p_surf
    !  kc=0.00015*exp(6000.0*(1.0/288.2-1.0/tl))*p_sea/p_surf
    !  vm=sp%Vmax*exp(3000.0*(1.0/288.2-1.0/tl))

    ! Weng, 2013-01-10
    ko = 0.248    * exp(35948.0/Rgas*(1.0/298.2-1.0/tl)) * p_sea/p_surf
    kc = 0.000404 * exp(59356.0/Rgas*(1.0/298.2-1.0/tl)) * p_sea/p_surf
    vm = sp%Vmax  * exp(24920.0/Rgas*(1.0/298.2-1.0/tl))

    !decrease Vmax due to aging of temperate deciduous leaves
    !(based on Wilson, Baldocchi and Hanson (2001)."Plant,Cell, and Environment", vol 24, 571-583)
    !! Turned off by Weng, 2013-02-01, since we can't trace new leaves
    !  if (sp%leafage_tau>0 .and. leafage>sp%leafage_onset) then
    !     vm=vm*exp(-(leafage-sp%leafage_onset)/sp%leafage_tau)
    !  endif

    ! capgam=0.209/(9000.0*exp(-5000.0*(1.0/288.2-1.0/tl))); - Foley formulation, 1986
    capgam = 0.5 * kc / ko * 0.21 * 0.209 ! Farquhar & Caemmerer 1982

    ! Find respiration for the whole canopy layer
    !  Resp=sp%gamma_resp*vm*lai /((layer-1)*1.0+1.0)  ! Weng, 2013-01-17 add '/ ((layer-1)*1.0+1.0)'

    ! 2014-09-03, for Nitrogen model: resp = D*(A + B*LMA)
    ! (A+B*LMA) = LNA, D=Vmax/LNA = 25E-6/0.0012 = 0.02 for a standard deciduous species
    !! Leaf resp as a function of nitrogen
    !  Resp=sp%gamma_resp*0.04*sp%LNA  & ! basal rate, mol m-2 s-1
    !       * exp(24920/Rgas*(1.0/298.2-1.0/tl))         & ! temperature scaled
    !       * lai                                        & ! whole canopy
    !       /((layer-1)*1.0+1.0)                         !
    !! as a function of LMA
    !  Resp=(sp%gamma_LNbase*sp%LNbase+sp%gamma_LMA*sp%LMA)  & ! basal rate, mol m-2 s-1
    !  Resp=sp%gamma_LNbase*(2.5*sp%LNA-1.5*sp%LNbase)     & ! basal rate, mol m-2 s-1

    ! Respiration for whole canopy (scales with LAI)
    Resp = sp%gamma_LN/seconds_per_year          & ! per seconds,  mol m-2 s-1
         * sp%LNA * lai / mol_c                 & ! whole canopy, mol m-2 s-1
         * exp(24920.0/Rgas*(1.0/298.2-1.0/tl))   ! temperature scaled

    ! Temperature effects (suppression at cold/hot)
    Resp = Resp / ((1.0+exp(0.4*(5.0-tl+TFREEZE))) &
                 * (1.0+exp(0.4*(tl-45.0-TFREEZE))))

    ! initialize
    Ag_l  = 0.0
    Ag_rb = 0.0
    Ag    = 0.0
    An    = -Resp
    anbar = -Resp / lai
    gsbar = b

    ! find the LAI level at which gross photosynthesis rates are equal
    if (light_top > light_crit) then

       if (pt == PT_C4) then
          coef0 = (1.0 + ds/do1) / sp%m_cond  ! Inverse of the VPD-adjusted Leuning slope (1/g1_eff)
          ci    = (ca + 1.6*coef0*capgam) / (1.0 + 1.6*coef0)

          if (ci > capgam) then
             vm_eff = vm * min(1.0, 18000.0 * ci)

             ! Beer's law: light absorbed per unit leaf area at depth L is
             ! kappa*par_net*exp(-kappa*L)
             ! lai_eq = -log(vm_eff/(sp%alpha_ps*kappa*par_net))/kappa
             arg = vm_eff / max(sp%alpha_ps*kappa_eff*par_net, zero_thld)
             if (arg > zero_thld) then
                lai_eq = -log(arg) / kappa_eff
             else
                lai_eq = lai ! capacity-limited throughout the canopy
             endif
             lai_eq = min(max(0.0, lai_eq), lai)

             Ag_l  = sp%alpha_ps * par_net * (exp(-lai_eq*kappa_eff) - exp(-lai*kappa_eff))
             Ag_rb = vm_eff * lai_eq

             Ag = (Ag_l + Ag_rb) / ((1.0+exp(0.4*(5.0-tl+TFREEZE))) &
                                  * (1.0+exp(0.4*(tl-45.0-TFREEZE))))

             An    = Ag - Resp
             anbar = An / lai

             if (anbar > zero_thld) then
                gsbar = anbar / (ci - capgam) / coef0
             endif
          endif

       else  ! C3
          coef0 = (1.0 + ds/do1) / sp%m_cond ! Inverse of the VPD-adjusted Leuning slope (1/g1_eff)
          coef1 = kc * (1.0 + 0.209/ko)
          ci    = (ca + 1.6*coef0*capgam) / (1.0 + 1.6*coef0)
          k_ci  = (ci - capgam) / (ci + coef1)
          ! Vm acclimation to elevated CO2 (saturating form); phi = 1 at CO2_ref, capped at 1 below it
          phi_Vm = min(1.0,(1.0+k_Vm)*CO2_ref/(ca*1.0e6 + k_Vm*CO2_ref))
          vm_eff = vm * phi_Vm * min(k_ci, 0.5)

          if (ci > capgam) then
             ! Beer's law: light absorbed per unit leaf area at depth L is
             ! kappa*par_net*exp(-kappa*L)
             ! lai_eq=-log(vm_eff*(ci+2*capgam)/(ci-capgam)/(sp%alpha_ps*kappa*par_net))/kappa
             arg = vm_eff * (ci + 2.0*capgam) / &
                   max((ci - capgam) * sp%alpha_ps * kappa_eff * par_net, zero_thld)
             if (arg > zero_thld) then
                lai_eq = -log(arg) / kappa_eff
             else
                lai_eq = lai ! capacity-limited throughout the canopy
             endif
             lai_eq = min(max(0.0, lai_eq), lai)

             Ag_l  = sp%alpha_ps * (ci-capgam)/(ci+2.0*capgam) * par_net  &
                   * (exp(-lai_eq*kappa_eff) - exp(-lai*kappa_eff))
             Ag_rb = vm_eff * lai_eq

             Ag = (Ag_l + Ag_rb) / ((1.0+exp(0.4*(5.0-tl+TFREEZE))) &
                                  * (1.0+exp(0.4*(tl-45.0-TFREEZE))))

             An    = Ag - Resp
             anbar = An / lai

             if (anbar > zero_thld) then
                gsbar = anbar / (ci - capgam) / coef0
             endif
          endif
       endif

    endif ! light_top > light_crit

    ! Wet/snow-covered leaf scaling
    an_w = anbar * (1.0 - sp%ps_wet * f_w_eff)
    gs_w = gsbar * (1.0 - sp%ps_wet * f_w_eff) ! ! Yang Qi's correction (09/24, no 1.56)
    if (gs_w > gs_lim) then
       if (an_w > zero_thld) an_w = an_w * gs_lim / gs_w
       gs_w = gs_lim
    endif
  end associate

  ! Water availability diagnostic demand
  Ed = gs_w * ds * mol_air / mol_h2o

  if (Ed > ws) then
     w_scale = ws / Ed
     gs_w = w_scale * gs_w
     if (an_w > zero_thld) an_w = an_w * w_scale
     if (an_w < zero_thld .and. gs_w > b) gs_w = b
  endif

  apot   = an_w
  acl    = -Resp / lai
  transp = min(ws, Ed)   ! mol H2O/(m2 leaf s)
  wd     = Ed

  ! Error check
  if (ieee_is_nan(transp)) then
     write(*,*) 'ws, Ed = ', ws, Ed
     stop '"transp" is a NaN'
  endif
end subroutine gs_Leuning

! ============================================================================
! Copied from LM4-ESM4_2021.02: vegn_radiation.F90
subroutine twostream(mu,mu_bar,LAI,albedo_g,phi1,phi2,rl,tl, &
                     transm_dir, scatter_dir, albedo_dir,    &
                     transm_dif, albedo_dif )

  implicit none
  real, intent(in)  :: mu         ! cosine of direct light zenith angle
  real, intent(in)  :: mu_bar     ! average inverse diffuse optical depth per unit leaf area
  real, intent(in)  :: LAI        ! leaf area index
  real, intent(in)  :: albedo_g   ! ground surface albedo
  real, intent(in)  :: phi1, phi2 ! coefficients of expression for G_mu
  real, intent(in)  :: rl         ! reflectivity of leaves
  real, intent(in)  :: tl         ! transmittance of leaves
  ! output
  real, intent(out) :: transm_dir ! canopy transmittance for direct beam -- that
                                  ! is, the part of the beam that passes through
                                  ! the canopy untouched
  real, intent(out) :: scatter_dir! part of direct beam scattered down, at the
                                  ! bottom of the canopy
  real, intent(out) :: albedo_dir ! overall land surface albedo for direct beam
  real, intent(out) :: transm_dif ! canopy transmittance for diffuse incident light
  real, intent(out) :: albedo_dif ! overall land surface albedo for diffuse incident light

  ! ---- local vars
  real :: G_mu        ! relative projected leaf area in direction of direct beam
  real :: K           ! optical depth for direct beam per unit LAI
  real :: g1,g2,g3,g4 ! coefficients in the two-stream equation
  real :: kappa       ! eigenvalue of free solution
  real :: a_up, b_up, c_up ! coefficients of upward diffuse light flux
  real :: a_dn, b_dn, c_dn ! coefficients of downward diffuse light flux
  real :: x1,x2       ! intermediate coefficients
  real :: a11,a12,a21,a22, d1,d2 ! coefficients of linear system
  real :: D           ! determinant of the matrix
  real :: A,B         ! coefficients of diffuse light function
  real :: dif_dn_bot, dif_up_bot, dif_up_top

  real, parameter :: eta = 6.0  ! this value is suitable only for uniform leaf
                                ! angular distribution !!!

  ! calculate coefficients of optical path
  G_mu = phi1 + phi2 * mu
  K = G_mu/mu

  ! given optical parameters, calculate coefficients of basic equation
  g1 = (1-(rl+tl)/2+(rl-tl)/eta)/mu_bar
  g2 = (  (rl+tl)/2+(rl-tl)/eta)/mu_bar
  g3 = G_mu*((rl+tl)/2+mu*(rl-tl)/eta/G_mu)
  g4 = G_mu*((rl+tl)/2-mu*(rl-tl)/eta/G_mu)

  ! calculate eigenvalue of free solution (=exponent coefficient of
  ! free solution, notes 12)
  kappa = sqrt(g1**2-g2**2)

  ! calculate forced term coefficients for diffuse light intensity
  c_up = ( K*g3-g1*g3-g2*g4)/(K*K-g1*g1+g2*g2)
  c_dn = (-K*g4-g1*g4-g2*g3)/(K*K-g1*g1+g2*g2)
  ! calculate intermediate coefficients for solution
  x1 = g1+g2+kappa; x2 = g1+g2-kappa

  !write(*,*)mu,K,g1,g2,g3,g4,c_up,c_dn

  ! calculate coefficients of the matrix
  a11 = x2
  a12 = x1
  d1  = -c_dn
  a21 = exp(kappa*LAI)*(x1-albedo_g*x2)
  a22 = exp(-kappa*LAI)*(x2-albedo_g*x1)
  d2  = exp(-K*LAI)*(albedo_g*c_dn + albedo_g*mu - c_up)
  ! solve the equation system
  D = a11*a22-a12*a21
  A = (d1*a22-d2*a12)/D
  B = (a11*d2-a21*d1)/D

  ! calculate coefficients of the diffuse light solution
  a_up = A*x1; b_up=B*x2
  a_dn = A*x2; b_dn=B*x1

  ! calculate downward diffuse light at the bottom of the canopy
  dif_dn_bot = a_dn*exp(kappa*LAI) + b_dn*exp(-kappa*LAI)+c_dn*exp(-K*LAI)
  dif_up_bot = a_up*exp(kappa*LAI) + b_up*exp(-kappa*LAI)+c_up*exp(-K*LAI)

  ! calculate canopy transmittance and scattered part for direct light
  scatter_dir = dif_dn_bot/mu; ! scatter
  transm_dir  = exp(-K*LAI); ! transmittance for unmolested direct light

  ! calculate canopy reflectance for direct light
  dif_up_top = a_up + b_up + c_up
  albedo_dir = dif_up_top/mu

  ! calculate upward diffuse light at the top of the canopy
  ! no need to recalculate D, since the matrix is the same
  d1 = 1.0
  d2 = 0.0
  A = (d1*a22-d2*a12)/D
  B = (a11*d2-a21*d1)/D

  ! calculate coefficients of the diffuse light solution
  a_up = A*x1; b_up=B*x2
  a_dn = A*x2; b_dn=B*x1

  transm_dif = a_dn*exp(kappa*LAI) + b_dn*exp(-kappa*LAI)
  albedo_dif = a_up + b_up

end subroutine twostream

!============================================================================
subroutine vegn_respiration(forcing,vegn)
  implicit none
  type(climate_data_type),intent(in)  :: forcing
  type(vegn_tile_type), target, intent(inout) :: vegn

  !---------local var ---------
  type(cohort_type), pointer :: cc
  real :: TairK     ! air temperature, degK
  real :: tf,tfs ! thermal inhibition factors for above- and below-ground biomass
  real :: r_leaf, r_stem, r_root
  real :: Acambium  ! cambium area, m2/tree
  real :: fnsc ! used to regulation respiration rate
  integer :: i

  !-----------------------
  ! Climatic scalars
  TairK = forcing%tair
  tf  = exp(9000.0*(1.0/298.16-1.0/tairK)) ! temperature response function
  !  tfs = thermal_inhibition(tsoil)  ! original
  tfs = tf ! Rm_T_response_function(tsoil) ! Weng 2014-01-14

  do i = 1, vegn%n_cohorts
     cc => vegn%cohorts(i)
     associate ( sp => spdata(cc%species) )
       ! With nitrogen model, leaf respiration is a function of leaf nitrogen
       fnsc = min(max(0.0,cc%nsc/cc%NSCmax-0.05),1.0)
       Acambium = PI * cc%DBH * cc%height * 1.2

       ! r_leaf = fnsc*sp%gamma_LN  * cc%OrganN(I_LF) * tf * dt_fast_yr  ! tree-1 step-1
       r_leaf   = cc%An_cl * mol_C * cc%Aleaf * step_seconds
       r_stem   = fnsc*sp%gamma_SW * Acambium * tf * dt_fast_yr ! kgC tree-1 step-1
       r_root   = fnsc*sp%gamma_FR * cc%OrganN(I_RT) * tf * dt_fast_yr ! root respiration ~ root N

       ! Total Respiration and NPP
       cc%resl = r_leaf + r_stem ! tree-1 step-1
       cc%resr = r_root          ! tree-1 step-1
       cc%resp = cc%resl + cc%resr + cc%resg/steps_per_day   !kgC tree-1 step-1
       cc%resp = min(cc%resp,max(0.0,cc%nsc+cc%gpp)) ! cannot exceed available C
       cc%npp  = cc%gpp  - cc%resp ! kgC tree-1 step-1

       ! Update NSC
       cc%nsc = cc%nsc + cc%npp
     end associate
  enddo ! all cohorts

end subroutine vegn_respiration

!===========================================================================
! Weng, 04/08/2026, Nitrogen fixation, Must be called after vegn_respiration
subroutine vegn_N_fixation(forcing,vegn)
  implicit none
  type(climate_data_type),intent(in)  :: forcing
  type(vegn_tile_type), target, intent(inout) :: vegn

  !---------local var ---------
  type(cohort_type), pointer :: cc
  real :: TairK, tf     ! air temperature (K) and thermal inhibition factor
  real :: fnsc ! used to regulation metabolic rate
  real :: Nfix_max, Cfix_max  ! Maximum N fixation rate and N fixation carbon cost
  real :: Nobl, Nfac ! Obligate and Faculative N fixation rates
  real :: Cobl, Cfac ! Carbon costs of obligate (from NSC) and faculative (from facuC) N fixation
  real :: Cmtn       ! Maintenance respiration for N fixation function (including obligate and facultative)
  integer :: i

  !-----------------------
  TairK = forcing%tair ! K
  tf  = exp(9000.0*(1.0/298.16-1.0/tairK)) ! temperature response function
  do i = 1, vegn%n_cohorts
     cc => vegn%cohorts(i)
     associate ( sp => spdata(cc%species) )
       ! Check if this cohort is N fixer
       if((sp%S_facuN+sp%R0_Nfix)*C0_Nfix < zero_thld)then
         cycle ! Not a N fixer, or C0_Nfix is not properly assigned
       endif

       ! ----- Nitrogen fixation (Obligate and Faculative) ------
       Nobl = 0.0; Cobl = 0.0
       Nfac = 0.0; Cfac = 0.0
       Cmtn = 0.0
       ! Obligate N fixation (controlled by sp%R0_Nfix), paid from NSC
       if(sp%R0_Nfix > zero_thld) then
          fnsc     = min(max(0.0,cc%nsc/cc%NSCmax-0.05),1.0)
          Nfix_max = sp%R0_Nfix * cc%OrganC(I_RT) * fnsc * tf * dt_fast_yr ! kgN tree-1 step-1
          Cfix_max = Max(0.2 * cc%nsc, 0.0) ! NSC available for N fixation
          Nobl = Min(Nfix_max, Cfix_max/C0_Nfix) ! Carbon limited N fixation rate
          Cobl = Nobl * C0_Nfix
       endif

       ! Facultative N fixation (controlled by sp%S_facuN), paid from facuC
       ! I will test two additional C cost for facultative N fixation:
       ! 1) Maintenance cost for N fixation machinery
       ! 2) Higher C fixation cost for faculative N fixation
       ! cc%facuC is filled in vegn_growth with the C re-allocated due to N deficit
       if(cc%facuC > zero_thld) then
          Cfac = cc%facuC / steps_per_day ! Carbon used for faculative N fixation
          Nfac = Cfac / (C0_Nfix + C0_Nfacu)
          cc%facuC = cc%facuC - Cfac
       endif

       ! N fixation maintenance cost for N fixers
       if(sp%R0_Nfix > zero_thld .or. sp%S_facuN > zero_thld) then
          Cmtn = min(0.05*cc%nsc, cc%resr * f_NfixM)
          cc%resr = cc%resr + Cmtn
       endif

       ! N fixation rate and carbon cost
       cc%fixedN = Nobl + Nfac
       cc%resn   = Cobl + Cfac ! Nitrogen fixation resp, tree-1 step-1

       ! Update Respiration, NPP, NSC, and NSN
       cc%resp = cc%resp + cc%resn + Cmtn ! Plant total resp, kgC tree-1 step-1
       cc%npp  = cc%npp  - cc%resn - Cmtn ! kgC tree-1 step-1
       cc%nsc  = cc%nsc  - Cmtn - Cobl     ! Obligate and maintenance cost only; facultative cost is paid from facuC
       cc%NSN  = cc%NSN  + cc%fixedN
     end associate
  enddo ! all cohorts
end subroutine vegn_N_fixation

!=====================================================
! Weng, 2016-11-28
subroutine vegn_N_uptake(vegn, tsoil)
  implicit none
  type(vegn_tile_type), target, intent(inout) :: vegn
  real, intent(in) :: tsoil ! average temperature of soil, degK

  !-------local var
  type(cohort_type),pointer :: cc
  real    :: totNup    ! kgN m-2
  real    :: avgNup
  real    :: rho_N_up,TotFR   ! actual N uptake rate
  integer :: i

  !! Nitrogen uptake parameter
  ! It considers competition here. How much N one can absorp depends on
  ! how many roots it has and how many roots other individuals have.
  TotFR  = 0.0
  vegn%N_uptake = 0.0
  if(vegn%mineralN > zero_thld)then
     do i = 1, vegn%n_cohorts
        cc => vegn%cohorts(i)
        associate (sp => spdata(cc%species))
        !A scheme for deciduous to get enough N:
        !cc%NSNmax = sp%fNCmax*(cc%bl_max/(sp%CN0(I_LF)*sp%leafLS)+cc%br_max/sp%CN0(I_RT))
        if(cc%NSN < cc%NSNmax) &
          TotFR = TotFR + cc%OrganC(I_RT) * cc%nindivs

        end associate
     enddo
     ! M-M equation for Nitrogen absoption, McMurtrie et al. 2012, Ecology & Evolution
     ! rate at given root biomass and period of time
     if(TotFR>0.0)then
        ! Add a temperature response equation herefor rho_N_up0 (Zhu Qing 2016)
        ! rho_N_up = 1.-exp(-rho_N_up0 * TotFR/(TotFR0+TotFR) * hours_per_year * dt_fast_yr) ! rate at given root density and time period
        rho_N_up = rho_N_up0 * TotFR/(TotFR0+TotFR) * hours_per_year * dt_fast_yr
        totNup = rho_N_up * vegn%mineralN * exp(9000.0 * (1./298.16 - 1./tsoil)) ! kgN m-2 time step-1
        avgNup = totNup / TotFR ! kgN time step-1 kg roots-1
        ! Nitrogen uptaken by each cohort, N_uptake
        vegn%N_uptake = 0.0
        do i = 1, vegn%n_cohorts
           cc => vegn%cohorts(i)
           cc%N_uptake  = 0.0
           if(cc%NSN < cc%NSNmax)then
               cc%N_uptake = min(cc%OrganC(I_RT)*avgNup, cc%NSNmax- cc%NSN)
               cc%nsn      = cc%nsn   + cc%N_uptake
               cc%NupYr    = cc%NupYr + cc%N_uptake
               ! subtract N from mineral N
               vegn%mineralN = vegn%mineralN - cc%N_uptake * cc%nindivs
               vegn%N_uptake = vegn%N_uptake + cc%N_uptake * cc%nindivs
           endif
        enddo
        cc =>null()
     endif ! TotFR>0
  endif
end subroutine vegn_N_uptake

!==========================================================================
subroutine vegn_N_deposition(forcing, vegn, dt)
  ! Weng, 05/15/2023, 04/23/2026: Nitrogen deposition, fast time (hourly)
  implicit none
  type(climate_data_type),intent(in):: forcing
  type(vegn_tile_type), intent(inout) :: vegn
  real                , intent(in)    :: dt

  ! Update mineral N pool (mineralN)
  vegn%mineralN = vegn%mineralN + forcing%N_input * dt ! N_input is yearly
end subroutine vegn_N_deposition

!============================================================================
!========================== Daily subroutines ===============================
!============================================================================
! Weng, 08/23/2022: time counter, update cohort ages and the time of them
!                   staying in the first layer
subroutine vegn_age (vegn,t_yr) ! daily
  implicit none
  type(vegn_tile_type), target, intent(inout) :: vegn
  real, intent(in) :: t_yr ! step length (year), 1.0/365.0

  !----- local var --------------
  type(cohort_type),pointer :: cc
  integer :: i

  vegn%age = vegn%age + t_yr ! Tile age
  ! Update cohort ages
  do i = 1, vegn%n_cohorts
     cc => vegn%cohorts(i)
     cc%CO2_c = vegn%CO2_c ! for FACE-MDS
     ! Update cohort age
     cc%age = cc%age + t_yr
     ! Update time in the top layer
     if (cc%layer == 1) cc%topyear = cc%topyear + t_yr
  enddo
end subroutine vegn_age

!============================================================================
subroutine vegn_phenology(vegn)  ! daily step
  ! Updated by Weng, 06-04-2021
  implicit none
  type(vegn_tile_type), target, intent(inout) :: vegn

  ! ---- local vars
  type(cohort_type), pointer :: cc
  real    :: gdd_ON, Tc_OFF
  logical :: SpTrig(0:MSPECIES)  ! species starting a growing season today
  logical :: DoReset(vegn%n_cohorts) ! grass cohorts to be reset today
  logical :: PhenoON, PhenoOFF
  integer :: i

  ! -------------- update vegn GDD and tc_pheno ---------------------------
  vegn%tc_pheno = vegn%tc_pheno * 0.8 + vegn%Tc_daily * 0.2  ! C
  do i = 1, vegn%n_cohorts
    cc => vegn%cohorts(i)
    associate (sp => spdata(cc%species))
      if (sp%phenotype == 0) then  ! deciduous species
        if (cc%status == LEAF_ON) then
          cc%ngd = min(366, cc%ngd + 1)
          if (cc%ngd > Days_thld) cc%ALT = cc%ALT + min(0.0, vegn%tc_pheno - sp%tc0_off)
          if (cc%dailyWdmd > zero_thld) then
            cc%AWD = 0.9 * cc%AWD + 0.1 * (cc%dailyTrsp / cc%dailyWdmd)
          end if
        else  ! cc%status == LEAF_OFF
          cc%ndm = cc%ndm + 1
          if (vegn%tc_pheno < T0_chill) cc%ncd = cc%ncd + 1
          ! Keep gdd as zero in early non-growing season when ndm < Days_thld
          if (cc%ndm > Days_thld) then
            cc%gdd = cc%gdd + max(0.0, vegn%tc_pheno - T0_gdd)
          end if
        end if  ! cc%status
      end if  ! sp%phenotype == 0
    end associate
  end do

  ! --------- Change phenology status -------------------------------------
  ! Turn ON the phenology of deciduous species
  DoReset(:) = .false.  ! vegn%n_cohorts
  SpTrig(:)  = .false.  ! 0:MSPECIES
  do i = 1, vegn%n_cohorts
    cc => vegn%cohorts(i)
    associate (sp => spdata(cc%species))
      cc%firstday = .false.
      if (sp%phenotype == 0) then
        gdd_ON  = sp%gdd_par1 + sp%gdd_par2 * exp(sp%gdd_par3 * cc%ncd)  ! leaf green-up threshold
        PhenoON = (cc%status /= LEAF_ON)                                  &
               .and. (cc%gdd > gdd_ON .and. vegn%tc_pheno > sp%tc0_on)    &  ! thermal
               .and. (vegn%thetaS > sp%betaON .and. cc%ndm > Days_thld)   &  ! water + min dormancy
               .and. (.not. (sp%lifeform == 0 .and. cc%layer > MaxGrassLyr)) ! grasses only in low layers
        if (PhenoON) then
          cc%status   = LEAF_ON
          cc%firstday = .true.

          cc%gdd_ON = gdd_ON
          cc%gdd    = 0.0
          cc%ncd    = 0
          cc%ndm    = 0
          cc%AWD    = 1.0

          ! Setup initial water potentials
          cc%psi_s0   = maxval(vegn%psi_soil(:))
          cc%psi_stem = cc%psi_s0
          cc%psi_leaf = cc%psi_stem - HT2MPa(cc%height)
        end if

        ! Mark grass species to be reset at the first day of a growing season
        if (sp%lifeform == 0 .and. cc%firstday .and.              &
            cc%age >= ResetAge .and. cc%nindivs > zero_thld)  &
          SpTrig(cc%species) = .true.
      else
        cc%status = LEAF_ON  ! evergreen species
      endif
    end associate
  end do

  ! Pool all the cohorts of the grass species in SpTrig
  do i = 1, vegn%n_cohorts
    cc => vegn%cohorts(i)
    DoReset(i) = SpTrig(cc%species) .and. cc%age >= ResetAge .and. cc%nindivs > zero_thld
  enddo

  ! ---------- Reset deciduous grasses, pooled by species -------------------
  if (any(DoReset)) then
    call reset_grass_cohorts(vegn, DoReset)
  endif
  if (any(vegn%cohorts(1:vegn%n_cohorts)%firstday)) call vegn_RelayerCohorts(vegn)

  ! ---------- Turn OFF a growing season -----------------------------------
  do i = 1, vegn%n_cohorts
    cc => vegn%cohorts(i)
    associate (sp => spdata(cc%species))
      if (sp%phenotype == 0) then
        ! Critical temperature triggering leaf-off
        Tc_OFF = sp%tc0_off - 5.0 * exp(-0.05 * (cc%ngd - N0_GD))
        PhenoOFF = (cc%status == LEAF_ON .and. cc%ngd > Days_thld) .and. &
                   ((cc%ALT < cold_thld .and. vegn%tc_pheno < Tc_OFF) .or. &
                    (vegn%thetaS < sp%betaOFF))

        if (PhenoOFF) then
          cc%status = LEAF_OFF
          cc%Tc_OFF = Tc_OFF
          cc%gdd    = 0.0
          cc%ngd    = 0
          cc%ALT    = 0.0
          cc%AWD    = 1.0
        end if
        call Seasonal_fall(cc, vegn)  ! leaf fall
      end if
    end associate
  end do
end subroutine vegn_phenology

!-------------------------------------------------------------------------------
subroutine Seasonal_fall(cc,vegn)
  !@sum leaf and stem fall for deciduous trees and grasses
  !@+   DAILY call.
  !@+   added by Weng, 12-03-2017

  implicit none
  type(cohort_type), intent(inout) :: cc
  type(vegn_tile_type), intent(inout) :: vegn
    !------local var -----------
  real :: loss_coarse, loss_fine, lossN_coarse, lossN_fine
  real :: dAleaf
  real :: dB(3), dN(3) ! C and N lost from leaf, fine root, and stem (I_LF, I_RT, I_SW)
  real :: dWLeaf, dWStem      ! per day
  real :: leaf_fall_rate, root_mort_rate      ! per day

  leaf_fall_rate = 0.05
  root_mort_rate = 0.025
  !End a growing season: leaves fall for deciduous
  associate (sp => spdata(cc%species) )
  if(cc%status == LEAF_OFF .AND. cc%OrganC(I_LF) > zero_thld)then
     dB(I_LF) = min(leaf_fall_rate * cc%bl_max, cc%OrganC(I_LF))
     dB(I_RT) = min(root_mort_rate * cc%br_max, cc%OrganC(I_RT))  ! Just for test: keep roots
     if(sp%lifeform == 0)then  ! grasses
         dB(I_SW) = MIN(1.0,dB(I_LF)/cc%OrganC(I_LF)) * cc%OrganC(I_SW)
         dN(I_SW) = MIN(1.0,dB(I_LF)/cc%OrganC(I_LF)) * cc%OrganN(I_SW)
         dWStem   = MIN(1.0,dB(I_LF)/cc%OrganC(I_LF)) * cc%W_sw
     else
         dB(I_SW) = 0.0 ! trees
         dN(I_SW) = 0.0 ! trees
         dWStem   = 0.0
     endif
     ! Nitrogen and water out
     dN(I_LF) = dB(I_LF)/cc%OrganC(I_LF) * cc%OrganN(I_LF)
     dWLeaf = cc%W_lf * dB(I_LF)/cc%OrganC(I_LF)
     dAleaf = BL2Aleaf(dB(I_LF),cc)
     if(cc%OrganC(I_RT)>0)then
        dN(I_RT) = dB(I_RT)/cc%OrganC(I_RT) * cc%OrganN(I_RT)
     else
        dN(I_RT) = 0.0
     endif

     ! Release plant water to the soil (infiltrates at the next fast step)
     vegn%W_return = vegn%W_return + cc%nindivs*(dWLeaf+dWStem)
     cc%W_lf = max(0.0, cc%W_lf - dWLeaf)
     cc%W_sw = max(0.0, cc%W_sw - dWStem)

     !Retranslocation to NSC and NSN
     cc%nsc = cc%nsc + l_fract  * sum(dB)
     cc%NSN = cc%NSN + retransN * sum(dN)
     !update plant pools
     cc%OrganC(I_LF:I_SW) = cc%OrganC(I_LF:I_SW) - dB ! stem only for grass
     if(cc%OrganC(I_LF)<0.0001) cc%leafage = 0.0

     cc%OrganN(I_LF:I_SW) = cc%OrganN(I_LF:I_SW) - dN

     !update NPP for leaves, fine roots, and wood
     cc%OrganG(I_LF:I_SW) = cc%OrganG(I_LF:I_SW) - l_fract * dB
     cc%Aleaf   = BL2Aleaf(cc%OrganC(I_LF),cc)
     cc%LAI     = vegn%CAI_L(cc%layer)*cc%Aleaf/(cc%Acrown *(1.0-sp%f_cGap))

     !put C and N into soil pools:  Substraction of C and N from leaf and root pools
     loss_coarse  = (1.-l_fract) * cc%nindivs * (dB(I_SW)+dB(I_LF) - dAleaf * LMAmin)
     loss_fine    = (1.-l_fract) * cc%nindivs * (dB(I_RT)           + dAleaf * LMAmin)
     lossN_coarse = (1.-retransN)* cc%nindivs * (dN(I_SW)+dN(I_LF) - dAleaf * sp%LNbase)
     lossN_fine   = (1.-retransN)* cc%nindivs * (dN(I_RT)           + dAleaf * sp%LNbase)

     vegn%dailyLFLIT = vegn%dailyLFLIT + (1.-l_fract) * cc%nindivs * dB(I_LF)
     vegn%SOC(1) = vegn%SOC(1) + fsc_fine * loss_fine  + fsc_wood * loss_coarse
     vegn%SON(1) = vegn%SON(1) + fsc_fine * lossN_fine + fsc_wood * lossN_coarse
     vegn%SOC(2) = vegn%SOC(2) + (1.-fsc_fine) * loss_fine  + (1.-fsc_wood) * loss_coarse
     vegn%SON(2) = vegn%SON(2) + (1.-fsc_fine) * lossN_fine + (1.-fsc_wood) * lossN_coarse

     !annual N from plants to soil
     vegn%NorgP2S = vegn%NorgP2S + lossN_fine + lossN_coarse
  endif
  end associate

end subroutine Seasonal_fall

!============================================================================
!======================== Plant growth ======================================
!============================================================================
subroutine vegn_growth(vegn)
  ! updates cohort biomass pools, LAI, and height using accumulated
  ! C_growth and bHW_gain
  implicit none
  type(vegn_tile_type), target, intent(inout) :: vegn

  ! ---- local vars
  type(cohort_type), pointer :: cc    ! current cohort
  real :: LFR_deficit, LF_deficit, FR_deficit
  real :: G_LFR      ! amount of carbon spent on leaf and root growth
  real :: Csupply, Gtot
  real :: dB(N_ORGANS)  ! growth of leaf, root, sapwood, heartwood (always 0), and seeds (kgC/individual)
  real :: transC, CforN  ! C re-allocated to stems due to N deficit, and the part for facultative N fixation
  real :: Ndemand, Nsupply, extraN, r_N_SD     ! nitrogen supply/demand ratio
  real :: DBH0       ! the DBH before growth
  integer :: i, j, k

  ! Allocate C_gain to tissues
  do i = 1, vegn%n_cohorts
    cc => vegn%cohorts(i)

    ! Skip non-growing season
    if (cc%status == LEAF_OFF) then
      cc%resg = 0.0  ! zero growth respiration
      cycle
    end if

    ! Get carbon and nitrogen available from NSC/NSN pools
    call fetch_CN_for_growth(cc, Csupply, Nsupply)  ! Weng, 2017-10-19

    associate (sp => spdata(cc%species))

      ! --- Allocate carbon to plant pools --------------------------------
      dB = 0.0 ! heartwood is not grown directly: dB(I_HW) stays 0.0
      LF_deficit  = max(0.0, cc%bl_max - cc%OrganC(I_LF))
      FR_deficit  = max(0.0, cc%br_max - cc%OrganC(I_RT))
      LFR_deficit = LF_deficit + FR_deficit

      ! Carbon spent on leaf+root growth (bounded by fLFR_max * Csupply)
      G_LFR = max(min(LFR_deficit, fLFR_max * Csupply), 0.0)

      ! Distribute between leaves and roots
      dB(I_LF) = min(max(0.0, (G_LFR * cc%bl_max + cc%bl_max * cc%OrganC(I_RT) - cc%br_max * cc%OrganC(I_LF)) / &
                          (cc%bl_max + cc%br_max)), G_LFR)

      if ((G_LFR - dB(I_LF)) > FR_deficit) dB(I_LF) = G_LFR - FR_deficit
      dB(I_RT) = G_LFR - dB(I_LF)

      ! Sapwood and seed allocation (trees, top layer, mature)
      if (cc%layer == 1 .and. cc%age > sp%AgeRepro) then
        dB(I_SD) = sp%v_seed * (Csupply - G_LFR)
        dB(I_SW) = (1.0 - sp%v_seed) * (Csupply - G_LFR)
      else
        dB(I_SD) = 0.0
        dB(I_SW) = Csupply - G_LFR
      end if

      ! For grasses: temporary scheme — allocate seeds in all layers
      if (sp%lifeform == 0) then
        dB(I_SD) = dB(I_SD) + sp%v_seed * G_LFR
        dB(I_RT) = (1.0 - sp%v_seed) * dB(I_RT)
        dB(I_LF) = (1.0 - sp%v_seed) * dB(I_LF)
        G_LFR    = dB(I_LF) + dB(I_RT)
      end if

      ! ------------ Updated 2026-01-21 (from scheme 2019-05-21) ----------
      ! Nitrogen adjustment: if Nsupply < Ndemand, reduce leaf/root/seed
      ! allocations proportionally and move the carbon surplus to wood
      ! and, for facultative N fixers, to the facuC pool.
      Ndemand = sum(dB / sp%CN0) ! dB(I_HW) = 0, so heartwood adds no demand

      if (Ndemand > zero_thld .and. Nsupply < Ndemand) then
        r_N_SD = max(0.0, Nsupply / Ndemand)
        transC = (1.0 - r_N_SD) * (dB(I_LF) + dB(I_RT) + dB(I_SD)) ! C re-allocated due to N deficit

        ! Facultative N fixation: move part of transC from NSC to facuC
        if (sp%S_facuN > zero_thld .and. cc%NSN < cc%NSNmax) then
          CforN    = sp%S_facuN * transC
          cc%facuC = cc%facuC + CforN
          cc%NSC   = cc%NSC   - CforN ! Deducted from nsc
          transC   = transC   - CforN ! Deducted from transC (to be going to sapwood)
        end if

        dB(I_SW) = dB(I_SW) + transC
        dB(I_LF) = r_N_SD * dB(I_LF)
        dB(I_RT) = r_N_SD * dB(I_RT)
        dB(I_SD) = r_N_SD * dB(I_SD)
      end if

      ! --- Update plant pools -------------------------------------------
      Gtot    = sum(dB(:)) ! dB(I_HW) is always 0.
      cc%NSC  = cc%NSC - Gtot
      cc%resg = f_respG * Gtot ! Will be deducted from NSC in vegn_respiration

      cc%OrganC = cc%OrganC + dB

      ! Update leaf age (simple mixing)
      if (dB(I_LF) > zero_thld) cc%leafage = (cc%OrganC(I_LF) - dB(I_LF)) / cc%OrganC(I_LF) * cc%leafage
      cc%leafage = cc%leafage + 1.0 / 365.0

      ! --- Update nitrogen pools ----------------------------------------
      ! Leaf, root, and seed N follow their C/N ratios; sapwood takes the remaining N
      do j = I_LF, I_SD
        if (j == I_SW .or. j == I_HW) cycle
        cc%OrganN(j) = cc%OrganN(j) + dB(j) / sp%CN0(j)
      end do

      cc%OrganN(I_SW) = cc%OrganN(I_SW) + f_N_add * cc%NSN + &
               (Nsupply - dB(I_LF) / sp%CN0(I_LF) - dB(I_RT) / sp%CN0(I_RT) - dB(I_SD) / sp%CN0(I_SD))

      extraN  = max(0.0, cc%OrganN(I_SW) - cc%OrganC(I_SW) / sp%CN0(I_SW))
      cc%OrganN(I_SW)  = cc%OrganN(I_SW) - extraN
      cc%NSN  = cc%NSN + extraN - f_N_add * cc%NSN - Nsupply

      ! Accumulated C allocated to leaf, root, sapwood, heartwood (0), and seed
      cc%OrganG = cc%OrganG + dB

      ! --- Update plant architecture ------------------------------------
      DBH0 = cc%DBH
      call BM2Architecture(cc, cc%OrganC(I_SW) + cc%OrganC(I_HW))

      ! Update Ktrunk with new sapwood
      k = max(min(cc%Nrings, Ysw_max), 1)
      cc%Kx(k)    = NewWoodKx(cc)
      cc%Lring(k) = HT2Lpath(cc%height)
      cc%Ktrunk   = cc%Ktrunk + 0.25 * PI * (cc%DBH**2 - DBH0**2) * cc%Kx(k) / cc%Lring(k)

    end associate
  end do

  cc => null()
end subroutine vegn_growth

!------------------------ Calculate carbon and nitrogen supply ------------------------
subroutine fetch_CN_for_growth(cc,Csupply,Nsupply)
  !@sum Fetch C from labile C pool according to the demand of leaves and fine roots,
  !@+   and the push of labile C pool
  !@+   Daily call.
  !@+   added by Weng, 12-06-2016

  implicit none
  type(cohort_type), intent(inout) :: cc
  real, intent(out):: Csupply, Nsupply

  !------local var -----------
  real :: C_push, C_pull
  real :: N_push, N_pull
  real :: LFR_rate

  associate ( sp => spdata(cc%species) )
    ! Fetch C from labile C pool if it is in the growing season
    LFR_rate = sp%LFR_rate ! 1.0 !  1.0/16.0 ! filling rate/day

    C_pull = LFR_rate * (Max(cc%bl_max - cc%OrganC(I_LF),0.0) +   &
              Max(cc%br_max - cc%OrganC(I_RT),0.0))
    N_pull = LFR_rate * (Max(cc%bl_max - cc%OrganC(I_LF),0.0)/sp%CN0(I_LF) +  &
              Max(cc%br_max - cc%OrganC(I_RT),0.0)/sp%CN0(I_RT))

    C_push = max(0.0,cc%nsc-0.1*cc%NSCmax)/(days_per_year*sp%tauNSC) ! max(cc%nsc-cc%NSCmax, 0.0)/(days_per_year*sp%tauNSC)
    N_push = max(0.0,cc%NSN)/(days_per_year*sp%tauNSC)

    Csupply = Min(max(0.02*cc%NSC,0.0), C_pull + C_push)
    Nsupply = Min(max(0.02*cc%NSN,0.0), N_pull + N_push)

  end associate

end subroutine fetch_CN_for_growth

!================================================================
subroutine update_max_LFR_NSN(cc)
  !@sum: Daily call for calculating bl_max and br_max
  !@+   added by Weng, 08-19-2022
  implicit none
  type(cohort_type), intent(inout) :: cc

  !----- local vars ---------
  real :: BL_c, BL_u, f_CO2

  ! Update bl_max and br_max daily, Weng 2014-01-23, 2021-06-04, 08/24/2022
  ! The new updates allow a gradual increase of BLmax when a tree enters
  ! the canopy layer and an abrupt increase for grasses.
  associate ( sp => spdata(cc%species) )
    f_CO2 =Min(Max(SQRT(cc%CO2_c/400.0), 0.5),2.0) ! CO2 effects on max LAI, for FACE-MDS
    BL_c = f_CO2 * sp%LAImax * sp%LMA * cc%Acrown * (1.0-sp%f_cGap)
    if (cc%layer > 1) then
      BL_u = BL_c/cc%layer
    else ! cc%layer = 1
      BL_u = BL_c / (1+cc%layer)            ! Woody plants only
    endif
    cc%bl_max = BL_u + min(1., cc%topyear/sp%transT) * (BL_c - BL_u)
!    if(cc%layer > 1) cc%bl_max = sp%LMA * 1.0 * cc%Acrown * (1.0-sp%f_cGap)
    cc%br_max = BLmax2BRmax(cc)
    cc%NSCmax = ccNSCmax(cc) ! Target NSC
    cc%NSNmax = ccNSNmax(cc) ! Target NSN
  end associate
end subroutine update_max_LFR_NSN

!============================================================================
subroutine vegn_tissue_turnover(vegn)
  implicit none
  type(vegn_tile_type), target, intent(inout) :: vegn

  !-------local var
  type(cohort_type), pointer :: cc    ! current cohort
  real :: loss_coarse, loss_fine, lossN_coarse, lossN_fine
  real :: alpha_L, alpha_S, alpha_R   ! turnover rates of leaves, stems, and roots
  real :: dB(3), dN(3) ! C and N turnover of leaf, fine root, and stem (I_LF, I_RT, I_SW)
  real :: dAleaf ! leaf area decrease due to dB(I_LF)
  integer :: i

  ! update plant carbon and nitrogen for all cohorts
  do i = 1, vegn%n_cohorts
     cc => vegn%cohorts(i)
     associate ( sp => spdata(cc%species) )
     ! turnover rate, fraction per day
     alpha_L = MIN(.2, Max(2.*cc%leafage/sp%leafLS - 1., 0.)) ! Leaves
     alpha_R = sp%alpha_FR /days_per_year                     ! Roots
     alpha_S = 0.0                                            ! Woody stems
     ! Grass stems
     if(sp%lifeform == 0) alpha_S = alpha_L

     ! Tissue changes
     dB = cc%OrganC(I_LF:I_SW) * [alpha_L, alpha_R, alpha_S]
     dN = cc%OrganN(I_LF:I_SW) * [alpha_L, alpha_R, alpha_S]

     !    Retranslocation to NSC and NSN
     cc%nsc = cc%nsc + l_fract  * sum(dB)
     cc%NSN = cc%NSN + retransN * sum(dN)

     ! Update leaf age
     if(cc%OrganC(I_LF)>0.0001)then
       cc%leafage = (1.0 - dB(I_LF)/cc%OrganC(I_LF))*cc%leafage
     else
       cc%leafage = 0.0
     endif
     !    update plant pools
     cc%OrganC(I_LF:I_SW) = cc%OrganC(I_LF:I_SW) - dB
     cc%OrganN(I_LF:I_SW) = cc%OrganN(I_LF:I_SW) - dN

     ! update NPP for leaves, fine roots, and sapwood
     cc%OrganG(I_LF:I_SW) = cc%OrganG(I_LF:I_SW) - l_fract * dB

     ! Put C and N into soil pools
     dAleaf = BL2Aleaf(dB(I_LF),cc)
     loss_coarse  = (1.-l_fract) * cc%nindivs * (dB(I_LF) - dAleaf * LMAmin    + dB(I_SW))
     loss_fine    = (1.-l_fract) * cc%nindivs * (dB(I_RT) + dAleaf * LMAmin)
     lossN_coarse = (1.-retransN)* cc%nindivs * (dN(I_LF) - dAleaf * sp%LNbase + dN(I_SW))
     lossN_fine   = (1.-retransN)* cc%nindivs * (dN(I_RT) + dAleaf * sp%LNbase)

     vegn%dailyLFLIT = vegn%dailyLFLIT + (1.-l_fract) * cc%nindivs * dB(I_LF)
     vegn%SOC(1) = vegn%SOC(1)   +  &
                        fsc_fine * loss_fine + fsc_wood * loss_coarse
     vegn%SOC(2) = vegn%SOC(2) +  &
                         ((1.-fsc_fine)*loss_fine + (1.-fsc_wood)*loss_coarse)
     vegn%SON(1)  = vegn%SON(1) +    &
                          fsc_fine * lossN_fine + fsc_wood * lossN_coarse
     vegn%SON(2) = vegn%SON(2) + &
                          (1.-fsc_fine) * lossN_fine + (1.-fsc_wood) * lossN_coarse

     !    annual N from plants to soil
     vegn%NorgP2S = vegn%NorgP2S + lossN_fine + lossN_coarse

    END ASSOCIATE
  enddo

end subroutine vegn_tissue_turnover

!========================================================================
subroutine vegn_cohort_update(vegn)
  ! Update derived variables of cohorts at daily time step
  ! after daily growth and tissue turnover, 12/04/2025
  implicit none
  type(vegn_tile_type), target, intent(inout) :: vegn

  !-------local var----------
  type(cohort_type), pointer :: cc    ! current cohort
  integer :: i, j, L

  ! Calculate root area and each canopy layer's LAI, CAI and gaps
  vegn%LAI_L  = 0.0
  vegn%CAI_L  = 0.0
  vegn%f_gap  = 0.0
  do i = 1, vegn%n_cohorts
     cc => vegn%cohorts(i)
     associate ( sp => spdata(cc%species) )
      ! Update leaf area before it is summed into the layer LAI
       cc%Aleaf    = BL2Aleaf(cc%OrganC(I_LF),cc)
       cc%Aleafmax = Max(cc%Aleafmax, cc%Aleaf)
      ! update accumulative LAI for each corwn layer
       L = Max(1, Min(cc%layer,CLmax)) ! between 1 ~ CLmax
       vegn%LAI_L(L) = vegn%LAI_L(L) + cc%Aleaf  * cc%nindivs/(1.0-sp%f_cGap)
       vegn%CAI_L(L) = vegn%CAI_L(L) + cc%Acrown * cc%nindivs / (1.0-sp%f_cGap)
       vegn%f_gap(L) = vegn%f_gap(L) + cc%Acrown * cc%nindivs * sp%f_cGap

      ! Root area and vertical distribution
       cc%rootarea = cc%OrganC(I_RT) * sp%SRA
       do j=1,soil_L
         cc%ArootL(j) = cc%rootarea * sp%root_frac(j)
       enddo
     end associate
  enddo

  ! Update cohort derived variables
  do i = 1, vegn%n_cohorts
     cc => vegn%cohorts(i)
     ! Update bl_max, br_max, and NSNmax
     call update_max_LFR_NSN(cc)
     ! Update plant hydraulic states
     call Update_plant_hydro_vars(cc)
     call Plant_water2psi_exp(cc)
     ! Update leaf variables
     cc%LAI   = Aleaf2LAI(vegn%CAI_L(cc%layer),cc)
  enddo
end subroutine vegn_cohort_update

!===============================================================================
subroutine grass_thinning(vegn)
  ! Kill extra grasses in each canopy layer, 12/03/2025
  ! Grass crown area (leaf-on grasses) in any layer is limited to MaxGrassCA
  implicit none
  type(vegn_tile_type), target, intent(inout) :: vegn

  ! ---- local vars -------------
  type(cohort_type), pointer :: cc    ! current cohort
  real :: GC, r_rem ! grass CA in a layer, fraction to remove
  integer :: i, j, ly, maxly

  maxly = 1
  do i = 1, vegn%n_cohorts
    maxly = max(maxly, vegn%cohorts(i)%layer)
  enddo

  do ly = 1, maxly
    ! Calculate grass CA (GC) in layer ly
    GC = 0.0
    do i = 1, vegn%n_cohorts
      cc => vegn%cohorts(i)
      if(cc%layer == ly .and. spdata(cc%species)%lifeform == 0 .and. &
         cc%status == LEAF_ON) GC = GC + cc%Acrown*cc%nindivs
    enddo
    if (ly == 1) vegn%TopGCmax = max(vegn%TopGCmax, GC) ! diagnostics

    ! Reduce cohort density when GC is 0.05 greater than MaxGrassCA
    if(GC > MaxGrassCA + 0.05)then ! 0.05 is used for delaying correction
      r_rem = 1.0 - MaxGrassCA/GC
      if (ly == 1) vegn%ThinDays = vegn%ThinDays + 1.0 ! diagnostics
      do j = 1, vegn%n_cohorts
        cc => vegn%cohorts(j)
        if(cc%layer == ly .and. spdata(cc%species)%lifeform == 0 .and. &
           cc%status == LEAF_ON)then
          vegn%ThinC = vegn%ThinC + r_rem*cc%nindivs*IndividualTotC(cc) ! diagnostics
          call plant2soil(vegn,cc,r_rem*cc%nindivs)
          cc%nindivs = (1.0 - r_rem) * cc%nindivs
        endif
      enddo
    endif
  enddo
end subroutine grass_thinning ! daily

!========================================================================
! Starvation due to low NSC or NSN, daily
subroutine vegn_daily_starvation (vegn)
  implicit none
  type(vegn_tile_type), target, intent(inout) :: vegn

  ! ---- local vars --------
  real :: deathrate ! mortality rate, 1/year
  real :: deadtrees ! number of trees that died over the time step
  integer :: i
  type(cohort_type), pointer :: cc

  do i = 1, vegn%n_cohorts
     cc => vegn%cohorts(i)
     associate ( sp => spdata(cc%species))
    !Mortality due to starvation
    deathrate = 0.0
    !if (cc%OrganC(I_SW)<0 .or. cc%nsc < 0.00001*cc%bl_max .OR.(cc%layer >1 .and. sp%lifeform ==0)) then
    if (cc%nsc < 0.01*cc%bl_max )then ! .OR. cc%NSN < 0.01*cc%bl_max/sp%CN0(I_LF)
         deathrate = 1.0
         deadtrees = cc%nindivs * deathrate !individuals / m2
         write(*,*)"Daily starvation is happening"
         ! Carbon and Nitrogen from plants to soil pools
         call plant2soil(vegn,cc,deadtrees)
         ! update cohort individuals
         cc%nindivs = 0.0 ! cc%nindivs*(1.0 - deathrate)
     else
         deathrate = 0.0
     endif
     end associate
  enddo
end subroutine vegn_daily_starvation

!==========================================================================
!========================= Annual subroutines =============================
!==========================================================================
subroutine vegn_reproduction (vegn)
  ! Reproduction of each canopy cohort, yearly time step
  ! calculate the new cohorts' density, size, and biomass
  implicit none
  type(vegn_tile_type), target, intent(inout) :: vegn

  ! ---- local vars
  type(cohort_type), pointer :: cc ! parent and child cohort pointers
  integer,dimension(MSPECIES) :: reproPFTs
  real,   dimension(MSPECIES) :: seedC, seedN ! seed pool of productible PFTs
  real :: totC,totN  ! the biomass of a new seedling
  integer :: newcohorts, matchflag, nPFTs ! number of new cohorts to be created
  integer :: n0 ! number of cohorts before reproduction
  integer :: i, k, n  ! cohort indices

  ! Looping through all reproducible cohorts and Check if reproduction happens
  reproPFTs = -999 ! the code of reproductive PFT
  seedC = 0.0
  seedN = 0.0
  nPFTs = 0
  do k=1, vegn%n_cohorts
     cc => vegn%cohorts(k)
     if(cohort_can_reproduce(cc))then
        matchflag = 0
        do i=1,nPFTs
           if(cc%species == reproPFTs(i))then
               seedC(i) = seedC(i) + cc%OrganC(I_SD) * cc%nindivs
               seedN(i) = seedN(i) + cc%OrganN(I_SD) * cc%nindivs
               ! reset parent's seed C and N
               cc%OrganC(I_SD) = 0.0
               cc%OrganN(I_SD) = 0.0
               ! Update flag
               matchflag = 1
               exit
           endif
        enddo
        if(matchflag==0)then ! a new PFT, put the seeds to the next place
            nPFTs            = nPFTs + 1 ! update the number of reproducible PFTs
            reproPFTs(nPFTs) = cc%species ! PFT number
            seedC(nPFTs)     = cc%OrganC(I_SD) * cc%nindivs ! seed carbon
            seedN(nPFTs)     = cc%OrganN(I_SD) * cc%nindivs ! seed nitrogen
            ! reset parent's seed C and N
            cc%OrganC(I_SD) = 0.0
            cc%OrganN(I_SD) = 0.0
        endif
     endif ! cohort_can_reproduce
  enddo ! k, vegn%n_cohorts

  ! Generate new cohorts
  newcohorts = nPFTs
  if (newcohorts >= 1) then   ! build new cohorts for seedlings
     ! Make room for the new cohorts (existing cohorts are kept in place)
     n0 = vegn%n_cohorts
     call Cohort_reserve(vegn, n0 + newcohorts)

     ! set up new cohorts
     k = n0
     do i = 1, newcohorts
        k = k+1 ! increment new cohort index
        ! Copy old information to new cohort, Weng, 2021-06-02
        do n =1, n0 ! go through old cohorts
          if(reproPFTs(i) == vegn%cohorts(n)%species)then
            vegn%cohorts(k) = vegn%cohorts(n) ! Use the information from parent cohort
            exit
          endif
        enddo

        ! Update new cohort information
        cc => vegn%cohorts(k)
        cc%species = reproPFTs(i)
        cc%ccID = MaxCohortID + i ! new cohort ID
        ! update child cohort parameters
        associate (sp => spdata(reproPFTs(i)))
          totC = sp%s0_plant
          totN = totC * seedN(i)/seedC(i)
          cc%nindivs = seedC(i)/totC ! density
          call setup_seedling(cc,totC,totN)
          ! Reset the history-dependent variables inherited from the parent cohort
          call Zero_cohort_diagnostics(cc)
          cc%mu        = sp%mu0_topL
          cc%layerfrac = 0.0
          cc%An_op     = 0.0
          cc%An_cl     = 0.0
          cc%resn      = 0.0
          cc%fixedN    = 0.0
          cc%N_uptake  = 0.0
          ! Take water from the second soil layer
          vegn%wcl(2) = Max(0.0, vegn%wcl(2)-cc%nindivs*cc%W_sw/(thksl(2)*1000.0))

          !! seeds fail
          ! cc%nindivs = cc%nindivs * sp%prob_g * sp%prob_e
          !!       put failed seeds to soil carbon pools
          !        failed_seeds = 0.0 ! (1. - sp%prob_g*sp%prob_e) * seedC(i)!!

          !        vegn%litter = vegn%litter + failed_seeds
          !        vegn%SOC(1) = vegn%SOC(1) +        fsc_fine *failed_seeds
          !        vegn%SOC(2) = vegn%SOC(2) + (1.0 - fsc_fine)*failed_seeds

          !!      Nitrogen of seeds to soil SOMs
          !        N_failedseed= 0.0 ! (1.-sp%prob_g*sp%prob_e)   * seedN(i)
          !        vegn%SON(1)  = vegn%SON(1)   +        fsc_fine * N_failedseed
          !        vegn%SON(2) = vegn%SON(2)  + (1.0 - fsc_fine)* N_failedseed

          !       annual N from plants to soil
          !       vegn%NorgP2S = vegn%NorgP2S + N_failedseed
        end associate
     enddo
     MaxCohortID = MaxCohortID + newcohorts
     vegn%n_cohorts = k
  endif ! set up new born cohorts

end subroutine vegn_reproduction

!============================================
subroutine setup_seedling(cc,totC,totN)
  implicit none
  type(cohort_type), intent(inout) :: cc
  real,              intent(in)    :: totC
  real,              intent(in)    :: totN
  ! ----- local var -----------
  integer :: layer, i
  real    :: scalef
  real    :: fSW, fRT ! sapwood and root fractions of totC
  ! ----------------------------
  associate(sp=>spdata(cc%species))
     layer = max(1, cc%layer)
     cc%status = LEAF_OFF ! Force the evergreen newborns to sleep on the first day
     ! Zero cohort variables (topyear is used in update_max_LFR_NSN)
     cc%topyear = 0.0
     cc%age     = 0.0
     ! Leaf age
     cc%leafage = 0.0

     ! Carbon pools: sapwood fraction solved from totC with a minimal root
     ! (0.1 of sapwood) and NSC = NSCmax (see seedling_allocation)
     call seedling_allocation(sp, totC, fSW, fRT)
     cc%OrganC(I_LF) = 0.0
     cc%Aleaf        = 0.0 ! no leaves: do not inherit from the source cohort
     cc%LAI          = 0.0
     cc%OrganC(I_RT) = fRT * totC
     cc%OrganC(I_SW) = fSW * totC
     cc%OrganC(I_HW) = 0.0
     cc%OrganC(I_SD) = 0.0
     cc%nsc    = totC - cc%OrganC(I_SW) -cc%OrganC(I_RT) ! = NSCmax
     cc%facuC  = 0.0 ! totC includes facuC
     cc%resg   = 0.0 ! no growth respiration inherited from the source cohort
     ! Nitrogen pools
     do i = I_LF, I_SD ! leaf, root, sapwood, heartwood, seed
        cc%OrganN(i) = cc%OrganC(i)/sp%CN0(i)
     enddo
     cc%NSN    = totN - (cc%OrganN(I_LF)+cc%OrganN(I_RT)+cc%OrganN(I_SW)) !cc%OrganC(I_RT)/sp%CN0(I_RT)

     ! Safeguard: when N is too small to support the initial structural pools,
     ! scale down root and sapwood (C moves to NSC) so that C and N are conserved
     if(cc%NSN < 0.0)then
        scalef = totN / (cc%OrganN(I_RT) + cc%OrganN(I_SW))
        cc%OrganC(I_RT) = cc%OrganC(I_RT) * scalef
        cc%OrganC(I_SW) = cc%OrganC(I_SW) * scalef
        cc%nsc          = totC - cc%OrganC(I_RT) - cc%OrganC(I_SW)
        cc%OrganN(I_RT) = cc%OrganC(I_RT)/sp%CN0(I_RT)
        cc%OrganN(I_SW) = cc%OrganC(I_SW)/sp%CN0(I_SW)
        cc%NSN   = 0.0
     endif

     ! Structure
     call BM2Architecture(cc,cc%OrganC(I_SW)+cc%OrganC(I_HW) )
     call update_max_LFR_NSN(cc)

     ! Hydraulic states
     cc%transp= 0.0
     cc%WTC0  = 0.0
     cc%Kx    = 0.0
     cc%farea = 1.0
     cc%accH  = 0.0
     cc%plcH  = 0.0
     cc%Rring = 0.0
     cc%Lring = 0.0
     cc%Aring = 0.0

     ! First ring
     cc%Nrings  = 1
     cc%WTC0(1) = NewWoodWTC(cc)
     cc%Kx(1)   = NewWoodKx(cc)
     cc%Lring(1)= HT2Lpath(cc%height)
     cc%Aring(1)= PI * 0.25*cc%DBH**2
     cc%Ktrunk  = cc%Aring(1) * cc%Kx(1)/cc%Lring(1)
     cc%treeHU  = 0.0
     cc%treeW0  = cc%WTC0(1) * cc%Aring(1)
     cc%Asap    = cc%Aring(1)
     cc%Atrunk  = cc%Aring(1)

     ! Cohort hydraulic properties
     call Update_plant_hydro_vars(cc)
     cc%W_lf   = cc%Wmax_l
     cc%W_sw   = cc%Wmax_s
     cc%W_hw   = 0.0
     call Plant_water2psi_exp(cc)
  end associate
end subroutine setup_seedling

! ============================================================================
logical function cohort_can_reproduce(cc)
  type(cohort_type), intent(in) :: cc

  associate (sp => spdata(cc%species) )
    cohort_can_reproduce = (cc%layer == 1 .and.  &
      cc%nindivs > zero_thld .and.  &
      cc%age > sp%AgeRepro.and.  &
      cc%OrganC(I_SD) > sp%s0_plant .and. &
      cc%OrganN(I_SD)*sp%CN0(I_SD) > 0.9*cc%OrganC(I_SD))
  end associate
end function

! ============================================================================
!------------------------Mortality------------------------------------
subroutine vegn_nat_mortality (vegn, deltat)
  ! TODO: update background mortality rate as a function of wood density (Weng, Jan. 07 2017)
  implicit none
  type(vegn_tile_type), target, intent(inout) :: vegn
  real, intent(in) :: deltat ! seconds since last mortality calculations, s

  ! ---- local vars
  type(cohort_type), pointer :: cc => null()
  real :: deadtrees ! number of trees that died over the time step
  integer :: i

  do i = 1, vegn%n_cohorts
     cc => vegn%cohorts(i)
     cc%mu = mortality_rate(cc)
     !if(cc%mu>=0.9) write(*,*)"Bulk motality happens!!!",cc%species,i
     !deadtrees = cc%nindivs*(1.0-exp(0.0-cc%mu*deltat/seconds_per_year)) ! individuals / m2
     deadtrees = cc%nindivs * cc%mu * deltat/seconds_per_year ! individuals / m2
     ! Carbon and Nitrogen from dead plants to soil pools
     call plant2soil(vegn,cc,deadtrees)
     ! Update plant density
     cc%nindivs = cc%nindivs - deadtrees
  enddo
end subroutine vegn_nat_mortality

!========================================================================
! Starvation due to low NSC and annual NPP
subroutine vegn_annual_starvation (vegn)
  implicit none
  type(vegn_tile_type), target, intent(inout) :: vegn

  ! ---- local vars --------
  real :: deathrate ! mortality rate, 1/year
  real :: deadtrees ! number of trees that died over the time step
  integer :: i
  type(cohort_type), pointer :: cc

  do i = 1, vegn%n_cohorts
     cc => vegn%cohorts(i)
     associate ( sp => spdata(cc%species)  )
       ! Mortality due to starvation
       deathrate = 0.0
       !if (cc%OrganC(I_SW)<0 .or. cc%nsc < 0.00001*cc%bl_max .OR.(cc%layer >1 .and. sp%lifeform ==0)) then
       !if (cc%nsc < 0.01*cc%bl_max .OR. cc%annualNPP < 0.0) then ! .OR. cc%NSN < 0.01*cc%bl_max/sp%CN0(I_LF)
       if (cc%nsc < 0.0001*cc%bl_max) then !  .OR. cc%annualNPP < 0.0, annualNPP < 0 is for grasses only
           deathrate = 1.0
           deadtrees = cc%nindivs * deathrate !individuals / m2
           ! Carbon and Nitrogen from plants to soil pools
           call plant2soil(vegn,cc,deadtrees)
           ! update cohort individuals
           cc%nindivs = 0.0 ! cc%nindivs*(1.0 - deathrate)
       else
           deathrate = 0.0
       endif
     end associate
  enddo
end subroutine vegn_annual_starvation

!========================= Fire =========================
subroutine vegn_fire (vegn)
  implicit none
  type(vegn_tile_type), target, intent(inout) :: vegn

  ! ---- local vars
  type(cohort_type), pointer :: cc => null()

  ! -- fire ignition and severity
  logical :: Fire_ON, Fire_WD ! Fire happens or not; Woody fire or not
  real :: P_ET, Frisk      ! P_ET: ratio of P to ET, for calculating environmental fire risk (Frisk)
  real :: P_Ign, r_Ign     ! Probability of ignition, and a random number for fire occurence
  real :: Ign_G0, Ign_W0   ! Grass and wood ignition probability
  real :: CA_G, CA_W, CAcc ! Crown area of grasses, woody plants, and a cohort, m2/m2
  real :: f_grass, f_wood  ! grasses and canopy tree spread probabilities
  real :: flmb_G, flmb_W   ! Flammability of grasses and woody plants
  real :: s_fireG, s_fireW ! grass and wood fire burning severity to woody PFTs
  real :: s_Tree           ! Tree's sensitivity to grass fire
  real :: r_WoodyS         ! Stochastic canopy fire severity
  real :: s_Litter         ! Fire severity for litters (ML and SL)
  real :: K_ML, K_SL       ! Burned fractions of metabolic and structural litter

  ! Fire impacts on plants
  real :: K_fire, m_burned    ! Fire impact on mortality (0~1), fire-induced mortality fraction
  real :: d_burned, f_remain  ! number of burned trees, Survival fraction of trees or pools
  real :: Cfire, Cfast, Cslow ! C fluxes at fire
  real :: Nfire, Nfast, Nslow ! N fluxes at fire
  real :: Wfire               ! W flux at fire
  integer :: i

  !  Frisk: Environmental fire probability, a function of environmental conditions
  !  (i.e., match-dropping probability).
  !  Ign_G0, Ign_W0: Flammability of grasses and woody plants at Frisk.
  !  r_BK0: shape parameter, for bark resistance to fires, 120 --> 0.006 m of bark 0.5 survival

  ! ------- 1st: Environmental risk ------------
  if(Do_FixedFrisk) then
    Frisk = EnvF0 ! Fixed environment risk
  else
    P_ET = vegn%annualPrcp / max(1.0e-6, vegn%annualPET)
    Frisk = 1.0/(1.0 + exp(A_MI*(P_ET - MI0Fire)))
  endif

  ! ------- 2nd: Ignition probabilities of grasses and woody PFTs ------------
  f_grass= min(1.0, vegn%GrassCA)
  f_wood = min(1.0, vegn%TreeCA)
  ! Crown-area weighted averages of IgniteP
  Ign_G0 = 0.0; Ign_W0 = 0.0
  CA_G   = 0.0; CA_W   = 0.0
  do i = 1, vegn%n_cohorts
    cc => vegn%cohorts(i)
    if(cc%layer > 2) cycle ! Skip the cohorts below the top 2 layers
    CAcc = cc%Acrown * cc%nindivs
    associate ( sp => spdata(cc%species))
      if(sp%lifeform==0) then  ! grasses
        Ign_G0 = Ign_G0 + sp%IgniteP * CAcc
        CA_G   = CA_G + CAcc
      else                     ! trees
        Ign_W0 = Ign_W0 + sp%IgniteP * CAcc
        CA_W   = CA_W + CAcc
      endif
    end associate
  enddo
  if(CA_G > 0.0) Ign_G0 = Ign_G0 / CA_G
  if(CA_W > 0.0) Ign_W0 = Ign_W0 / CA_W
  flmb_G  = Ign_G0 * f_grass
  flmb_W  = Ign_W0 * f_wood
  P_Ign   = 1.0 - (1.- flmb_G * Frisk)*(1. - flmb_W * Frisk)

  ! Turn fire ON with a stochastic number
  CALL RANDOM_NUMBER(r_Ign)
  Fire_ON = r_Ign < P_Ign          ! Fire happens
  Fire_WD = r_Ign < flmb_W * Frisk ! Woody plant fire (canopy fire)

  ! ------- 3rd: fire impacts on cohorts and soil --------------
  s_fireG = 0.0; s_fireW = 0.0; s_Litter = 0.0
  if(Fire_ON) then
    ! Grasses always start fires when Fire ON
    ! Grass fire severity (s_fireG), defined as a function of grass biomass
    ! Fire should have higher serverity and kills more shrubs at higher grass biomass. 
    ! Extreme droughts can lead to expansion of shrubs. (05/01/2024, Kelvin) 
    s_fireG = min(1.0, (vegn%GrassBM / FSBM0)**2) ! grass fire severity if it happens

    ! Woody plants start fires only when Fire_WD
    ! Woody fire severity (s_fireW) is stochastic
    if(Fire_WD) then
      CALL RANDOM_NUMBER(r_WoodyS)
      r_WoodyS = 0.2 + 0.8 * r_WoodyS ! or r_WoodyS = 0.2 + 0.6 * r_WoodyS
      s_fireW = s0_max * MERGE(1.0, r_WoodyS, Do_FixedFireS)
    endif
    s_Litter = max(s_fireG, s_fireW) ! severity for litters

    ! Go through each cohort
    Cfire = 0.0; Cfast = 0.0; Cslow = 0.0
    Nfire = 0.0; Nfast = 0.0; Nslow = 0.0; Wfire = 0.0
    do i = 1, vegn%n_cohorts
      cc => vegn%cohorts(i)
      if(cc%nindivs <= min_nindivs) cycle ! --- Skip empty cohorts ----
      associate ( sp => spdata(cc%species))
      if(sp%lifeform == 0) then ! Impact of fires on grasses (how they burn themselves)
        K_fire = 1.0
      else   ! Woody plants (how fires kill woody plants)
        ! grass fire impacts on woody plants
        s_Tree = exp(-r_BK0 * f_bk*cc%dbh) ! (1. - cc%D_bark/(cc%D_bark+D_BK0)) ! tree's sensitivity 
        K_fire  = max(f_grass * s_fireG * s_Tree, min(1.0, 1.25 * f_wood) * s_fireW) ! canopy fire effects included, s_fireW=0 at .not. Fire_WD
      endif
      ! Fraction of burned individuals
      m_burned = MAX(0.0, MIN(1.0, sp%mu0fire * K_fire ))

      ! individuals / m2 or total burned in a cohort
      d_burned = cc%nindivs * m_burned
      ! Water in burned plants/tissues (summed before grass tissues are reduced)
      Wfire = Wfire + d_burned * (cc%W_lf+cc%W_sw+cc%W_hw)
      ! Burn plants according to their lifeforms
      if(sp%lifeform > 0) then  ! for woody plants
        ! Burn all leaves and f_burnedWD of stems
        Cfire = Cfire + d_burned * (cc%OrganC(I_LF) + f_burnedWD*(cc%NSC + cc%OrganC(I_SW) + cc%OrganC(I_HW)))
        Nfire = Nfire + d_burned * (cc%OrganN(I_LF) + f_burnedWD*(cc%NSN + cc%OrganN(I_SW) + cc%OrganN(I_HW)))
        ! Roots, fecundity C and N, and 80% of NSC/NSN go to fine litter
        Cfast = Cfast + d_burned * (cc%OrganC(I_RT) + (1.0 - f_burnedWD)*cc%NSC + cc%OrganC(I_SD))
        Nfast = Nfast + d_burned * (cc%OrganN(I_RT) + (1.0 - f_burnedWD)*cc%NSN + cc%OrganN(I_SD))
        ! 80% of stems go to structural litter
        Cslow = Cslow + d_burned * ((1.0 - f_burnedWD)*(cc%OrganC(I_SW) + cc%OrganC(I_HW)))
        Nslow = Nslow + d_burned * ((1.0 - f_burnedWD)*(cc%OrganN(I_SW) + cc%OrganN(I_HW)))
        ! Update plant density
        cc%nindivs = cc%nindivs - d_burned
      else    ! For grasses
        ! Only leaves and stems are burned, plant density does not change
        ! Keep NSC, roots, and seeds for the next year 
        Cfire = Cfire + d_burned * (cc%OrganC(I_LF) + cc%OrganC(I_SW) + cc%OrganC(I_HW))
        Nfire = Nfire + d_burned * (cc%OrganN(I_LF) + cc%OrganN(I_SW) + cc%OrganN(I_HW))
        ! Update cohort biomass pools only (no density changes for grasses)
        f_remain = 1.0 - m_burned ! (cc%nindivs - d_burned)/cc%nindivs
        cc%OrganC(I_LF) = f_remain * cc%OrganC(I_LF)
        cc%OrganC(I_SW) = f_remain * cc%OrganC(I_SW)
        cc%OrganC(I_HW) = f_remain * cc%OrganC(I_HW)
        cc%OrganN(I_LF) = f_remain * cc%OrganN(I_LF)
        cc%OrganN(I_SW) = f_remain * cc%OrganN(I_SW)
        cc%OrganN(I_HW) = f_remain * cc%OrganN(I_HW)
        cc%W_lf  = f_remain * cc%W_lf
        cc%W_sw  = f_remain * cc%W_sw
        cc%W_hw  = f_remain * cc%W_hw
        ! Leaf area follows the remaining leaf carbon
        cc%Aleaf = BL2Aleaf(cc%OrganC(I_LF),cc)
        cc%LAI   = Aleaf2LAI(vegn%CAI_L(Max(1,Min(cc%layer,CLmax))),cc)
      endif
      end associate
    enddo

    ! Release water in burned plants/tissues to the soil
    vegn%W_return = vegn%W_return + Wfire

    ! C and N fluxes due to fire
    K_ML = f_burnedML * s_Litter
    K_SL = f_burnedSL * s_Litter
    vegn%C_burned = Cfire + K_ML*vegn%SOC(1)+K_SL*vegn%SOC(2) ! Burned litter: 70% of metabolic litter and 20% of structural litter are burned
    vegn%Nm_Fire  = Nfire + K_ML*vegn%SON(1)+K_SL*vegn%SON(2)

    ! Update mineralN and Litter C & N pools
    vegn%mineralN = vegn%mineralN + vegn%Nm_Fire
    vegn%SOC(1) = (1.0-K_ML)*vegn%SOC(1) + Cfast
    vegn%SON(1) = (1.0-K_ML)*vegn%SON(1) + Nfast
    vegn%SOC(2) = (1.0-K_SL)*vegn%SOC(2) + Cslow
    vegn%SON(2) = (1.0-K_SL)*vegn%SON(2) + Nslow

    ! Annual N from plants to soil
    vegn%NorgP2S = vegn%NorgP2S + Nfast + Nslow
  else ! No fire
    vegn%C_burned = 0.0
    vegn%Nm_Fire  = 0.0
  endif

  ! Record Frisk and Pfire for output
  vegn%Frisk = Frisk
  vegn%Pfire = P_Ign

#ifdef ScreenOutput
  write(*, '(A, L2, 4(F6.3,","))') "Fire ON, S_fireG, S_fireW, TreeCA, GrassCA: ", &
        Fire_ON, s_fireG, s_fireW, vegn%TreeCA, vegn%GrassCA

#endif
end subroutine vegn_fire

!========================================================================
! Forest harvest, Weng, 06/13/2026 for LEAP summer 2026 project
!========================================================================
! Parameters: HV_freq, HV_minD, HV_frac
subroutine vegn_harvest (vegn)
  implicit none
  type(vegn_tile_type), target, intent(inout) :: vegn

  ! ---- local vars
  type(cohort_type), pointer :: cc => null()
  real :: ccCA, tot_HV, f_den
  real :: FineC, CoarseC
  real(8) :: FineN, CoarseN ! Litters due to harvest
  real :: N_HV ! number of harvested trees
  integer :: i

  vegn%HarvYrs  = vegn%HarvYrs + 1
  vegn%HarvestC = 0.0
  vegn%HarvestN = 0.0
  if(vegn%HarvYrs >= HV_freq .and. HV_freq > 0)then
    FineC   = 0.0
    FineN   = 0.0
    CoarseC = 0.0
    CoarseN = 0.0
    tot_HV  = 0.0
    do i = 1, vegn%n_cohorts
      cc => vegn%cohorts(i)
      if(cc%dbh > HV_minD .and. tot_HV < HV_frac)then
        ccCA     = cc%nindivs * cc%Acrown
        tot_HV = tot_HV + ccCA
        ! Calculate the fraction of harvesting in this cohort
        if(tot_HV < HV_frac)then
          f_den = 1.0
        else
          f_den = 1.0 - (tot_HV - HV_frac)/ccCA
        endif
        ! Calculate harvested C, N, and litters to soil
        N_HV          = cc%nindivs * f_den
        vegn%HarvestC = vegn%HarvestC + N_HV * (cc%OrganC(I_SW) + cc%OrganC(I_HW)) * f_HV_BM
        vegn%HarvestN = vegn%HarvestN + N_HV * (cc%OrganN(I_HW) + cc%OrganN(I_SW)) * f_HV_BM
        CoarseC       = CoarseC       + N_HV * (cc%OrganC(I_SW) + cc%OrganC(I_HW)) * (1.0-f_HV_BM)
        CoarseN       = CoarseN       + N_HV * (cc%OrganN(I_HW) + cc%OrganN(I_SW)) * (1.0-f_HV_BM)
        FineC         = FineC         + N_HV * (cc%OrganC(I_LF) + cc%OrganC(I_RT) + cc%OrganC(I_SD) + cc%nsc)
        FineN         = FineN         + N_HV * (cc%OrganN(I_LF) + cc%OrganN(I_RT) + cc%OrganN(I_SD) + cc%nsn)

        ! Put the harvested vegetation's water into evaporation
        vegn%annualEvap = vegn%annualEvap + N_HV * (cc%W_lf + cc%W_sw + cc%W_hw)

        ! Update plant density
        cc%nindivs = cc%nindivs - N_HV
      endif
      if(tot_HV > HV_frac) exit
    enddo
    ! Once the harvest happened
    if(tot_HV > 0.0)  then
      ! Put the harvest-induced litters to soil
      vegn%SOC(1) = vegn%SOC(1) + FineC
      vegn%SON(1) = vegn%SON(1) + FineN
      vegn%SOC(2) = vegn%SOC(2) + CoarseC
      vegn%SON(2) = vegn%SON(2) + CoarseN
      ! Reset harvest interval (years)
      vegn%HarvYrs = 0
    endif
  endif
#ifdef ScreenOutput
  write(*,*)'Hv_yr,Hv_C, Hv_N',vegn%HarvYrs,vegn%HarvestC,vegn%HarvestN
#endif
end subroutine vegn_harvest

!========================================================================
subroutine plant2soil(vegn,cc,deadtrees)
  implicit none
  type(vegn_tile_type), intent(inout) :: vegn
  type(cohort_type),    intent(inout) :: cc
  real,                 intent(in)    :: deadtrees ! dead trees/m2

  ! ---- local vars --------
  real :: loss_fine,loss_coarse
  real :: lossN_fine,lossN_coarse

     associate (sp => spdata(cc%species))
    ! Carbon and Nitrogen from plants to soil pools
     loss_coarse  = deadtrees * (cc%OrganC(I_HW) + cc%OrganC(I_SW)   + cc%OrganC(I_LF)    - cc%Aleaf*LMAmin)
     loss_fine    = deadtrees * (cc%nsc + cc%facuC + cc%OrganC(I_SD) + cc%OrganC(I_RT) + cc%Aleaf*LMAmin)
     lossN_coarse = deadtrees * (cc%OrganN(I_HW) + cc%OrganN(I_SW)   + cc%OrganN(I_LF) - cc%Aleaf*sp%LNbase)
     lossN_fine   = deadtrees * (cc%OrganN(I_RT)+cc%OrganN(I_SD) + cc%NSN   + cc%Aleaf*sp%LNbase)
     ! Release water in dead plants to the soil
     vegn%W_return = vegn%W_return + deadtrees * (cc%W_lf+cc%W_sw+cc%W_hw)
     ! Plant C and N go to litter pools
     vegn%SOC(1) = vegn%SOC(1) + fsc_fine *loss_fine + fsc_wood *loss_coarse
     vegn%SOC(2) = vegn%SOC(2) + (1.0-fsc_fine)*loss_fine + (1.0-fsc_wood)*loss_coarse

     vegn%SON(1) = vegn%SON(1) + &
                fsc_fine *lossN_fine +    fsc_wood *lossN_coarse
     vegn%SON(2) = vegn%SON(2) + &
                (1.-fsc_fine)*lossN_fine +(1.-fsc_wood)*lossN_coarse

     ! annual N from plants to soil
     vegn%NorgP2S = vegn%NorgP2S + lossN_fine + lossN_coarse

     end associate
end subroutine plant2soil

!============================================================================
real function mortality_rate(cc) result(mu) ! per year
  !@sum calculate cohort mortality/year, Ensheng Weng, 12/07/2021
  ! Mortality rate should be a function of growth rate, age, and environmental
  ! conditions. Here, we only used used a couple of parameters to calculate
  ! mortality as functions of social status, seedling size, and adult size.
  ! Grass is saprately defined.
  type(cohort_type),intent(inout) :: cc

  !-------local var -------------
  integer :: n ! the latest ring
  real :: f_L, f_S, f_D ! Layer, seeding, and size effects on mortality
  real :: mu_bg      ! Background mortality rate
  real :: f_trsp, mu_hydro   ! Hydraulic failure

  !---------------------
  associate ( sp => spdata(cc%species))
    n = MIN(cc%Nrings, Ysw_max)
    f_L = (sp%A_un - 1.) * SQRT(Max(0.0, cc%layer-1.0)) ! Layer effects
    f_S = 1. + (sp%A_sd -1.) * exp(sp%B_sd*cc%dbh)   ! Understory seedling, max: sp%A_sd
    f_D = 1. + (sp%A_DBH-1.) / &
              (1. + exp(-sp%B_DBH*(cc%dbh-sp%D0mu))) ! Size effects (big tees, U-shaped, max: A_DBH)
    ! Background mortality rate
    mu_bg = Min(0.5, sp%mu0_topL * (f_D + f_L*f_S)) ! per year

    mu_hydro = 0.0 ! no drought mortality unless calculated below
#ifdef Hydro_test
    ! Trunk hydraulic failure probability
    mu_hydro = exp(-sp%s_hu * (1.0 - min(1.,cc%treeHU/cc%treeW0)))
#else
    if(DO_DroughtMu)then
      ! Annual drought mortality, From Lichstein et al. 2024 (J. Ecology)
      ! A large sp%W_mu0 turns it off.
      if(cc%totDemand > zero_thld)then
        f_trsp = cc%annualTrsp/cc%totDemand
      else
        f_trsp = 1.0
      endif
      mu_hydro = 1.0/(1.0 + exp(-20.0*(1.0 - f_trsp - sp%W_mu0)))
    endif
#endif
    ! Total mortality rate:
    mu = mu_bg + (1.0 - mu_bg) * mu_hydro
  end associate

end function mortality_rate

!============================================================================
!-----------------------Plant Hydraulics------------------------------
subroutine vegn_hydraulic_states(vegn, deltat)
  ! Update plant hydraulic states, yearly time step
  ! Author: Ensheng Weng, 2021-03-15, updated 2023-10-8
  implicit none
  type(vegn_tile_type), target, intent(inout) :: vegn
  real, intent(in) :: deltat ! seconds since last mortality calculations, s

  ! ---- local vars
  type(cohort_type), pointer :: cc => null()
  !real :: Trsp_sap ! Asap normalized tranp rate, m
  real :: trsp_ring ! Water flow amount of a ring, ton
  real :: funcA,Lmax
  integer :: i, j, k

  do i = 1, vegn%n_cohorts
     cc => vegn%cohorts(i)
     associate ( sp => spdata(cc%species))
       ! Set up the first year seedling
       if(cc%Nrings == 1)then
          cc%WTC0(1)  = NewWoodWTC(cc)
          cc%Kx(1)    = NewWoodKx(cc)
          cc%farea(1) = 1.0
          cc%accH(1)  = 0.0
          cc%plcH(1)  = 0.0
          cc%Rring(1) = cc%DBH/2.0
          cc%Lring(1) = HT2Lpath(cc%height)
          cc%Aring(1) = PI * cc%Rring(1)**2
       endif

       ! Set up a new ring and move previous years' states inward if cc%Nrings > Ysw_max
       if(cc%DBH > cc%DBH_ys)then
         cc%Nrings = cc%Nrings + 1 ! A new ring
         if(cc%Nrings > Ysw_max)then
            do j=2, Ysw_max
               cc%WTC0(j-1)  = cc%WTC0(j)
               cc%Kx(j-1)    = cc%Kx(j)
               cc%farea(j-1) = cc%farea(j)
               cc%accH(j-1)  = cc%accH(j)
               cc%plcH(j-1)  = cc%plcH(j)
               cc%Rring(j-1) = cc%Rring(j)
               cc%Lring(j-1) = cc%Lring(j)
               cc%Aring(j-1) = cc%Aring(j)
            enddo
         endif
         k = MIN(cc%Nrings, Ysw_max)
         ! WTC0 and Kx represent scientific hypotheses. They can be constant,
         ! or functions of environmental conditions, growht rates, etc.
         cc%WTC0(k) = NewWoodWTC(cc)
         cc%Kx(k)   = NewWoodKx(cc)
         ! Other cohort variables of the new ring
         cc%farea(k) = 1.0
         cc%accH(k)  = 0.0
         cc%plcH(k)  = 0.0
         cc%Rring(k) = cc%DBH/2.0
         cc%Lring(k) = HT2Lpath(cc%height)
         if(k>1)then
            cc%Aring(k) = PI * Max(0.0,cc%Rring(k)**2 - (cc%DBH_ys/2.)**2)
         else
            cc%Aring(k) = PI * cc%Rring(k)**2 ! Only for the first year
         endif
         call calculate_Asap_Ktrunk (cc) ! Trunk conductance and sapwood area
       endif ! Setup the new ring

       ! Update hydrauolic usage in this year
       Lmax = HT2Lpath(cc%height) ! maxval(cc%Lring(:)) !
       cc%treeHU = 0.0
       cc%treeW0 = 0.0
       do k=1, MIN(cc%Nrings, Ysw_max)
         ! Lifetime water transported for functional xylem conduits
         funcA = cc%farea(k) * cc%Aring(k)
         if(funcA > 1.0e-8)then
           trsp_ring = 1.e-3 * max(0.0, cc%annualTrsp) * cc%Kring(k)/cc%Ktrunk ! ton, per ring
           cc%accH(k) = cc%accH(k) + trsp_ring/funcA  ! m, for functional conduits only
           !cc%accH(k) = cc%accH(k) + 1.e-3 * cc%annualTrsp * cc%Kx(k)/Lmax/cc%Ktrunk
         endif

         ! Update each ring's functional fraction
         cc%farea(k) = 1. - exp(-r_DF * (1. - MIN(1.0,(cc%accH(k)+cc%plcH(k))/cc%WTC0(k))))
         !cc%farea(k) = 1. - 1./(1. + exp(r_DF * (1. - cc%accH(k)/cc%WTC0(k))))

         ! Update tree hydraulic usage and WTC0
         funcA     = cc%farea(k) * cc%Aring(k)
         cc%treeHU = cc%treeHU + funcA * cc%accH(k)
         cc%treeW0 = cc%treeW0 + funcA * cc%WTC0(k)
       enddo
     end associate

     ! Update annual w_scale
     if(cc%totDemand > zero_thld)then
        cc%w_scale = cc%annualTrsp/cc%totDemand
     else
        cc%w_scale = 1.0
     endif

     ! Update Asap and Ktrunk
     call calculate_Asap_Ktrunk (cc)

     ! Put unused facultative N fixation C back to NSC each year
     cc%nsc   = cc%nsc + cc%facuC
     cc%facuC = 0.0
  enddo
  ! Sapwood conversion and tile variables
  call vegn_SW2HW_hydro(vegn)
  call vegn_sum_tile(vegn)

  ! Calculate only, for output
  do i = 1, vegn%n_cohorts
     cc => vegn%cohorts(i)
      cc%mu = mortality_rate(cc)
  enddo
end subroutine vegn_hydraulic_states

!========================================================================
! Weng 2022-03-29 ! Updated 01/13/2023
subroutine Plant_water_dynamics_linear(vegn)     ! forcing,
  !type(climate_data_type),intent(in):: forcing
  implicit none
  type(vegn_tile_type), target, intent(inout) :: vegn

  !----- local var --------------
  type(cohort_type),pointer :: cc
  real :: Q_air          ! transpiration amount in this step
  real :: psi_ht         ! Gravitational water pressure, MPa
  real :: psi_leaf,psi_stem,psi_sl,plc
  real :: k_rs(soil_L)   ! soil-root water conductance by soil layer
  real :: k_stem         ! The conductance of the tree at current conditions
  real :: sumK, sumPK, dpsi
  real :: W_psi_s0 ! Stem water content at psi_s0
  real :: Q_tot  ! Total soil water uptake by a plant
  real :: W_maxL ! Maximum available water in a soil layer for an individual
  real :: f_soil ! Fraction of water left in soil for next step
  integer :: i,j,k

  ! Plant water potentials, water fluxes and content
  do j = 1, vegn%n_cohorts
     cc => vegn%cohorts(j)
     associate ( sp => spdata(cc%species) )
       ! Refine plant water status based on water content
       cc%psi_s0 = maxval(vegn%psi_soil(:))
       call Plant_water2psi_exp(cc)
       cc%H_leaf = sp%CR_Leaf * cc%W_lf  ! Leaf Capacitance
       cc%H_stem = sp%CR_Wood * cc%W_sw  ! Stem capacitance

       ! Calculate ! Water flux from stems to leaves
       Q_air  = cc%transp   ! /step_seconds
       psi_sl = (cc%psi_stem + cc%psi_leaf)/2
       plc    = plc_function(psi_sl,sp%psi50_WD,sp%Kexp_WD)
       k_stem = cc%Ktrunk * plc
       psi_ht = HT2MPa(cc%height) ! MPa

       !Approximately estimate psi_leaf and Q_leaf
       ! find out "psi_leaf" that makes water flux from stems to leaves equal
       ! to Q_air (Transpiration)
       cc%psi_leaf = (k_stem * (cc%psi_stem-psi_ht) * step_seconds + &
                      cc%H_leaf * cc%psi_leaf - Q_air)             / &
                     (k_stem * step_seconds + cc%H_leaf)
       cc%Q_leaf   =  k_stem * (cc%psi_stem - cc%psi_leaf - psi_ht) * step_seconds
       ! Adjust Q_leaf to make it reasonable
       cc%Q_leaf = MIN(cc%Q_leaf, Max(cc%Wmax_L-cc%W_lf+Q_air,0.), Max(cc%W_sw-cc%Wmin_s,0.))

       !Update water content; clamp to prevent log(negative) in PlantWaterSupply
       cc%W_lf = max(cc%Wmin_l, cc%W_lf + cc%Q_leaf - Q_air)
       cc%W_sw = max(cc%Wmin_s, cc%W_sw - cc%Q_leaf)

       ! Xylem damage when plc is low
       if(plc <= plc_crit)then
         k = MIN(cc%Nrings, Ysw_max)
         cc%plcH(1:k) = cc%plcH(1:k) + sp%f_plc*cc%WTC0(1:k) * step_seconds/seconds_per_day
       endif

       ! Water fluxes from soil to stem base
       W_psi_s0 = cc%Wmax_s * exp(cc%psi_s0 * sp%CR_Wood)
       if(cc%W_sw < W_psi_s0) then
         sumK  = 0.0
         sumPK = 0.0
         do i=1, soil_L
           ! RAI(i) = cc%ArootL(i)/cc%Acrown
           ! k_rs(i)= vegn%K_soil(i)*SQRT(RAI(i))/(3.14159*thksl(i))
           k_rs(i)= vegn%K_soil(i)*cc%ArootL(i) ! per tree
           !if(vegn%psi_soil(i)<cc%psi_stem) k_rs(i)=0.0
           sumK = sumK + k_rs(i)
           sumPK= sumPK+ k_rs(i) * vegn%psi_soil(i)
         enddo
         psi_stem = (sumPK*step_seconds - cc%Q_leaf + cc%psi_stem*cc%H_stem)/ &
                    (sumK *step_seconds + cc%H_stem)
         ! Calculate water uptake by layer in theory
         do i=1, soil_L
           W_maxL =  vegn%freewater(i)*cc%ArootL(i)/max(1.e-6,vegn%ArootL(i))
           dpsi   = max(0.0, vegn%psi_soil(i) - psi_stem)
           cc%Q_soil(i) = Min(k_rs(i)*dpsi*step_seconds, W_maxL)
         enddo

         ! Check if the plant needs this ammount of water
         Q_tot = sum(cc%Q_soil)
         if(Q_tot > zero_thld) &
           cc%Q_soil = cc%Q_soil * Min(1.0,(W_psi_s0-cc%W_sw)/Q_tot)

         ! Update stem and soil water content, and stem psi
         do i=1, soil_L
           cc%W_sw = cc%W_sw + cc%Q_soil(i)
           vegn%freewater(i) = vegn%freewater(i) - cc%Q_soil(i)*cc%nindivs
           vegn%wcl(i) = vegn%WILTPT + vegn%freewater(i)/(thksl(i)*1000.0)
         enddo
         cc%psi_stem = psi_stem ! log(cc%W_sw/cc%Wmax_s)/sp%CR_Wood
       endif ! Water uptake from soil

       ! Next step water supply for regulating stomata conductance
       Q_tot = sum(cc%Q_soil)
       f_soil = 1.0 - Q_tot/vegn%soilwater ! only when Q_tot is close to soil water
       cc%W_supply = PlantWaterSupply(cc,step_seconds) ! + f_soil*Q_tot
     end associate
  enddo
  ! Update soil free water to make sure it is the sum of all layers'
  vegn%soilwater = sum(vegn%freewater(:))

end subroutine Plant_water_dynamics_linear

!================================================================
subroutine vegn_SW2HW_hydro(vegn)
  ! Coverstion of sapwood to heartwood, yearly time step
  ! Author: Ensheng Weng, 2023-10-08
  implicit none
  type(vegn_tile_type), target, intent(inout) :: vegn

  ! ---- local vars
  type(cohort_type), pointer :: cc => null()
  real :: Atrunk, D_hw, SW1, dSW, r_sw, dSWN, dSWW
  integer :: i

  do i = 1, vegn%n_cohorts
     cc => vegn%cohorts(i)
     ! Woody plants only
     associate (sp => spdata(cc%species) )
     if(sp%lifeform>0 .and. cc%OrganC(I_SW) > 0.01)then
       ! Heartwood diameter and new SW
       Atrunk = PI * cc%DBH * cc%DBH * 0.25
       D_hw   = 2.0 * SQRT(Max(0.0, (Atrunk - cc%Asap)/PI) )  ! Diameter, 2*r
       SW1    = sp%alphaBM * (cc%dbh**sp%thetaBM - D_hw**sp%thetaBM)

       ! Convertion of sapwood to heartwood (C, N, and water)
       if( cc%OrganC(I_SW) > SW1)then
          dSW     = Max(0.0, cc%OrganC(I_SW) - SW1)
          r_sw    = dSW / cc%OrganC(I_SW)    ! Calculated the ratio before r_sw is reducted
          dSWN    = r_sw * cc%OrganN(I_SW)
          dSWW    = r_sw * cc%W_sw
          cc%OrganC(I_SW)  = cc%OrganC(I_SW)  - dSW
          cc%OrganC(I_HW)  = cc%OrganC(I_HW)  + dSW
          cc%OrganN(I_SW)  = cc%OrganN(I_SW)  - dSWN
          cc%OrganN(I_HW)  = cc%OrganN(I_HW)  + dSWN
          cc%W_sw = cc%W_sw - dSWW
          cc%W_hw = cc%W_hw + dSWW 
       endif
     endif
     end associate

     ! Update other variables
     call Update_plant_hydro_vars(cc)
     call Plant_water2psi_exp(cc)
  enddo
end subroutine vegn_SW2HW_hydro

!--------------------------------------------------------------
subroutine vegn_SW2HW_fixedHv(vegn)
  ! Coverstion of sapwood to heartwood by fixed Hv, yearly time step
  ! from LM3-PPA, Weng, 08-19-2022
  implicit none
  type(vegn_tile_type), target, intent(inout) :: vegn

  ! ---- local vars
  type(cohort_type), pointer :: cc => null()
  real :: CSAtot ! total cross section area, m2
  real :: CSAsw  ! Sapwood cross sectional area, m2
  real :: CSAwd  ! Heartwood cross sectional area, m2
  real :: D_hw   ! diameter of heartwood at breast height, m
  real :: BSWmax ! max sapwood biomass, kg C/individual
  real :: dSWC, dSWN, dSWW  ! Sapwood to Heartwood (C, N, and water)
  integer :: i

  do i = 1, vegn%n_cohorts
     cc => vegn%cohorts(i)
     associate ( sp => spdata(cc%species) )
       if(sp%lifeform>0)then ! woody plants
          CSAsw  = cc%bl_max/sp%LMA * sp%phiCSA * cc%height
          CSAtot = 0.25 * PI * cc%DBH**2
          CSAwd  = max(0.0, CSAtot - CSAsw)
          D_hw   = 2*sqrt(CSAwd/PI)
          BSWmax = sp%alphaBM * (cc%DBH**sp%thetaBM - D_hw**sp%thetaBM)
          dSWC   = max(cc%OrganC(I_SW) - BSWmax, 0.0)
          dSWN   = cc%OrganN(I_SW)  * dSWC/cc%OrganC(I_SW)
          dSWW   = cc%W_sw * dSWC/cc%OrganC(I_SW)
          ! update C and N of sapwood and wood
          cc%OrganC(I_HW) = cc%OrganC(I_HW)  + dSWC
          cc%OrganC(I_SW) = cc%OrganC(I_SW)  - dSWC
          cc%OrganN(I_SW) = cc%OrganN(I_SW)  - dSWN
          cc%OrganN(I_HW) = cc%OrganN(I_HW)  + dSWN
          cc%W_sw= cc%W_sw - dSWW
          cc%W_hw= cc%W_hw + dSWW

          !Update Atrunk and Asap
          D_hw = bm2dbh(cc%OrganC(I_HW),cc%species)
          cc%Atrunk = PI*(cc%DBH/2)**2
          cc%Asap = cc%Atrunk - PI*(D_hw/2)**2
       endif
     end associate

     ! Update other variables
     call Update_plant_hydro_vars(cc)
     call Plant_water2psi_exp(cc)
  enddo
end subroutine vegn_SW2HW_fixedHv

!===================================================================
real function PlantWaterSupply(cc,step_seconds) result(pws)
  !@sum: Calculate water supply for transpiration from plant water status
  ! Weng, 07/13/2022
  type(cohort_type),intent(in) :: cc
  real,             intent(in) :: step_seconds

  !----- Local vars ---------------
  real :: f0_sup
  real :: W_sw
  real :: k_stem,psi_stem,psi_leaf
  real :: dpsi
  real :: S_stem,S_leaf,wflux
  real :: step_base = 300. ! Seconds
  integer :: n_iterations,i
  logical :: do_simple_W_supply = .False. ! .True. !
  !---------------------

  ! Prameters
  associate ( sp => spdata(cc%species) )
    f0_sup = sp%f_supply * step_seconds/3600.0
    ! Stem water supply
    if(do_simple_W_supply)then ! An arbitrary assignment
      S_stem = f0_sup * Max((cc%W_sw - cc%Wmin_s),0.0)
    else ! Calculated as a function of woody properties
      n_iterations = int(step_seconds/step_base)
      psi_leaf = log(max(1.0E-4, cc%W_lf)/cc%Wmax_l)/sp%CR_Leaf
      W_sw = cc%W_sw
      S_stem = 0.0
      do i =1, n_iterations
        psi_stem = log(W_sw/cc%Wmax_s)/sp%CR_Wood
        dpsi     = max(0.0, psi_stem - psi_leaf) ! sp%psi50_WD
        if(dpsi <= 0.02 .or. W_sw <= cc%Wmin_s)exit
        k_stem = cc%Ktrunk * plc_function(psi_stem,sp%psi50_WD,sp%Kexp_WD)
        wflux  = MIN(dpsi * k_stem * step_base, 0.5*(W_sw - cc%Wmin_S))
        S_stem = S_stem + wflux
        W_sw   = W_sw - wflux
        !if(S_stem >= f0_sup * (cc%W_sw - cc%Wmin_s))exit
      enddo
    endif
  end associate
  !Leaf water supply
  S_leaf = max(f0_sup * (cc%W_lf - cc%Wmin_L),0.0)
  ! Total plant water supply
  pws = S_leaf + S_stem

  !------------------------
  if(isnan(pws))then
     write(*,*)'cc%species',cc%species
     write(*,*)'cc%OrganC(I_LF),cc%OrganC(I_SW)',cc%OrganC(I_LF),cc%OrganC(I_SW)
     write(*,*)'cc%Wmin_L,cc%Wmax_L',cc%Wmin_L,cc%Wmax_L
     write(*,*)'cc%Wmin_s,cc%Wmax_s',cc%Wmin_s,cc%Wmax_s
     write(*,*)'cc%W_lf,cc%W_sw',cc%W_lf,cc%W_sw
     write(*,*)'cc%H_leaf,cc%H_stem',cc%H_leaf,cc%H_stem
     write(*,*)'cc%psi_leaf,cc%psi_stem',cc%psi_leaf,cc%psi_stem
     stop 'pws (PlantWaterSupply) is an NaN!'
  endif
end function PlantWaterSupply

!===================================================================
subroutine calculate_Asap_Ktrunk (cc)
  !@sum: Sapwood cross-sectional area and
  ! Total trunk conductance, Weng, 08/13/2022
  implicit none
  type(cohort_type),intent(inout) :: cc

  !----- Local vars ---------------
  integer :: i

  !---------------------
  !The contribution of each ring to the Ktrunk is calculated as where and
  ! how much water it lifts:
  !Kring=farea * Aringcc%Kx(i)/Lring *(Lring/Lmax)
  ! "Lring/Lmax" is the fraction of water lifts to tree height (or psi_wood)
  cc%Ktrunk = 0.0
  cc%Asap   = 0.0
  do i=1, MIN(cc%Nrings, Ysw_max)
    cc%Asap     = cc%Asap   + cc%Aring(i) * cc%farea(i)
    cc%Kring(i) = cc%farea(i)*cc%Aring(i) * cc%Kx(i)/HT2Lpath(cc%height) ! maxval(cc%Lring(:))
    cc%Ktrunk   = cc%Ktrunk + cc%Kring(i)
  enddo
  cc%Atrunk = 0.25 * PI * cc%DBH**2 ! Just for updating merged cohorts
end subroutine calculate_Asap_Ktrunk

!=================================================
! Weng: update soil root area layers, hydraulic variables, 03/29/2022
subroutine Update_plant_hydro_vars(cc)
  implicit none
  type(cohort_type), intent(inout) :: cc
  !----------local var ----------

  associate (sp => spdata(cc%species) )
    ! Plant hydraulics-related variables
    cc%Wmax_l = cc%OrganC(I_LF) *(1.0/sp%rho_leaf - 1.0/rho_CW)*rho_H2O ! max leaf water, kg H2O
    cc%Wmax_s = cc%OrganC(I_SW)*(1.0/sp%rho_wood - 1.0/rho_CW)*rho_H2O ! max stem water, kg H2O
    cc%Wmin_l = cc%Wmax_l * exp(sp%psi0_LF*sp%CR_Leaf)
    cc%Wmin_s = cc%Wmax_s * exp(sp%psi0_WD*sp%CR_Wood)
  end associate
end subroutine Update_plant_hydro_vars

!==============================================================================!
!  SUBROUTINE: PSI2RWC
!> \breif Convert water potential of leaf and wood to relative water content
!> \details Here we assume a constant hydraulic capacitance for both leaf and
!> wood. From the definition of hydraulic capacitance we have \n
!>       hydro_cap = delta_water_content / delta_psi \n
!> Since psi = 0. when water_content is at saturation, we have \n
!>       hydro_cap = (1. - rwc) * water_content_at_saturation / (0. - psi) \n
!> Reorganize the equation above, we can get \n
!>       rwc = 1. + psi * hydro_cap / water_content_at_saturation
!==============================================================================!
subroutine Plant_psi2water(cc)
  implicit none
  type(cohort_type), intent(inout) :: cc

  associate ( sp => spdata(cc%species) )
    !cc%W_lf = cc%Wmax_L - (cc%Wmax_L - cc%Wmin_L) * cc%psi_leaf/sp%psi0_LF
    !cc%W_sw = cc%Wmax_S - (cc%Wmax_S - cc%Wmin_S) * cc%psi_stem/sp%psi0_WD
    cc%W_lf = cc%Wmax_l * exp(cc%psi_leaf*sp%CR_Leaf)
    cc%W_sw = cc%Wmax_s * exp(cc%psi_stem*sp%CR_Wood)
  end associate
end subroutine Plant_psi2water

!===========================================================================!
!  SUBROUTINE: RWC2PSI
!> \brief Convert plant water content to water potential
!===========================================================================!
subroutine Plant_water2psi_exp(cc)
  implicit none
  type(cohort_type), intent(inout) :: cc
  !----local vars
  real :: W_status

  associate ( sp => spdata(cc%species))
    if(cc%Wmax_s > 1.0E-4)then
      W_status = MIN(max(1.0E-4,cc%W_sw),cc%Wmax_s)
      cc%psi_stem = log(W_status/cc%Wmax_s)/sp%CR_Wood
    else
      cc%psi_stem = cc%psi_s0
    endif

    if(cc%Wmax_l > 1.0E-4)then
      W_status = MIN(max(1.0E-4,cc%W_lf),cc%Wmax_l)
      cc%psi_leaf = log(W_status/cc%Wmax_l)/sp%CR_Leaf
    else
      cc%psi_leaf = cc%psi_stem - HT2MPa(cc%height)
    endif
  end associate
end subroutine Plant_water2psi_exp

!====================================
subroutine plant_psi_s0(vegn,cc,psi_s0)
  !@sum calculate stem base water potential when water flux is zero
  !@+   Weng, 03/20/2022
  implicit none
  type(vegn_tile_type), intent(in) :: vegn
  type(cohort_type),    intent(in) :: cc
  real,                 intent(out):: psi_s0
  !------local var -----------
  real :: k_rs(soil_L)   ! root-soil layer conductance
  real :: sumK,sumPK
  integer :: i

  ! Calculate plant water potential
  sumK  = 0.0
  sumPK = 0.0
  do i=1, soil_L
    ! RAI(i) = cc%ArootL(i)/cc%Acrown
    ! k_rs(i)= vegn%K_soil(i)*SQRT(RAI(i))/(3.14159*thksl(i))
    k_rs(i)= vegn%K_soil(i)*cc%ArootL(i) ! per tree
    sumK = sumK + k_rs(i)
    sumPK= sumPK+ k_rs(i) * vegn%psi_soil(i)
  enddo
  psi_s0 = sumPK / sumK

end subroutine plant_psi_s0

!==========================================
real function HT2MPa(ht) result(P) ! water gravational pressure
  real, intent(in):: ht ! Plant height, m
  !---------------------
  P = 1000.0 * 9.8 * ht * 1.0e-6 ! MPa
end function HT2MPa

!==========================================
real function HT2Lpath(ht) result(L) ! water path length from root to leaves
  real, intent(in):: ht ! Plant height, m
  !---------------------
  L = ht * 1.5 + 0.2 ! m
end function HT2Lpath

!==========================================
real function plc_function(psi, psi50, expK) result(plc)
  real, intent(in):: psi
  real, intent(in):: psi50
  real, intent(in):: expK
  !---------------------
  plc = 1.0 / (1.0 + (psi / psi50) ** expK)
end function plc_function

!============================================================================
real function NewWoodWTC(cc) result(WTC)
   !@sum calculate wood water transport capacity (WTC0), Ensheng Weng, 02/23/2022
    type(cohort_type),intent(in) :: cc

    !---------------------
    associate ( sp => spdata(cc%species))
    if (do_VariedWTC0)then
      WTC = sp%WTC0 * (1. + m0_WTC * cc%DBH**sp%thetaHT)
    else
      WTC = sp%WTC0 * (1. + m0_WTC * 0.5 ) ! 0.25**0.5 = 0.5
    endif
    end associate
end function NewWoodWTC

!============================================================================
real function NewWoodKx(cc) result(Kx)
    !@sum calculate wood water conductivity (Kx), Ensheng Weng, 02/23/2022
    type(cohort_type),intent(in) :: cc
    !---------------------
    associate ( sp => spdata(cc%species))
    ! Kx scaling with tree height to keep psi_leaf constant
    if (do_VariedKx)then
      Kx = sp%Kx0 * (1. + m0_kx * cc%DBH**sp%thetaHT)  ! (mm/s)/(MPa/m)
    else
      Kx = sp%Kx0 !* (1. + m0_kx * 0.5 ) ! 0.25**0.5 = 0.5
    endif
    end associate
end function NewWoodKx

!==============================================================
!============= Vegetation initializations =====================
subroutine initialize_vegn_tile(vegn)
   implicit none
   type(vegn_tile_type), target,intent(inout) :: vegn

   !--------local vars -------
   type(cohort_type),pointer :: cp
   integer :: i

   ! Setup initial soil and vegetation conditions
   vegn%age = 0.0 ! Set the tile age as zero.
   call initialize_soil(vegn)    ! Initial Soil pools and environmental conditions
   call initialize_cohorts(vegn) ! Initialize plant cohorts
   call vegn_RelayerCohorts(vegn)    ! Sorting cohorts

   ! Setup an ID for each cohort
   do i=1,vegn%n_cohorts
      cp => vegn%cohorts(i)
      cp%ccID = i
   enddo
   MaxCohortID = cp%ccID

   ! tile summary
   call vegn_sum_tile(vegn)
   vegn%initialN0 = PatchTotalN(vegn)
   vegn%totN      = vegn%initialN0

   ! Make a copy of the initial cohorts
   if (allocated(vegn%initialCC)) deallocate(vegn%initialCC)
   allocate(vegn%initialCC(1:vegn%n_cohorts))
   vegn%initialCC   = vegn%cohorts(1:vegn%n_cohorts)
   vegn%n_initialCC = vegn%n_cohorts

end subroutine initialize_vegn_tile

!============================================================================
!Weng, 12/20/2022, Reset to Initial Vegetation States
subroutine reset_vegn_initial(vegn)
   implicit none
   type(vegn_tile_type), target,intent(inout) :: vegn

   !--------local vars -------
   type(cohort_type), pointer :: cp
   integer :: i

   !Reset to initial plant cohorts (initialize_cohorts releases the old array)
   call initialize_cohorts(vegn)
   ! Relayering and summary
   call vegn_RelayerCohorts(vegn)
   call vegn_sum_tile(vegn)
   ! ID each cohort
   do i=1, vegn%n_cohorts
      cp => vegn%cohorts(i)
      cp%ccID = MaxCohortID + i
   enddo
   MaxCohortID = cp%ccID
   !write(*,*)"Vegetaion resetted to initial conditions!"
end subroutine reset_vegn_initial

!================================================================
subroutine initialize_cohorts(vegn)
   implicit none
   type(vegn_tile_type), target,intent(inout) :: vegn

   !--------local vars -------
   type(cohort_type),pointer :: cp
   real    :: BMwood
   integer :: i, istat

   ! Check initial species and density
   write(*,*)'Initial PFTs: ', init_cohort_sps(1:init_cohort_N)
   write(*,*)'Initial Dens: ', init_cohort_Indiv(1:init_cohort_N)

   ! Initialize plant cohorts
   if (allocated(vegn%cohorts)) deallocate(vegn%cohorts)
   allocate(vegn%cohorts(1:init_cohort_N), STAT = istat)
   vegn%n_cohorts = init_cohort_N
   do i=1,init_cohort_N
      cp => vegn%cohorts(i)
      cp%status  = LEAF_OFF ! ON=1, OFF=0 ! ON
      cp%layer   = 1
      cp%age     = 0
      cp%topyear = 0.0
      cp%species = init_cohort_sps(i)
      cp%nindivs = init_cohort_Indiv(i) ! trees/m2
      cp%nsc     = init_cohort_nsc(i)
      cp%OrganC(I_SW) = init_cohort_bsw(i)
      cp%OrganC(I_HW) = init_cohort_bHW(i)
      BMwood     = cp%OrganC(I_SW) + cp%OrganC(I_HW)  ! kgC /tree
      call initialize_cohort_from_biomass(cp,BMwood,maxval(vegn%psi_soil(:)))
   enddo
end subroutine initialize_cohorts

!============================================================
subroutine initialize_soil(vegn)
   implicit none
   type(vegn_tile_type),intent(inout) :: vegn

   ! Initial Soil pools and environmental conditions
   vegn%SOC(1)    = init_litter_C ! metabolic litter pool, kgC m-2
   vegn%SOC(4)    = init_fast_SOC ! kgC m-2
   vegn%SOC(5)    = init_slow_SOC ! slow soil carbon pool, (kg C/m2)
   vegn%SON(4)    = vegn%SOC(4)/CN0SOM(4)  ! fast soil nitrogen pool, (kg N/m2)
   vegn%SON(5)    = vegn%SOC(5)/CN0SOM(5)  ! slow soil nitrogen pool, (kg N/m2)
   vegn%mineralN  = init_mineralN  ! Mineral nitrogen pool, (kg N/m2)
   vegn%previousN = vegn%mineralN
   !Soil water
   vegn%soiltype = soiltype
   vegn%WILTPT   = max(soilpars(soiltype)%vwc_wp, zero_thld)
   vegn%FLDCAP   = max(soilpars(soiltype)%vwc_fc, vegn%WILTPT + 0.05)
   vegn%wcl      = vegn%FLDCAP ! vegn%WILTPT + 0.5 * (vegn%FLDCAP-vegn%WILTPT)
   vegn%W0_WILT  = vegn%WILTPT * sum(thksl(:)) * 1000.
   vegn%W0topSL  = (vegn%FLDCAP-vegn%WILTPT) * sum(thksl(1:topSL)) * 1000. ! maximal free soil water of topSL layers
   vegn%thetaS   = 1.0 ! 0.5
   call SoilWater_psi_K(vegn)
end subroutine initialize_soil

! ============================================================================
! Initialize a cohort by initial biomass and soil water conditions
subroutine initialize_cohort_from_biomass(cc,btot,psi_s0)
  implicit none
  type(cohort_type), intent(inout) :: cc
  real,intent(in)    :: btot ! total biomass per individual, kg C
  real,intent(in)    :: psi_s0 ! Initial stem water potential

  !---- local vars ------------
  integer :: i

  associate(sp=>spdata(cc%species))
    call BM2Architecture(cc,btot)
    call update_max_LFR_NSN(cc)
    if(sp%leafLS>1.0)then
      cc%leafage = 0.5 ! 1.0
      cc%OrganC(I_LF) = cc%bl_max
    else
      cc%leafage = 0.0
      cc%OrganC(I_LF) = 0.0
    endif
    cc%nsc          = ccNSCmax(cc)
    cc%OrganC(I_RT) = cc%br_max
    cc%OrganC(I_SD) = 0.0

    ! N pools
    cc%NSN   = 5.0*(cc%bl_max/sp%CN0(I_LF) + cc%br_max/sp%CN0(I_RT))
    do i = I_LF, I_SD ! leaf, root, sapwood, heartwood, seed
      cc%OrganN(i) = cc%OrganC(i)/sp%CN0(i)
    enddo

    ! ----------Plant hydraulics----------
    cc%Nrings  = 1
    cc%WTC0(1) = NewWoodWTC(cc)
    cc%Kx(1)   = NewWoodKx(cc)
    cc%Rring(1)= cc%DBH/2.0
    cc%Lring(1)= HT2Lpath(cc%height) !Max(cc%height,0.01)
    cc%Aring(1)= PI * cc%Rring(1)**2
    cc%Ktrunk  = cc%Aring(1) * cc%Kx(1)/cc%Lring(1)
    cc%treeHU  = 0.0
    cc%treeW0  = cc%WTC0(1) * cc%Aring(1)
    cc%farea(1)= 1.0
    cc%accH(1) = 0.0
    cc%plcH(1) = 0.0
    ! Initial psi
    cc%psi_stem = psi_s0
    cc%psi_leaf = cc%psi_stem - HT2MPa(cc%height) ! MPa
    call Update_plant_hydro_vars(cc)
    call plant_psi2water(cc)

  end associate
end subroutine initialize_cohort_from_biomass

!=======================================================================
!==================== Cohort management ================================
!=======================================================================
subroutine vegn_RelayerCohorts (vegn)
  ! Arrange crowns into canopy layers according to PPA
  implicit none
  type(vegn_tile_type), intent(inout) :: vegn ! input cohorts

  ! ---- local constants
  real, parameter :: tolerance = 1e-4
  real, parameter :: layer_vegn_cover = 1.0
  ! ---- local vars
  integer :: idx(vegn%n_cohorts) ! indices of cohorts in decreasing height order
  integer :: i ! new cohort index
  integer :: k ! old cohort index
  integer :: L ! layer index (top-down)
  integer :: N0,N1 ! initial and final number of cohorts
  real    :: frac ! fraction of the layer covered so far by the canopies
  type(cohort_type), allocatable :: cc(:), new(:)
  real    :: nindivs

  ! rank cohorts in descending order by height
  N0 = vegn%n_cohorts
  call move_alloc(vegn%cohorts, cc) ! old array, released at the end
  call rank_descending(cc(1:N0)%height,idx)

  ! calculate max possible number of new cohorts : it is equal to the number of
  ! old cohorts, plus the number of layers -- since the number of full layers is
  ! equal to the maximum number of cohorts split by the layer boundaries
  N1 = vegn%n_cohorts + int(sum(cc(1:N0)%nindivs*cc(1:N0)%Acrown))
  allocate(new(N1))

  ! copy cohort information to the new cohorts, splitting the old cohorts that
  ! stride the layer boundaries
  i = 1
  k = 1
  L = 1
  frac = 0.0
  nindivs = cc(idx(k))%nindivs
  do
     new(i)         = cc(idx(k))
     new(i)%nindivs = min(nindivs,(layer_vegn_cover-frac)/cc(idx(k))%Acrown)
     new(i)%layer   = min(L, CLmax)
     frac = frac+new(i)%nindivs*new(i)%Acrown
     nindivs = nindivs - new(i)%nindivs

     if (abs(nindivs*cc(idx(k))%Acrown)<tolerance) then
       new(i)%nindivs = new(i)%nindivs + nindivs ! allocate the remainder of individuals to the last cohort
       if (k==N0) exit ! end of loop
       k = k+1
       nindivs = cc(idx(k))%nindivs  ! go to the next input cohort
     endif

     if (abs(layer_vegn_cover - frac)<tolerance) then
       L = L+1
       frac = 0.0              ! start new layer
     endif
     i = i+1
  enddo

  ! replace the array of cohorts
  call move_alloc(new, vegn%cohorts)
  vegn%n_cohorts = i

  ! update layer fraction for each cohort
  do i=1, vegn%n_cohorts
     vegn%cohorts(i)%layerfrac = vegn%cohorts(i)%nindivs * vegn%cohorts(i)%Acrown
  enddo

  ! The old cohort array (cc) is released automatically on return
end subroutine vegn_RelayerCohorts

!============================================================================
! Merge similar cohorts in a tile
! Only merge cohorts within current cohort array, Weng, 06/21/2025
subroutine vegn_mergecohorts(vegn)
  implicit none
  type(vegn_tile_type), intent(inout) :: vegn

  ! ---- local vars
  logical :: merged(vegn%n_cohorts)        ! mask to skip cohorts that were already merged
  integer :: i, j

  merged(:) = .FALSE.
  do i = 1, vegn%n_cohorts
     if(merged(i)) cycle ! skip cohorts that were already merged
     ! Go through rest cohorts for merging them into the current one
     do j = i+1, vegn%n_cohorts
        if (Mergeable_cohorts(vegn%cohorts(j),vegn%cohorts(i))) then
           call merge_cohorts(vegn%cohorts(j),vegn%cohorts(i))
           merged(j) = .TRUE.
        endif
     enddo
  enddo

end subroutine vegn_mergecohorts

! ============================================================================
! Remove low density cohorts, seperated from vegn_mergecohorts, Weng, 2014-07-22
! If MergeLowDenCohorts is True, this routine only remove zero density
! cohorts and the low density cohorts that have no other cohorts with the
! same PFT in a layer. Weng, 06/25/2025

subroutine vegn_Remove_empty_cc(vegn)
  implicit none
  type(vegn_tile_type), intent(inout) :: vegn

  ! ---- local vars
  logical :: keep(vegn%n_cohorts) ! cohorts with nindivs > min_nindivs
  integer :: k

  keep = vegn%cohorts(1:vegn%n_cohorts)%nindivs > min_nindivs
  k = count(keep)

  ! Remove cohorts that have low individuals (their mass goes to soil pools)
  ! If k == 0, keep all cohorts: the model does not allow zero cohorts.
  if (k > 0 .and. k < vegn%n_cohorts) call Cohort_compact(vegn, keep)
end subroutine vegn_Remove_empty_cc

! ============================================================================
! kill old grass cohorts (cc%age > ResetAge+2), leftover of phenological reseting for any reason
! Weng, 01/22/2023
subroutine Remove_old_grasses(vegn)
  implicit none
  type(vegn_tile_type), target, intent(inout) :: vegn

  ! ---- local vars
  type(cohort_type), pointer :: cp
  logical :: OldGrass(vegn%n_cohorts)     ! mask of old grass cohorts
  real    :: oldage
  integer :: i,k

  ! Flag old grass cohorts
  oldage = ResetAge + 2.0
  do i = 1, vegn%n_cohorts
    cp => vegn%cohorts(i)
    OldGrass(i) = (spdata(cp%species)%lifeform == 0 .and. cp%age > oldage)
  enddo

  ! Number of cohorts that are not old grass
  k = count(.not. OldGrass)

  ! Remove cohorts that are old grass (their C and N go to soil pools)
  if (k > 0 .and. k < vegn%n_cohorts) call Cohort_compact(vegn, .not. OldGrass)
  if (k == 0) write(*,*)'in Remove_old_grasses: All cohorts are old grass, No action!'
end subroutine Remove_old_grasses

! ============================================================================
! Helpers for changing the number of cohorts, Weng, 11/27/2026
! vegn%cohorts can be larger than vegn%n_cohorts (spare capacity); only
! vegn%cohorts(1:vegn%n_cohorts) are active cohorts.
!----------------------------------------------------------------------------
! Make sure vegn%cohorts can hold n cohorts. Existing cohorts are kept.
! The array is reallocated (to exactly n) only when it is too small, so
! pointers to cohorts must be re-associated after calling this routine.
! No extra capacity is added since vegn_RelayerCohorts resizes the array anyway.
subroutine Cohort_reserve(vegn, n)
  implicit none
  type(vegn_tile_type), intent(inout) :: vegn
  integer,              intent(in)    :: n

  ! ---- local vars
  type(cohort_type), allocatable :: cc(:)

  ! Nested IFs: size() must not be evaluated for an unallocated array
  if (allocated(vegn%cohorts)) then
    if (size(vegn%cohorts) >= n) return
  endif

  ! Set up a new cohort array
  allocate(cc(n))
  if (allocated(vegn%cohorts)) then
    cc(1:vegn%n_cohorts) = vegn%cohorts(1:vegn%n_cohorts)
  endif
  call move_alloc(cc, vegn%cohorts) ! frees the old array
end subroutine Cohort_reserve

!----------------------------------------------------------------------------
! Remove the cohorts with keep = .false. in place, keeping the order of the
! others. The C and N of the removed cohorts go to soil pools (plant2soil).
subroutine Cohort_compact(vegn, keep)
  implicit none
  type(vegn_tile_type), intent(inout) :: vegn
  logical,              intent(in)    :: keep(:) ! size >= vegn%n_cohorts

  ! ---- local vars
  integer :: i, j

  j = 0
  do i = 1, vegn%n_cohorts
    if (keep(i)) then
      j = j + 1
      if (j < i) vegn%cohorts(j) = vegn%cohorts(i)
    else
      call plant2soil(vegn, vegn%cohorts(i), vegn%cohorts(i)%nindivs)
    endif
  enddo
  vegn%n_cohorts = j
end subroutine Cohort_compact

! ============================================================================
! Reset grass cohorts older than ResetAge+2 
! Old grass cohorts of a species are pooled into one seedling cohort, as in
! the grass reset of vegn_phenology
subroutine reset_old_grasses(vegn)
  implicit none
  type(vegn_tile_type), target, intent(inout) :: vegn

  ! ---- local vars
  logical :: DoReset(vegn%n_cohorts)
  real    :: oldage
  integer :: i

  oldage = ResetAge + 2.0
  DoReset(:) = .false.
  do i = 1, vegn%n_cohorts
    associate (cp => vegn%cohorts(i), sp => spdata(vegn%cohorts(i)%species))
      if (sp%lifeform == 0 .and. cp%age > oldage .and. cp%nindivs > zero_thld) &
        DoReset(i) = .true.
    end associate
  enddo
  if (any(DoReset)) call reset_grass_cohorts(vegn, DoReset)
end subroutine reset_old_grasses

! ============================================================================
! Reset grass cohorts flagged in DoReset, pooled by species
! All flagged cohorts of a species are combined into one cohort (the first
! flagged cohort starting a growing season today, else the first flagged one).
! The total density is capped so that the species' crown area at seedling size
! does not exceed f_cover * MaxGrassCA times its share of the C of all living
! grasses (reset or not). Seedling structure stays at
! size s0_plant; all the species' N is evenly distributed to the seedlings
! (totN = spN/nindivs), and unused C goes to the seedlings' NSC as rhizome
! storage (above m_rhizome*NSCmax the excess goes to metabolic litter).
! The other flagged cohorts
! get nindivs = 0 and are removed later by vegn_Remove_empty_cc.
! Used by vegn_phenology and reset_old_grasses
subroutine reset_grass_cohorts(vegn, DoReset)
  implicit none
  type(vegn_tile_type), target, intent(inout) :: vegn
  logical,              intent(in)    :: DoReset(vegn%n_cohorts)

  ! ---- local vars
  type(cohort_type), pointer :: cc
  real    :: totC, totN, nindivs, totGrassC, Acrown0, GrassMax, exC
  real    :: spC(0:MSPECIES), spN(0:MSPECIES) ! pooled C and N by grass species, kg
  integer :: ifirst(0:MSPECIES)  ! cohort holding the pooled species
  integer :: status0
  integer :: i, isp
  real    :: Wold, Wnew ! plant water of a species before and after the reset, kg m-2

  spC(:) = 0.0; spN(:) = 0.0; ifirst(:) = 0
  do i = 1, vegn%n_cohorts
    if (.not. DoReset(i)) cycle
    cc => vegn%cohorts(i)
    isp = cc%species
    spC(isp) = spC(isp) + IndividualTotC(cc) * cc%nindivs
    spN(isp) = spN(isp) + TreeTotalN(cc)     * cc%nindivs
    ! Pooled biomass goes into the first cohort starting a growing season today
    if (ifirst(isp) == 0 .and. cc%firstday) ifirst(isp) = i
  enddo
  ! Without a cohort starting a growing season, use the first flagged cohort
  do i = 1, vegn%n_cohorts
    if (DoReset(i) .and. ifirst(vegn%cohorts(i)%species) == 0) ifirst(vegn%cohorts(i)%species) = i
  enddo

  ! Total C of all living grasses, including those not reset today
  totGrassC = 0.0
  do i = 1, vegn%n_cohorts
    cc => vegn%cohorts(i)
    if (spdata(cc%species)%lifeform == 0 .and. cc%nindivs > zero_thld) &
      totGrassC = totGrassC + IndividualTotC(cc) * cc%nindivs
  enddo

  do isp = 0, MSPECIES
    if (ifirst(isp) == 0 .or. totGrassC <= zero_thld) cycle
    associate (sp => spdata(isp))
      ! Crown area of an individual at seedling size (see setup_seedling)
      Acrown0  = max(DBH2CA(BM2DBH(sp%f_iniBSW * sp%s0_plant, isp), isp), 0.002)
      GrassMax = f_cover * (spC(isp)/totGrassC) * MaxGrassCA / Acrown0
      ! Number of seedlings is defined by available C and s0_plant
      nindivs  = min(GrassMax, spC(isp) / sp%s0_plant)
      if (nindivs > zero_thld) then
        ! Water held by the cohorts being reset
        Wold = 0.0
        do i = 1, vegn%n_cohorts
          if (DoReset(i) .and. vegn%cohorts(i)%species == isp) &
            Wold = Wold + vegn%cohorts(i)%nindivs *                         &
              (vegn%cohorts(i)%W_lf + vegn%cohorts(i)%W_sw + vegn%cohorts(i)%W_hw)
        enddo
        cc => vegn%cohorts(ifirst(isp))
        ! Remove the other cohorts of this species
        do i = 1, vegn%n_cohorts
          if (DoReset(i) .and. vegn%cohorts(i)%species == isp .and. i /= ifirst(isp)) &
            vegn%cohorts(i)%nindivs = 0.0
        enddo
        cc%nindivs = nindivs

        ! Seedling structure is kept at size s0_plant;
        ! all available N is evenly distributed to the seedlings
        status0 = cc%status
        totC = sp%s0_plant
        totN = spN(isp) / nindivs
        call setup_seedling(cc, totC, totN)
        ! Old plant water, minus what the seedlings hold, is released to the soil.
        ! If the seedlings hold more, the difference comes from the first soil layer
        Wnew = nindivs * (cc%W_lf + cc%W_sw + cc%W_hw)
        if (Wold > Wnew) then
          vegn%W_return = vegn%W_return + (Wold - Wnew)
        else
          vegn%wcl(1) = vegn%wcl(1) + (Wold - Wnew)/(thksl(1)*1000.0)
        endif
        ! Leaf on at the start of a growing season; otherwise keep the old status
        if (cc%firstday) then
          cc%status = LEAF_ON
        else
          cc%status = status0
        endif

        ! Unused C (when nindivs is limited by GrassMax) is put into NSC
        cc%nsc = cc%nsc + max(0.0, spC(isp) - nindivs * totC) / nindivs
        ! NSC above m_rhizome*NSCmax goes to metabolic litter
        exC = max(0.0, cc%nsc - cc%NSCmax*m_rhizome) * nindivs
        cc%nsc = cc%nsc - exC / nindivs
        vegn%SOC(1)  = vegn%SOC(1) + exC
      endif
    end associate
  enddo
end subroutine reset_grass_cohorts

! ============================================================================
! Merge cohort c1 into c2, regardless of their sizes and densities
! Updated by ChatGPT 02/12/2026
subroutine merge_cohorts(c1, c2) ! Put c1 into c2
  implicit none
  type(cohort_type), intent(inout) :: c1
  type(cohort_type), intent(inout) :: c2

  real    :: x1, x2           ! normalized relative weights
  real    :: Ntot, btot
  real    :: c2H, c2DBH
  real    :: dbh_scale, h_scale
  integer :: i

  ! Set up merging weights (x1 and x2)
  Ntot = c1%nindivs + c2%nindivs
  if (Ntot <= zero_thld) then
    ! Nothing meaningful to merge; keep it safe.
    c1%nindivs = 0.0
    return
  endif

  x1 = c1%nindivs / Ntot
  x2 = c2%nindivs / Ntot

  c2DBH = c2%dbh
  c2H   = c2%height

  ! Update c2 (merging c1 into c2)
  c2%ccID    = c1%ccID
  c2%nindivs = Ntot
  c2%age     = x1 * c1%age     + x2 * c2%age
  c2%topyear = x1 * c1%topyear + x2 * c2%topyear

  !  Carbon
  c2%OrganC(I_LF) = x1 * c1%OrganC(I_LF) + x2 * c2%OrganC(I_LF)
  c2%OrganC(I_RT) = x1 * c1%OrganC(I_RT) + x2 * c2%OrganC(I_RT)
  c2%OrganC(I_SW) = x1 * c1%OrganC(I_SW) + x2 * c2%OrganC(I_SW)
  c2%OrganC(I_HW) = x1 * c1%OrganC(I_HW) + x2 * c2%OrganC(I_HW)
  c2%OrganC(I_SD) = x1 * c1%OrganC(I_SD) + x2 * c2%OrganC(I_SD)
  c2%nsc   = x1 * c1%nsc   + x2 * c2%nsc
  c2%resg  = x1 * c1%resg  + x2 * c2%resg ! growth respiration not yet paid

  !  Nitrogen
  c2%OrganN(I_LF) = x1 * c1%OrganN(I_LF) + x2 * c2%OrganN(I_LF)
  c2%OrganN(I_RT) = x1 * c1%OrganN(I_RT) + x2 * c2%OrganN(I_RT)
  c2%OrganN(I_SW) = x1 * c1%OrganN(I_SW) + x2 * c2%OrganN(I_SW)
  c2%OrganN(I_HW) = x1 * c1%OrganN(I_HW) + x2 * c2%OrganN(I_HW)
  c2%OrganN(I_SD) = x1 * c1%OrganN(I_SD) + x2 * c2%OrganN(I_SD)
  c2%NSN   = x1 * c1%NSN   + x2 * c2%NSN

  ! Water content
  c2%W_lf  = x1 * c1%W_lf  + x2 * c2%W_lf
  c2%W_sw  = x1 * c1%W_sw  + x2 * c2%W_sw
  c2%W_hw  = x1 * c1%W_hw  + x2 * c2%W_hw

  ! Allometry recalculation
  btot = c2%OrganC(I_SW) + c2%OrganC(I_HW)
  if (btot > 0.0) then
    call BM2Architecture(c2, btot)
  else
    ! No stem carbon (e.g., dormant grasses): allometry would give a zero size,
    ! so use the density-weighted size of the two cohorts
    c2%DBH    = x1 * c1%DBH    + x2 * c2%DBH
    c2%height = x1 * c1%height + x2 * c2%height
    c2%Acrown = x1 * c1%Acrown + x2 * c2%Acrown
  endif
  call update_max_LFR_NSN(c2) ! bl_max, br_max, NSCmax, NSNmax from Acrown
  call Update_plant_hydro_vars(c2)
  ! Conserve water after allometry change: excess leaf water flows back to stem
  if (c2%W_lf > c2%Wmax_l) then
    c2%W_sw = c2%W_sw + (c2%W_lf - c2%Wmax_l)
    c2%W_lf = c2%Wmax_l
  endif
  c2%W_lf = max(c2%Wmin_l, c2%W_lf)
  c2%W_sw = min(max(c2%Wmin_s, c2%W_sw), c2%Wmax_s)
  call Plant_water2psi_exp(c2)

  ! Reset tree rings' hydraulics
  c2%Kx    = x1 * c1%Kx    + x2 * c2%Kx
  c2%WTC0  = x1 * c1%WTC0  + x2 * c2%WTC0
  c2%accH  = x1 * c1%accH  + x2 * c2%accH
  c2%farea = x1 * c1%farea + x2 * c2%farea

  ! Recalculate ring variables
  if (c2DBH > zero_thld) then
    dbh_scale = c2%dbh / c2DBH
    c2%Rring  = c2%Rring * dbh_scale
  endif

  if (c2H > zero_thld) then
    h_scale   = c2%height / c2H
    c2%Lring  = c2%Lring * h_scale
  endif

  do i = 2, MIN(c2%Nrings, Ysw_max)
    if (c2%Rring(i) > c2%Rring(i-1)) then
      c2%Aring(i) = PI * (c2%Rring(i)**2 - c2%Rring(i-1)**2)
    else
      c2%Aring(i) = 0.0
    endif
  enddo

  ! Update tree trunk sapwood area and conductance
  call calculate_Asap_Ktrunk(c2)

  ! Zero c1's desnity so that it can be removed by vegn_Remove_empty_cc
  c1%nindivs = 0.0

end subroutine merge_cohorts

! ============================================================================
! Updated by ChatGPT 02/12/2026
function Mergeable_cohorts(c1, c2) result(is_mergeable)
  implicit none
  type(cohort_type), intent(in) :: c1, c2

  logical :: is_mergeable
  logical :: sameSpecies, sameLayer, sameSize, sameSizeTree, sameSizeGrass
  logical :: LowDensity, Not_ZeroDensity
  real    :: ddbh, rel_ddbh

  LowDensity = .False. ! Default

  ! Mergeable criteria:
  Not_ZeroDensity = (c1%nindivs > zero_thld) .and. (c2%nindivs > zero_thld)
  sameSpecies     = (c1%species == c2%species)

  sameLayer = (c1%layer == c2%layer) .or. &
              ((spdata(c1%species)%lifeform == 0) .and. &
               (spdata(c2%species)%lifeform == 0) .and. &
               (c1%layer > 1 .and. c2%layer > 1))

  ddbh = abs(c1%DBH - c2%DBH)

  ! IMPORTANT: Avoid division by zero AND avoid relying on short-circuit .OR.
  sameSizeTree = .False.
  if ((spdata(c1%species)%lifeform > 0) .and. (spdata(c2%species)%lifeform > 0)) then
    if (c2%DBH > zero_thld) then
      rel_ddbh     = ddbh / c2%DBH
      sameSizeTree = (rel_ddbh < diff_S0) .or. (ddbh < 0.001)
    else
      sameSizeTree = (ddbh < 0.001)
    endif
  endif

  sameSizeGrass = (spdata(c1%species)%lifeform == 0) .and. &
                  (spdata(c2%species)%lifeform == 0) .and. &
                  (abs(c1%DBH - c2%DBH) < zero_thld)  ! it'll be always true for grasses

  sameSize = sameSizeTree .or. sameSizeGrass

  if (MergeLowDenCohorts) then
    LowDensity = (c1%nindivs < min_nindivs) .or. (c2%nindivs < min_nindivs)
  endif

  is_mergeable = sameSpecies .and. sameLayer      &
                 .and. Not_ZeroDensity            &
                 .and. (sameSize .or. LowDensity)

end function Mergeable_cohorts

!======================= Specific experiments ================================
!=======================================================================

!================ For single cohort test 02/21/2024 =====================
subroutine vegn_SingleCohort_annual_update(vegn)
  implicit none
  type(vegn_tile_type), intent(inout) :: vegn

  call vegn_reprod_samesized(vegn)
  call vegn_Wood_turnover(vegn)
  call vegn_selfthinning(vegn)
  call vegn_cohort_update(vegn)
end subroutine vegn_SingleCohort_annual_update

!========================================================================
subroutine vegn_reprod_samesized(vegn)
  ! This subroutine only generates the exact same individuals as parents
  ! Annual time step. (02/21/2024)
  implicit none
  type(vegn_tile_type), target, intent(inout) :: vegn

  !-----local--------
  type(cohort_type), pointer :: cc ! parent and child cohort pointers
  integer :: i
  real :: plantC, plantN
  real :: n_new, n_newC, n_newN
  real :: N_demand, N_left, C_demand, C_left

  !--------- Reproduction ---------------
  !looping through cohorts and convert their C_seed to plants
  !by increasing cc%n
  ! Looping through all cohorts
  do i=1, vegn%n_cohorts
     cc => vegn%cohorts(i)
     !Carbon content of a current individual of this cohort
     plantC = IndividualTotC(cc)
     plantN = TreeTotalN(cc)
     n_newC  = cc%OrganC(I_SD) * cc%nindivs / plantC
     n_newN  = cc%OrganN(I_SD) * cc%nindivs / plantN
     n_new = min(n_newC, n_newN)

     N_demand = n_new * plantN
     C_demand = n_new * plantC

     ! Update density and seed pools
     if(n_new > zero_thld)then
        cc%nindivs  = cc%nindivs + n_new
        ! Compute leftovers using nindivs_new so that the seedN/seedC carried
        ! by the n_new new individuals (copies of parent) is included before
        ! zeroing, preventing an n_new*seedN leak.
        N_left = cc%OrganN(I_SD) * cc%nindivs - N_demand
        C_left = cc%OrganC(I_SD) * cc%nindivs - C_demand
        cc%NSN = cc%NSN + N_left/cc%nindivs ! put the left N back to NSN pool
        cc%NSC = cc%NSC + C_left/cc%nindivs
        cc%OrganC(I_SD) = 0.0
        cc%OrganN(I_SD) = 0.0
     endif
  enddo
end subroutine vegn_reprod_samesized

!========================================================================
subroutine vegn_Wood_turnover(vegn)
  ! Mortality for the single cohort test, 02/21/2024
  implicit none
  type(vegn_tile_type), target, intent(inout) :: vegn

  !-------local var----------
  type(cohort_type), pointer :: cc    ! current cohort
  real :: loss_coarse, lossN_coarse, loss_fine, lossN_fine
  real :: alpha_WD ! turnover rate, fraction per day
  real :: dCSW, dCHW, dNHW, dNSW  ! Turnover of tissues
  real :: dAleaf, dBL,dBR,dNL,dNR
  integer :: i

  ! update plant carbon and nitrogen for all cohorts
  do i = 1, vegn%n_cohorts
     cc => vegn%cohorts(i)
     associate ( sp => spdata(cc%species) )

     ! Wood turnover
     alpha_WD = mortality_rate(cc)
     dCSW = cc%OrganC(I_SW) * alpha_WD
     dNSW = cc%OrganN(I_SW) * alpha_WD
     dCHW = cc%OrganC(I_HW) * alpha_WD
     dNHW = cc%OrganN(I_HW) * alpha_WD

     ! Update plant C and N pools
     cc%OrganC(I_SW)  = cc%OrganC(I_SW) - dCSW
     cc%OrganC(I_HW)  = cc%OrganC(I_HW) - dCHW
     cc%OrganN(I_SW)  = cc%OrganN(I_SW) - dNSW
     cc%OrganN(I_HW)  = cc%OrganN(I_HW) - dNHW

     !! update plant architecture given increase of bsw
     call BM2Architecture(cc, cc%OrganC(I_SW)+cc%OrganC(I_HW))

     ! Update bl_max, br_max, and NSNmax with shifts from understory to the top layer
     call update_max_LFR_NSN(cc)

     ! Update leaves and fine roots
     dBL = max(0.0, cc%OrganC(I_LF) - cc%bl_max)
     dBR = max(0.0, cc%OrganC(I_RT) - cc%br_max)
     dNL = dBL/sp%CN0(I_LF)
     dNR = dBR/sp%CN0(I_RT)

     cc%OrganC(I_LF) = cc%OrganC(I_LF) - dBL
     cc%OrganC(I_RT) = cc%OrganC(I_RT) - dBR
     cc%OrganN(I_LF) = cc%OrganN(I_LF) - dNL
     cc%OrganN(I_RT) = cc%OrganN(I_RT) - dNR

     ! Update leaf area and LAI
     cc%Aleaf = BL2Aleaf(cc%OrganC(I_LF),cc)

     ! put C and N into soil pools
     dAleaf = BL2Aleaf(dBL,cc)
     loss_coarse  = (1.-l_fract) * cc%nindivs * (dBL - dAleaf * LMAmin + dCSW + dCHW)
     loss_fine    = (1.-l_fract) * cc%nindivs * (dBR + dAleaf * LMAmin)
     lossN_coarse = (1.-retransN)* cc%nindivs * (dNL - dAleaf * sp%LNbase + dNSW + dNHW)
     lossN_fine   = (1.-retransN)* cc%nindivs * (dNR + dAleaf * sp%LNbase)

     vegn%SOC(1) = vegn%SOC(1)   +  &
                   fsc_fine * loss_fine + fsc_wood * loss_coarse
     vegn%SOC(2) = vegn%SOC(2) +  &
                   ((1.-fsc_fine)*loss_fine + (1.-fsc_wood)*loss_coarse)
     vegn%SON(1)  = vegn%SON(1) +    &
                   fsc_fine * lossN_fine + fsc_wood * lossN_coarse
     vegn%SON(2) = vegn%SON(2) + &
                   (1.-fsc_fine) * lossN_fine + (1.-fsc_wood) * lossN_coarse

     !    annual N from plants to soil
     vegn%NorgP2S = vegn%NorgP2S + lossN_fine + lossN_coarse

#ifdef Hydro_test
     ! Release water in lost plant tissues to the soil
     vegn%W_return = vegn%W_return + cc%nindivs * &
                   (cc%W_lf * dBL /(cc%OrganC(I_LF) + dBL) + &
                    cc%W_sw * dCSW/(cc%OrganC(I_SW) + dCSW)+ &
                    cc%W_hw * dCHW/(cc%OrganC(I_HW) + dCHW))
#endif

    END ASSOCIATE
  enddo
end subroutine vegn_Wood_turnover

!========================================================================
subroutine vegn_selfthinning(vegn)
  ! Selfthinning removes the individuals that cannot be hold.
  ! Daily time step. 02/21/2024
  implicit none
  type(vegn_tile_type), target, intent(inout) :: vegn

  !-----local--------
  type(cohort_type), pointer :: cc ! parent and child cohort pointers
  real  :: totalCA, CAcrown, dn
  integer :: i, L

  L = 1
  totalCA = 0.0
  do i=1, vegn%n_cohorts
     cc => vegn%cohorts(i)
     associate (sp => spdata(cc%species) )
       CAcrown  = (1.0 + sp%f_cGap) * cc%Acrown
       totalCA  = totalCA + cc%nindivs * CAcrown
       cc%layer = L
       if(totalCA .gt. L) then
           ! selfthinning
           dn = MIN(cc%nindivs,(totalCA - L) / CAcrown)
           ! Record the actual mortality rate for output
           cc%mu = mortality_rate(cc) + dn/cc%nindivs
           ! Kill some trees in this cohort to let totalCA = L
           cc%nindivs = cc%nindivs - dn
           totalCA = totalCA - dn * CAcrown
           ! Put the dead trees carbon to soil pools, pp%Tpool (1,12,1)
           call plant2soil(vegn,cc,dn)
       endif
     end associate
  enddo
end subroutine vegn_selfthinning

!=======================================================================
! Put missing PFTs back from the initial cohorts (initialCC)
! 10/17/2018, Weng
subroutine vegn_species_recovery (vegn)
  implicit none
  type(vegn_tile_type), target, intent(inout) :: vegn

  ! ---- local vars
  type(cohort_type), pointer :: cc ! parent and child cohort pointers
  integer,dimension(MSPECIES) :: initialPFTs, currPFTs, missingPFTs
  real :: addedC, addedN ! seed pool of productible PFTs
  real :: totC, totN
  integer :: newcohorts, matchflag
  integer :: nPFT0 ! number of initial PFTs
  integer :: nPFTs ! number of new cohorts to be created
  integer :: i, j, k, n ! cohort indices

  ! Looping through all current cohorts and get the exsiting PFTs
  currPFTs = -999 ! the code of existing PFT
  nPFTs = 0
  do k=1, vegn%n_cohorts
     cc => vegn%cohorts(k)
     matchflag = 0
     do i=1,nPFTs
        if(cc%species == currPFTs(i))then
            matchflag = 1
            exit
        endif
     enddo
     if(matchflag==0)then ! when it is a new PFT, put it to the next place
        nPFTs            = nPFTs + 1 ! update the number of existing PFTs
        currPFTs(nPFTs) = cc%species ! PFT number
     endif
  enddo ! k, vegn%n_cohorts
  !write(*,'(A12,16(I4,","))')'current cc',currPFTs(1:nPFTs)

  ! Looping through all initial cohorts and get the initial PFTs
  initialPFTs = -999 ! the code of initial PFT
  nPFT0 = 0
  do k=1, vegn%n_initialCC
     cc => vegn%initialCC(k)
     !initialPFTs(k) = cc%species
     !nPFT0 = nPFT0 + 1
     matchflag = 0
     do i=1,nPFT0
        if(cc%species == initialPFTs(i))then
            matchflag = 1
            exit
        endif
     enddo
     if(matchflag==0)then ! when it is a new PFT, put it to the next place
        nPFT0      = nPFT0 + 1 ! update the number of existing PFTs
        initialPFTs(nPFT0) = cc%species ! PFT number
     endif
  enddo ! k, vegn%n_initialCC
  !write(*,'(A12,16(I4,","))')'initial cc',initialPFTs(1:nPFT0)

  ! Get missing PFT(s)
  missingPFTs = -999
  n = 0
  if(nPFTs < nPFT0)then
      do i=1, nPFT0
         matchflag = 0
         do j=1, nPFTs ! go through all current PFTs
            if(initialPFTs(i)==currPFTs(j))then
               matchflag = 1
               exit
            endif
         enddo
         if(matchflag ==0)then
             n = n + 1
             missingPFTs(n) = initialPFTs(i)
         endif
      enddo
      !write(*,*)'missing PFTs',missingPFTs(1)
  endif

  ! Generate new cohorts
  addedC = 0.0
  addedN = 0.0
  newcohorts = n ! New corhots to be parameterized by n missing PFTs
  if (newcohorts >= 1) then   ! build new cohorts for seedlings
     ! Make room for the new cohorts (existing cohorts are kept in place)
     call Cohort_reserve(vegn, vegn%n_cohorts + newcohorts)

     ! set up new cohorts
     k = vegn%n_cohorts
     do i = 1, newcohorts
        k = k+1 ! increment new cohort index
        cc => vegn%cohorts(k)
        ! find out the equivalent initial cohort with species n
        do n=1, vegn%n_initialCC
            if(vegn%initialCC(n)%species == missingPFTs(i))then
               ! update new cohort parameters
               cc = vegn%initialCC(n) ! Reset the missing PFT to the initial
               ! Give the new cohort an ID
               cc%ccID = MaxCohortID + i
               totC = IndividualTotC(cc)
               totN = TreeTotalN(cc) ! includes seedN, consistent with totC
               call setup_seedling(cc,totC,totN)
               ! Take water from the second soil layer, as in reproduction
               vegn%wcl(2) = Max(0.0, vegn%wcl(2) - &
                 cc%nindivs*(cc%W_lf+cc%W_sw+cc%W_hw)/(thksl(2)*1000.0))
               exit
            endif
        enddo
        addedC = addedC + cc%nindivs * totC
        addedN = addedN + cc%nindivs * totN
     enddo

     MaxCohortID = MaxCohortID + newcohorts
     vegn%n_cohorts = k

     ! Make carbon and nitrogen balance by substracting addedC and addedN from SOM5
     if(addedC > 0.99*vegn%SOC(5)) &
        write(*,*)'vegn_species_recovery: SOC(5) too small, C not balanced by',addedC-0.99*vegn%SOC(5)
     if(addedN > 0.99*vegn%SON(5)) &
        write(*,*)'vegn_species_recovery: SON(5) too small, N not balanced by',addedN-0.99*vegn%SON(5)
     vegn%SOC(5) = vegn%SOC(5) - min(0.99*vegn%SOC(5),addedC)
     vegn%SON(5) = vegn%SON(5) - min(0.99*vegn%SON(5),addedN)
  endif ! set up newly moved-in cohorts

end subroutine vegn_species_recovery

! =============================================================================
! Added by Weng 2015-02-29
subroutine vegn_annualLAImax_update(vegn)
  ! used for updating LAImax according to mineral N in soil
  ! Potential problems:
  !   1. All species LAImax are updated
  !   2. For evergreen, LAImax can be lower than current LAI.
  !  Weng, 2017-08-02
  implicit none
  type(vegn_tile_type), intent(inout) :: vegn

  ! ---- local vars
  real   :: LAImin, LAIfixedN, LAImineralN
  real   :: LAI_Nitrogen
  integer :: i

  LAImin       = 0.5
  vegn%previousN = 0.8 * vegn%previousN + 0.2 * vegn%Nm_Soil
  do i=0,MSPECIES
      associate (sp => spdata(i) )

      LAIfixedN  = 0.5 * sp%R0_Nfix * sp%CN0(I_LF) * sp%leafLS
      LAImineralN = 0.5*vegn%previousN*sp%CN0(I_LF)*sp%leafLS/sp%LMA
      LAI_nitrogen = LAIfixedN + LAImineralN

      spdata(i)%LAImax = MAX(LAImin, MIN(LAI_nitrogen,sp%LAI_light))
      spdata(i)%LAImax_u = MIN(sp%LAImax,1.2)
      end associate
  enddo

end subroutine vegn_annualLAImax_update

!==============================================================
!Weng, 06-13-2021, Crown gap with biodiversity
subroutine vegn_gap_fraction_update(vegn)
  implicit none
  type(vegn_tile_type), target, intent(inout) :: vegn

  !----- local var --------------
  type(cohort_type),pointer :: cc
  real :: totCA, CA(0:MSPECIES), f_keep
  integer :: i

  ! Calculate totCA and each PFT's CA
  totCA     = 0.0
  CA(:)     = 0.0
  do i = 1, vegn%n_cohorts
     cc => vegn%cohorts(i)
     totCA = totCA + cc%Acrown * cc%nindivs
     CA(cc%species) = CA(cc%species) + cc%Acrown * cc%nindivs
  enddo
  !Calculate f_keep
  f_keep = 0.0
  do i=0, MSPECIES-1
    if(CA(i)>0.0)f_keep = f_keep + (CA(i)/totCA)**3
  enddo
  ! update f_cGap
  do i=0, MSPECIES-1
     if(CA(i)>0.0) spdata(i)%f_cGap = f_cGap(i) * f_keep
  enddo
  write(*,*)'PFT1_gap,PFT2_gap,f_keep',spdata(1)%f_cGap,spdata(2)%f_cGap,f_keep

end subroutine vegn_gap_fraction_update

!========================================================================
!=====================Plant hydraulics testing codes, not used =============
! Weng 2022-02-16 ! Compute water flux via tree trunk (i.e., soil-trunk-leaves)
subroutine Plant_water_dynamics_equi(vegn) ! forcing,
  !type(climate_data_type),intent(in):: forcing
  implicit none
  type(vegn_tile_type), target, intent(inout) :: vegn

  !----- local var --------------
  type(cohort_type),pointer :: cc
  real :: psi_ht            ! Gravitational water pressure, MPa
  real :: psi_leaf,psi_stem
  real :: dpsiSR(soil_L) ! pressure difference between soil and root, MPa
  real :: k_stem          ! actual conductance of the whole tree
  real :: dW_L,dW_S  ! water demand of leaves and stems  ! mm/s
  integer :: i, j

  ! Equilibrium plant water potentials
  do j = 1, vegn%n_cohorts
     cc => vegn%cohorts(j)
     associate ( sp => spdata(cc%species) )

     ! Calculate plant tissue water potentials ! Hack
     dW_L = Max(0.0, cc%transp + cc%Wmax_L - cc%W_lf)/step_seconds ! per step -> per second
     dW_S = Max(0.0, cc%Wmax_S - cc%W_sw)/step_seconds ! per step -> per second
     call plant_water_potential_equi(vegn,cc,dW_L,dW_S,psi_leaf,psi_stem)
     cc%psi_stem = psi_stem
     cc%psi_leaf = psi_leaf

     ! Stem-Leaf water flux
     k_stem = cc%Ktrunk * plc_function(cc%psi_stem,sp%psi50_WD,sp%Kexp_WD)
     psi_ht = HT2MPa(cc%height) ! MPa
     cc%Q_leaf = (cc%psi_stem - cc%psi_leaf - psi_ht) * k_stem * step_seconds
     cc%W_lf = cc%W_lf - cc%transp + cc%Q_leaf
     cc%W_sw = cc%W_sw - cc%Q_leaf

     ! Water fluxes from soil layers to stem base (and between soil layers via roots)
     do i=1, soil_L ! Calculate water uptake potential layer by layer
        dpsiSR(i) = Max(0.0, vegn%psi_soil(i) - cc%psi_stem)
        cc%Q_soil(i) = cc%ArootL(i) * vegn%K_soil(i) * dpsiSR(i) * step_seconds
        cc%Q_soil(i) = Max(0.0, Min(cc%Q_soil(i), 0.05 * vegn%freewater(i)*cc%Acrown))
        ! Water uptaken by roots, hourly
        vegn%wcl(i) = Max(vegn%wcl(i) - (cc%Q_soil(i)*cc%nindivs/(thksl(i)*1000.0)),vegn%WILTPT)
        cc%W_sw = cc%W_sw + cc%Q_soil(i)
     enddo

     ! Water supply for the next step photosynthesis
     cc%W_supply = 0.05 * vegn%soilwater * cc%Acrown
     end associate
   enddo

end subroutine Plant_water_dynamics_equi
!====================================
subroutine plant_water_potential_equi(vegn,cc,Q_leaf,Q_stem,psi_leaf,psi_stem)
  !@sum leaf and stem equilibrium water potential
  !@+   Weng, 03/20/2022
  implicit none
  type(vegn_tile_type), intent(in) :: vegn
  type(cohort_type),    intent(in) :: cc
  real,                 intent(in) :: Q_leaf, Q_stem    ! mm/s/tree
  real,                 intent(out):: psi_leaf, psi_stem

  !------local var -----------
  real :: psi_ht          ! Gravitational water pressure, MPa
  real :: k_rs(soil_L)   ! root-soil layer conductance
  real :: sumK,sumPK
  real :: k_stem         ! with water conditions
  integer :: i

  !! Water supply from each soil layer
  associate ( sp => spdata(cc%species) )
    sumK  = 0.0
    sumPK = 0.0
    do i=1, soil_L
      ! RAI(i) = cc%ArootL(i)/cc%Acrown
      ! k_rs(i)= vegn%K_soil(i)*SQRT(RAI(i))/(3.14159*thksl(i))
      k_rs(i)= vegn%K_soil(i)*cc%ArootL(i) ! per tree
      sumK = sumK + k_rs(i)
      sumPK= sumPK+ k_rs(i) * vegn%psi_soil(i)
    enddo
    psi_ht = HT2MPa(cc%height) ! MPa
    k_stem = cc%Ktrunk * plc_function(cc%psi_stem,sp%psi50_WD,sp%Kexp_WD)
    psi_stem = Max(sp%psi0_WD, (sumPK - Q_stem)/sumK)
    psi_leaf = Max(sp%psi0_LF, psi_stem - Q_leaf/k_stem - psi_ht) ! Ktrunk: (mm/s)/(MPa/m)
  end associate
end subroutine plant_water_potential_equi

!========================================================================
subroutine plant_water_dynamics_Xiangtao(vegn)
  !@sum leaf and stem water potential and fluxes
  !@+   Weng, 03/25/2022
  implicit none
  type(vegn_tile_type), target, intent(inout) :: vegn

  !------local var -----------
  type(cohort_type),pointer :: cc
  real :: transp          ! mm/tree/s
  real :: psi_ht          ! Gravitational water pressure, MPa
  real :: k_rs(soil_L)   ! root to each soil layer conductance
  real :: layer_water_supply(soil_L)
  real :: psi_s0   ! Maximum soil layer water potential
  real :: psi_leaf
  real :: psi_stem
  real :: k_stem ! conductance of tree trunk (with modifications of current states)
  real :: ap, bp, exp_term
  real :: weighted_gw_rate  = 0.0 ! soil water flux rate from this plant's view
  real :: weighted_gw_cond  = 0.0 ! soil cond from this plant's view
  real :: wflux_wl  ! Water flux from wood to leaves, kg H2O/tree/step
  real :: wflux_gw  ! Water flux from soil to stems, kg H2O/tree/step
  real :: dpsi
  integer :: i,j

  !  From Xiangtao Xu -------------------------
  !  https://github.com/xiangtaoxu/ED2/blob/master/ED/src/dynamics/plant_hydro.f90
  !  !---------------------------------------------------------------------------!
  !  ! 1.2.3. "Normal case", with positive c_leaf and positive stem_cond.  Check
  !  !        reference X16 for derivation of the equations.
  !  !---------------------------------------------------------------------------!
  !  ap = - stem_cond / c_leaf_d                                           ! [1/s]
  !  bp = ((wood_psi_d - hite_d) * stem_cond - transp_d) / c_leaf_d        ! [m/s]
  !
  !  !----- Project the final leaf psi. -----------------------------------------!
  !  exp_term      = exp(max(ap * dt_d,lnexp_min8))
  !  proj_leaf_psi = max( leaf_psi_lwr_d                                         &
  !                     , ((ap * leaf_psi_d + bp) * exp_term - bp) / ap )
  !  !---------------------------------------------------------------------------!
  !  !----- Calculate the average sapflow rate within the time step [kgH2O/s]. --!
  !  wflux_wl_d = (proj_leaf_psi - leaf_psi_d) * c_leaf_d / dt_d + transp_d
  !    Calculate soil-root water conductance kg H2O/m/s based on reference [K03].
  !---------------------------------------------------------------------------------!
  !gw_cond = soil_cond_d(k) * sqrt(RAI) / (pi18 * dslz8(k))  & ! kg H2O / m3 / s
  !        / nplant_d                                        ! ! conducting area  m2
  !!---------------------------------------------------------------------------------!
  !!      Disable hydraulic redistribution.  Assume roots will shut down if they are
  !! going to lose water to soil.
  !!---------------------------------------------------------------------------------!
  ! if (soil_psi_d(k) <= wood_psi_d) then
  !   gw_cond = 0.d0
  ! end if
  !!---------------------------------------------------------------------------------!
  !!---------------------------------------------------------------------------------!
  !!    Calculate weighted conductance, weighted psi, and water_supply_layer_frac.
  !!---------------------------------------------------------------------------------!
  ! weighted_gw_cond      = weighted_gw_cond + gw_cond                  ! kgH2O/m/s
  ! weighted_soil_psi     = weighted_soil_psi + gw_cond * soil_psi_d(k) ! kgH2O/s
  ! layer_water_supply(k) = gw_cond * (soil_psi_d(k) - wood_psi_d)      ! kgH2O/s
  !!---------------------------------------------------------------------------------!
  !!---------------------------------------------------------------------------------!
  !!     Calculate the average soil water uptake. Check reference X16 for derivation
  !! of the equations.
  !!---------------------------------------------------------------------------------!
  ! ap = - weighted_gw_cond  / c_stem_d  ! ! 1/s
  ! bp = (weighted_soil_psi - wflux_wl_d) / c_stem_d ! m/s
  !!---------------------------------------------------------------------------------!
  !!----- Project the final wood psi, but ensure it will be bounded. ----------------!
  ! exp_term        = exp(max(ap * dt_d,lnexp_min8))
  ! proj_wood_psi   = max( wood_psi_lwr_d                                             &
  !                     , ((ap * wood_psi_d + bp) * exp_term - bp) / ap )
  !!---------------------------------------------------------------------------------!
  !!----- Calculate the average root extraction within the time step [kgH2O/s]. -----!
  ! wflux_gw_d     = (proj_wood_psi - wood_psi_d) * c_stem_d  / dt_d + wflux_wl_d
  !!---------------------------------------------------------------------------------!
  !!---------------------------------------------------------------------------------!
  !!    Now estimate the water uptake from each layer based on layer_water_supply.
  !!---------------------------------------------------------------------------------!
  ! if (sum(layer_water_supply) == 0.d0) then
  !   wflux_gw_layer_d = 0.d0
  ! else
  !   wflux_gw_layer_d = layer_water_supply / sum(layer_water_supply) * wflux_gw_d
  ! end if
  !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~!

  psi_s0 = maxval(vegn%psi_soil(:))
  do j = 1, vegn%n_cohorts
    cc => vegn%cohorts(j)
    associate ( sp => spdata(cc%species) )

    !-------Cohort specific variables-----------
    transp = cc%transp ! /step_seconds
    psi_ht = HT2MPa(cc%height) ! MPa
    k_stem = cc%Ktrunk * plc_function(cc%psi_stem,sp%psi50_WD,sp%Kexp_WD)

    call Plant_water2psi_exp(cc) ! Refine plant water potential based on water content
    cc%H_leaf = sp%CR_Leaf * cc%W_lf  ! Leaf Capacitance
    cc%H_stem = sp%CR_Wood * cc%W_sw  ! Stem capacitance

    !! Soil Water psi and K from plant's perspective
    weighted_gw_cond = 0.0     ! kgH2O/m/s
    weighted_gw_rate = 0.0     ! kgH2O/s
    do i=1, soil_L
       k_rs(i)= vegn%K_soil(i)*cc%ArootL(i) ! per tree
       weighted_gw_cond = weighted_gw_cond + k_rs(i)                  ! kgH2O/m/s
       weighted_gw_rate = weighted_gw_rate + k_rs(i) * vegn%psi_soil(i) ! kgH2O/s
       dpsi = max(0.0, vegn%psi_soil(i)-cc%psi_stem)
       layer_water_supply(i) = k_rs(i) * dpsi * step_seconds  ! kgH2O/step
    enddo

    !------------------ Leaf psi and water flux from stems to leaves --------!
    !  ap = - stem_cond / c_leaf_d                                           ! [1/s]
    !  bp = ((wood_psi_d - hite_d) * stem_cond - transp_d) / c_leaf_d        ! [m/s]
    !  exp_term      = exp(max(ap * dt_d,lnexp_min8))
    !  proj_leaf_psi = max( leaf_psi_lwr_d                                         &
    !                     , ((ap * leaf_psi_d + bp) * exp_term - bp) / ap )
    !  wflux_wl_d = (proj_leaf_psi - leaf_psi_d) * c_leaf_d / dt_d + transp_d
    if(cc%Aleaf > zero_thld)then
      ap = -k_stem/cc%H_leaf
      bp = ((cc%psi_stem - psi_ht)*k_stem - transp/step_seconds)/cc%H_leaf
      exp_term = exp(ap * step_seconds)
      psi_leaf = max(sp%psi0_LF,((ap*cc%psi_leaf+bp)*exp_term - bp)/ap)
      wflux_wl = (psi_leaf - cc%psi_leaf)*cc%H_leaf + transp
    else
      cc%psi_leaf = cc%psi_stem - psi_ht
      psi_leaf    = cc%psi_leaf
      wflux_wl    = 0.0
      cc%W_lf   = 0.0
    endif

    !------------------ Stem psi and water flux from soil to leaves------------------
    ! ap = - weighted_gw_cond  / c_stem_d  ! ! 1/s
    ! bp = (weighted_gw_rate - wflux_wl_d) / c_stem_d ! m/s
    ! exp_term        = exp(max(ap * dt_d,lnexp_min8))
    ! proj_wood_psi   = max( wood_psi_lwr_d                                             &
    !                     , ((ap * wood_psi_d + bp) * exp_term - bp) / ap )
    ! wflux_gw_d     = (proj_wood_psi - wood_psi_d) * c_stem_d  / dt_d + wflux_wl_d
    ap = -weighted_gw_cond / cc%H_stem
    bp = (weighted_gw_rate - wflux_wl/step_seconds) / cc%H_stem
    exp_term = exp(ap * step_seconds)
    psi_stem = max( sp%psi0_WD,((ap * cc%psi_stem + bp) * exp_term - bp) / ap)
    wflux_gw = (psi_stem - cc%psi_stem) * cc%H_stem + wflux_wl ! kg H2O/tree/step

    !------------------ Update plant water and hydraulic status ------------------
    cc%Q_leaf = wflux_wl !* step_seconds
    cc%Q_stem = wflux_gw !* step_seconds
    !cc%W_lf = cc%W_lf - cc%transp + cc%Q_leaf
    !cc%W_sw = cc%W_sw - cc%Q_leaf + cc%Q_stem
    cc%W_lf = cc%W_lf - cc%transp + wflux_wl
    cc%W_sw   = cc%W_sw   + (psi_stem - cc%psi_stem) * cc%H_stem
    cc%psi_leaf = psi_leaf
    cc%psi_stem = psi_stem

    !------------------ Plant water update from soil layers ------------------
    if (sum(layer_water_supply) == 0.0) then
       cc%Q_soil = 0.0
    else
       cc%Q_soil = layer_water_supply/sum(layer_water_supply)*Max(cc%Q_stem,0.0)
    end if

    ! Update soil water in each layer
    do i=1, soil_L
       vegn%wcl(i) = Max(vegn%wcl(i) - (cc%Q_soil(i)*cc%nindivs/(thksl(i)*1000.0)),vegn%WILTPT)
    enddo

    !----------------Next step maximum transpiration---------------
    k_stem = cc%Ktrunk * plc_function(cc%psi_stem,sp%psi50_WD,sp%Kexp_WD)
    cc%W_supply = 0.05 * sum(vegn%freewater(:))*cc%Acrown

    end associate
  enddo

end subroutine plant_water_dynamics_Xiangtao

!===========================================================================
subroutine Plant_water2psi_linear(cc)
  implicit none
  type(cohort_type), intent(inout) :: cc
  !----local vars
  real :: dW_L,dW_S

  associate ( sp => spdata(cc%species) )
    !dW_S =  Max(0.0,MIN(1.0,(cc%Wmax_S - cc%W_sw)/(cc%Wmax_S - cc%Wmin_S)))
    dW_S =  (cc%Wmax_S - cc%W_sw)/(cc%Wmax_S - cc%Wmin_S)
    cc%psi_stem = sp%psi0_WD * dW_S
    if(cc%OrganC(I_LF) > 0.001)then
      dW_L =  Max(0.0,MIN(1.0,(cc%Wmax_L - cc%W_lf)/(cc%Wmax_L - cc%Wmin_L)))
      cc%psi_leaf = sp%psi0_LF * dW_L
    else
      cc%psi_leaf = cc%psi_stem - HT2MPa(cc%height)
    endif
  end associate
end subroutine Plant_water2psi_linear

! ====================================

end module esdvm
