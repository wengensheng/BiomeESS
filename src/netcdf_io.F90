! 07/18/2025
! Ensheng Weng, read netcdf files for BiomeE global run
!     Adapted from NCAR netCDF package.
!     Full documentation of the netCDF Fortran 90 API can be found at:
!     http://www.unidata.ucar.edu/software/netcdf/docs/netcdf-f90

!==============================================================
!==============================================================
module netcdf_io
#ifdef GlobalRun
  use netcdf
  use datatypes
  use model_utils
  implicit none

  private

  public ReadNCfiles, CRU_Interpolation, Write_6hourly
  public read_GridLonLat, read_hourlyIntp, read_6hourlyCRU
  public Release_grid_memory

contains
!===================================================
subroutine ReadNCfiles (cru_path, veg_path, ndp_path,file_exists)
  ! Read in all netcdf files for global run, including:
  ! climate, vegetation, and nitrogen deposition data
  ! Updated 04/04/2026
   use, intrinsic :: ieee_arithmetic
   implicit none
   character(len=*),intent(in) :: cru_path,veg_path,ndp_path
   logical, intent(out) :: file_exists

   !-------- local vars -----------------
   character(len=256) :: fcru, fveg, fndp, fgz
   character(len=256) :: fout, command
   character(len=4)   :: yr_str
   character(len=6)   :: GridStr
   logical :: gz_exists, unzip_ok ! for zipped netcdf files
   integer :: N_yrs,totL,N_vars
   integer :: istat1,istat2
   integer :: i,j,k,m,iLon,iLat
   integer :: nlon_sub, nlat_sub
   integer :: start3(3), count3(3),ndpct3(3) ! for climate and Ndpst
   integer :: start2(2), count2(2)
   real, allocatable :: GridMask(:,:)  ! Nlon, Nlat
   real, allocatable :: dataarray(:,:,:), timearray(:)
   real, allocatable :: VegCover(:,:,:),  Vegetated(:,:)
   real, allocatable :: NdpData(:,:,:),   TotalNdp(:,:) ! N deposition

   ! For Hurtt's farmland data
   integer :: crpct3(3)
   real, allocatable :: CropData(:,:,:),  TotCrops(:,:,:)

   ! Read in a vegetation map
   allocate(GridMask(LowerLon:UpperLon, LowerLat:UpperLat))

   ! Sub-domain sizes and hyperslab indices for netCDF reads
   nlon_sub = UpperLon - LowerLon + 1
   nlat_sub = UpperLat - LowerLat + 1
   start2 = [LowerLon, LowerLat]
   count2 = [nlon_sub, nlat_sub]
   start3 = [LowerLon, LowerLat, 1]
   count3 = [nlon_sub, nlat_sub, Ntime] ! CRUJRE climate data
   ndpct3 = [nlon_sub, nlat_sub, 12]    ! 12 months of N deposition (kgN m-2 s-1)

   ! Allocate (sub-domain) temporary arrays for netCDF reading
   allocate(dataarray(LowerLon:UpperLon, LowerLat:UpperLat, Ntime))
   allocate(timearray(Ntime))
   allocate(Vegetated(LowerLon:UpperLon, LowerLat:UpperLat))
   allocate(VegCover(LowerLon:UpperLon, LowerLat:UpperLat, N_Vegs))
   allocate(NdpData(LowerLon:UpperLon, LowerLat:UpperLat, 12)) ! kgN m-2 s-1
   allocate(TotalNdp(LowerLon:UpperLon, LowerLat:UpperLat))    ! kgN m-2 yr-1

   ! Read in vegetation data (vegtated grids and vegetation components)
   fveg  = trim(veg_path)//trim(veg_file)
   inquire(file=trim(fveg), exist=file_exists)
   if(.not. file_exists)then
      write(*,*)trim(fveg), ' file does not exist.'
      return
   endif
   call nc_read_2D(fveg, trim(Vegstr), Vegetated, start2, count2)
   do i=1, N_Vegs
     call nc_read_2D(fveg, trim(VegID(i)), VegCover(:,:,i), start2, count2)
   enddo
   write(*,*)'Successfully Read ',trim(fveg)

#ifdef WIEMIP_setting
   ! For Hurtt's farmland data
   crpct3 = [nlon_sub, nlat_sub, FM_Yrs]
   allocate(CropData(LowerLon:UpperLon, LowerLat:UpperLat, FM_Yrs))
   allocate(TotCrops(LowerLon:UpperLon, LowerLat:UpperLat, FM_Yrs))

   ! Read in farmland fractions from Hurtt's data
   fveg  = trim(veg_path)//trim(LUC_file)
   inquire(file=trim(fveg), exist=file_exists)
   if(.not. file_exists)then
      write(*,*)trim(fveg), ' file does not exist.'
      return
   endif
   TotCrops = 0.0
   do i = 1, N_crop
     call nc_read_3D(fveg, trim(CropID(i)), CropData, start3, crpct3)
     !write(*,*) 'file = ', trim(fveg)
     !write(*,*) 'var  = ', trim(CropID(i))
     !write(*,*) 'valid count = ', count(.not. ieee_is_nan(CropData))
     where (ieee_is_nan(CropData)) CropData = 0.0
     TotCrops = TotCrops + CropData
   enddo
   write(*,*) 'Grids with farmland > 0.01 = ', count(TotCrops(:,:,LC_year0) > 0.01)
   write(*,*)'Successfully Read ',trim(fveg)

   ! Read in N deposition and calculate yearly N deposition rate (kgN/m2/yr)
   TotalNdp = 0.0
   do i=1, 4 ! Files for 4 types of N deposition
     fndp = trim(Ndp_path)//trim(NdpID(i))//'_185001-185012.nc'
     inquire(file=trim(fndp), exist=file_exists)
     if(.not. file_exists)then
        write(*,*)trim(fndp), ' file does not exist.'
        return
     endif
     call nc_read_3D(fndp, trim(NdpID(i)), NdpData, start3, ndpct3)
     TotalNdp = TotalNdp + SUM(NdpData, DIM=3)
     write(*,*)'Successfully Read ',trim(fndp)
   enddo
   TotalNdp = TotalNdp * (3600.*24.*365.) /12.
#else
   TotalNdp = N_input ! from an assumed N input for all grids in all years
#endif
    ! -------------- Select land grids for model run ------------------!
    write(yr_str, '(I4)') yr_start
    !fcru = trim(cru_path)//trim(ncfields(1))//'/'//trim(ncversion)//trim(ncfields(1))//'.'//trim(yr_str)//'.365d.noc.nc'
    fcru = trim(cru_path)//'crujra3/'//trim(ncversion)//trim(ncfields(1))//'.'//trim(yr_str)//'.365d.noc.nc'
    fgz  = trim(fcru)//'.gz'

    ! If fcru exists, use fcru. Otherwise unzip fgz
    call unzip_gzip_file(trim(fgz), ok=unzip_ok)
    if (.not. unzip_ok) then
      file_exists = .false.
      if (allocated(forcingData)) deallocate(forcingData)
      write (*, '("ReadNCfiles: unzip failed for ", a)') trim(fcru)//'.gz'
      return
    endif

    call nc_read_3D(fcru, trim(ncfields(1)), dataarray, start3, count3)

    ! Remove fcru if fgz exists
    inquire(file=trim(fgz), exist=gz_exists)
    if(gz_exists)then
       command = 'rm '//trim(fcru) ! Remove unziped file
       call execute_command_line(command)
    endif

    ! Tag the vegetated grids for model run
    GridMask(:,:) = 0
    m = 0
    do iLon = LowerLon, UpperLon, StepLatLon
      do iLat = LowerLat, UpperLat, StepLatLon
        if(dataarray(ilon,ilat,1) < 9999.0 .and. Vegetated(ilon,ilat)> 5.)then
          GridMask(ilon,ilat) = 1  ! Select the grids for model run
          m = m + 1
        endif
      enddo
    enddo
    N_VegGrids = m
    N_vars   = size(ncfields)
    N_yrs    = yr_end - yr_start + 1
    totL     = N_yrs * Ntime
    grid_No1 = 1
    grid_No2 = N_VegGrids ! ! Run all the grids in GridLonLat
    write(*,*)'LowerLon,UpperLon,LowerLat,UpperLat', LowerLon, UpperLon,LowerLat,UpperLat
    write(*,*)'Valid grids: grid_No1, grid_No2', grid_No1, grid_No2
    if(grid_No1 > grid_No2)then
      write(*,*)'No legible grids', N_VegGrids
      stop
    endif

    ! Allocate data arrays
    !allocate(CRUData(totL, 4, LowerLon:UpperLon, LowerLat:UpperLat))
    allocate(CRUtime(totL))
    allocate(ClimData(totL, N_vars, N_VegGrids))
    allocate(LandGrid(N_VegGrids))
    allocate(GridLonLat(N_VegGrids))
    allocate(GridVegT(N_Vegs,N_VegGrids))
    write(*,*)'Grid arrays allocated.'

    ! Set GridLonLat array and Sort grid lon-lat and climate data
    m = 0
    do iLon = LowerLon, UpperLon
      do iLat = LowerLat, UpperLat
        if(GridMask(ilon,ilat) > 0) then
          m = m + 1
          GridLonLat(m) = iLon * 1000 + iLat
          GridVegT(:,m) = VegCover(iLon,iLat,:)
          LandGrid(m)%iLon = iLon
          LandGrid(m)%iLat = iLat
          LandGrid(m)%N_input = TotalNdp(iLon,iLat)
          LandGrid(m)%VegCover => GridVegT(:,m) ! VegCover(iLon,iLat,:)
          LandGrid(m)%climate  => ClimData(:,:,m)
        endif
      enddo
    enddo
  
    ! Write GridLonLat and forcing file names to a file
    if(WriteForcing)then
      fout = trim(output_path)//trim(GridListFile) ! Grid ID, VegCover, and N_input
      open(NEWUNIT=Grids_UN1,file=trim(fout),ACTION='write', IOSTAT=istat1)
      !do m=1, N_VegGrids
      !  write(Grids_UN1, '(I8,11(",",E9.4))')GridLonLat(m),(GridVegT(i,m),i=1,N_vegs),LandGrid(m)%N_input
      !enddo
    endif

#ifdef WIEMIP_setting
    allocate(GridFarm(FM_Yrs,N_VegGrids))
    m = 0
    do iLon = LowerLon, UpperLon
      do iLat = LowerLat, UpperLat
        if(GridMask(ilon,ilat) > 0) then
          m = m + 1
          GridFarm(:,m)    = TotCrops(iLon,iLat,:)
          LandGrid(m)%Farm => GridFarm(:,m)
        endif
      enddo
    enddo
    ! Write farmland ratios of each grid
    if(WriteForcing)then
      fout = trim(output_path)//'GridFarmRatio.csv' ! Data file name
      open(NEWUNIT=Grids_UN2,file=trim(fout),ACTION='write', IOSTAT=istat2)
      !do m=1, N_VegGrids
      !  write(Grids_UN2, '(I8, 1176(",",f12.4))')GridLonLat(m),(GridFarm(i,m),i=1,FM_Yrs)
      !enddo
    endif
    ! Release memory of CropData and TotCrops
    deallocate(CropData)
    deallocate(TotCrops)
#endif

    ! ----------------- Read in all climate data ----------------------!
    do j= 1, N_vars ! 7 ('tmp','pre','dswrf'/'tswrf','spfh','pres','ugrd','vgrd')
      do i =1, N_yrs
        write(yr_str, '(I4)') yr_start + i - 1
        if(index(ncfields(j),'tswrf') > 0)then
          fcru = trim(cru_path)//'Radiation/Processed/'//trim(ncfields(j))//'_v15_'//trim(yr_str)//'.nc'
        else
          !fcru = trim(cru_path)//trim(ncfields(j))//'/'//trim(ncversion)//trim(ncfields(j))//'.'//trim(yr_str)//'.365d.noc.nc'
          fcru = trim(cru_path)//'crujra3/'//trim(ncversion)//trim(ncfields(j))//'.'//trim(yr_str)//'.365d.noc.nc'
        endif
        fgz  = trim(fcru)//'.gz'

        ! If the climate file is gzipped, unzip it and returen unzip_ok. 
        ! Otherwise, return unzip_ok (file exists)
        call unzip_gzip_file(trim(fgz), ok=unzip_ok)
        if (.not. unzip_ok) then
          file_exists = .false.
          if (allocated(forcingData)) deallocate(forcingData)
          write (*, '("read_hourlyIntp: unzip failed for ", a)') trim(fgz)
          return
        endif

        write(*,*)'Reading: ', trim(fcru)
        call nc_read_3D(fcru, trim(ncfields(j)), dataarray, start3, count3)
        m = 0
        do iLon = LowerLon, UpperLon
          do iLat = LowerLat, UpperLat
            !CRUData((i-1)*Ntime+1:i*Ntime,j,iLon,iLat) = dataarray(iLon,iLat,:)
            if(GridMask(iLon,iLat) > 0)then
              m = m + 1
              ClimData((i-1)*Ntime+1:i*Ntime,j,m) = dataarray(iLon,iLat,:)
            endif
          enddo
        enddo

        ! Read in the time array of the first variable
        if(j == 1)then
          call nc_read_1D(fcru, 'time', timearray)
          CRUtime((i-1)*Ntime+1: i*Ntime) = timearray
        endif

        ! Remove unzipped file if fgz exists
        inquire(file=trim(fgz), exist=gz_exists)
        if(gz_exists)then
           command = 'rm '//trim(fcru) ! Remove unziped file
           call execute_command_line(command)
        endif
      enddo ! N_yrs
    enddo   ! All variables

    ! ---- Release temporary allocatable arrays ----
    if(allocated(GridMask))  deallocate(GridMask)
    if(allocated(dataarray)) deallocate(dataarray)
    if(allocated(timearray)) deallocate(timearray)
    if(allocated(Vegetated)) deallocate(Vegetated)
    if(allocated(VegCover))  deallocate(VegCover)
    if(allocated(NdpData))   deallocate(NdpData)
    if(allocated(TotalNdp))  deallocate(TotalNdp)

end subroutine ReadNCfiles

!=============================================================================
subroutine Write_6hourly(LandGrid)
  ! Write the 6-hourly CRU data of one grid without interpolation or any time shift
  ! (neither the local-time nor the Southern Hemisphere shift; BiomeE applies them
  ! when it interpolates). The columns are the values stored in ClimData: tmp (K), pre (mm per 6 hours), tswrf (J m-2
  ! per 6 hours), spfh, pres (Pa), ugrd, vgrd (m s-1), and N input (kgN m-2 yr-1).
  implicit none
  type(grid_initial_type), intent(in) :: LandGrid
  real, pointer     :: GridData(:,:)
  character(len=256):: command, fout
  character(len=6)  :: GridStr
  integer :: forcing_unit, iostat, i, Nlines

  GridData => LandGrid%climate
  Nlines = SIZE(CRUtime)

  write(GridStr, GridIDFMT) GridID
  fout = trim(output_path)//trim(ncversion)//trim(GridStr)//'_forcing6h.csv'
  open(NEWUNIT=forcing_unit,file=trim(fout))
  write(forcing_unit,*)'Tair,RAIN,SWdown6h,SPFH,PRESSURE,WINDU,WINDV,Ndpst'
  do i=1,Nlines
    write(forcing_unit,'(8(E15.8,","))') GridData(i,1:7), LandGrid%N_input
  enddo
  close(forcing_unit)
  command = 'gzip -f ' // trim(fout)
  call execute_command_line(command, exitstat=iostat)

  write(Grids_UN1,'(I8,11(",",E9.4))') &
        GridID,(LandGrid%VegCover(i),i=1,N_vegs),LandGrid%N_input
end subroutine Write_6hourly

!=============================================================================
subroutine CRU_Interpolation(LandGrid,forcingData)
  implicit none
  type(grid_initial_type), intent(in) :: LandGrid
  type(climate_data_type), allocatable, intent(out) :: forcingData(:) ! output

  !---------- local variables ------------------
  type(climate_data_type), allocatable :: climateData(:)
  character(len=256):: command, fout   ! For testing output
  character(len=6)  :: GridStr  ! Used in output file name
  real, pointer     :: GridData(:,:)
  real, allocatable :: fdSW(:)
  real, allocatable :: timecols(:,:)
  real, allocatable :: hourly_data(:,:)
  real, allocatable :: cosz_doy(:,:)      ! cos(zenith) for each day of the year and time step of the day
  real    :: SWmax_doy(365)               ! Daily maximum SW (J m-2) for each day of the year
  real    :: Lati, Longi
  real    :: steps_in_6H ! Temporary variable, steps interpolated
  real    :: td,cosz,solarelev,solarzen,r_light
  real    :: WindS1, WindS2, SWdaily, SWmax
  real    :: tmLocal ! Local time, may be negative values as the previous day 
  real    :: tmp1(23,10), tmp2(SHshift,10)  ! Shift hourly data
  integer :: forcing_unit ! for interpolated grid forcing file writting
  integer :: year0, year1 ! Start and end year
  integer :: yr,doy,iday,ihour,iyr
  integer :: ndays,nyear,totalL,Nsteps
  integer :: iostat,m,i,j,k
  integer :: totyr, totDays, Nlines

  ! Assigne LandGrid climate data to local variables
  GridData => LandGrid%climate

  ! Latitude and Longitude of this grid, (started from -179.75 and -89.75)
  Longi = Lon0 + (LandGrid%iLon - 0.5) * Wlon
  Lati  = Lat0 + (LandGrid%iLat - 0.5) * Wlat

  ! Data lines
  Nlines = SIZE(CRUtime)
  steps_per_hour= TargetSteps_per_hour
  steps_per_day = steps_per_hour * 24
  totalL = Nlines * Hours_NCstep * steps_per_hour ! for hourly data
  totyr = totalL/hours_per_year
  totDays = totyr * 365
  year0 = int(CRUtime(1)/365) + 1901 ! Started from 1901/1/1
  year1 = year0 + totyr - 1

  ! Allocate allocatable variables
  allocate(fdSW(Nlines))
  allocate(timecols(Nlines,3)) ! year, doy, hour
  allocate(hourly_data(totalL,10)) ! Interpolated data (hourly)
  allocate(climateData(totalL))
  timecols(:,:) = 0
  do m=1, Nlines
    tmLocal       = MODULO(CRUtime(m)*24.0,24.0) + int(Longi/15.0) ! Local time
    timecols(m,3) = MODULO(tmLocal, 24.0)          ! Hour, in the range of 0~23
    timecols(m,2) = MODULO(int(CRUtime(m)),365) + 1.0 ! Day of the year, 1~365
    timecols(m,1) = int(CRUtime(m)/365.0) + 1901   ! Year, CRUtime is days since 1901-01-01
  enddo

  ! Daily maximum SW and cos(zenith) depend only on the latitude and the day of the year,
  ! so calculate them once for the 365 days (not for every day of every year)
  allocate(cosz_doy(365,steps_per_day))
  do k = 1, 365
    SWmax_doy(k) = 0.0
    do j=1,96 ! a day with 15 minutes interval
      td = real(k) + (j-1)/96.0
      call calc_solarzen(td,Lati,cosz,solarelev,solarzen)
      SWmax_doy(k) = SWmax_doy(k) + cosz * solarC * seconds_per_day/96.0
    enddo
    do j=1,steps_per_day
      td = real(k) + (24.0 * (j - 1)/steps_per_day)/24.0
      call calc_solarzen(td,Lati,cosz_doy(k,j),solarelev,solarzen)
    enddo
  enddo

  ! Calculate fdSW
  Nsteps = 24/Hours_NCstep ! netCDF Data daily steps, 4 for CRU
  do i = 1, totDays
    ! Actual daily radiation
    SWdaily = sum(GridData((i-1)*Nsteps+1 : i*Nsteps, 3))
    ! Daily max SW (SWmax) of this day of the year
    SWmax = SWmax_doy(nint(timecols((i-1)*Nsteps+1,2))) ! Corrected by Paul, 09/08/2026
    ! Fraction of solar radiation
    fdSW((i-1)*Nsteps+1 : i*Nsteps) = Max(0.0,Min(1.0,SWdaily/(SWmax+0.0001))) ! *0.8 ! too high!
  enddo

  ! ------------- Data interpolation ------------------
  ! Linear interpolation (and update radiation and PAR later)
  steps_in_6H = Hours_NCstep * steps_per_hour
  m = 0
  do i = 1, Nlines -1
    do j=0, int(steps_in_6H-1.0)
      m=m+1
      hourly_data(m,4) = GridData(i,1) + (GridData(i+1,1)-GridData(i,1))*j/steps_in_6H ! Tmp, K
      hourly_data(m,5) = GridData(i,2)/(6.0 * 3600.0)                  ! Precipitation, mm/second
      hourly_data(m,7) = GridData(i,4) + (GridData(i+1,4)-GridData(i,4))*j/steps_in_6H ! spfh
      hourly_data(m,10)= fdSW(i) + (fdSW(i+1)-fdSW(i))*j/steps_in_6H          ! fraction of Shortwave radiation
      WindS1 = SQRT(GridData(i,  6)**2 + GridData(i,  7)**2)
      WindS2 = SQRT(GridData(i+1,6)**2 + GridData(i+1,7)**2)
      hourly_data(m,8) = GridData(i,5) + (GridData(i+1,5)-GridData(i,5))*j/steps_in_6H ! air presssure, Pa
      hourly_data(m,9) = WindS1 + (WindS2 - WindS1)*j/steps_in_6H
    enddo
  enddo
  ! Last 6 hours' data
  do j=0, int(steps_in_6H-1.0)
    hourly_data(totalL-j,4) = GridData(Nlines,1) + (GridData(1,1)-GridData(Nlines,1))*j/steps_in_6H ! Tmp, K
    hourly_data(totalL-j,5) = GridData(Nlines,2)/(6.0 * 3600.0)                    ! Precipitation, mm/second
    hourly_data(totalL-j,7) = GridData(Nlines,4) + (GridData(1,4)-GridData(Nlines,4))*j/steps_in_6H ! spfh
    hourly_data(totalL-j,10)= fdSW(Nlines) + (fdSW(1)-fdSW(Nlines))*j/steps_in_6H
    WindS1 = SQRT(GridData(Nlines,6)**2 + GridData(Nlines,7)**2)
    WindS2 = SQRT(GridData(1,     6)**2 + GridData(1,     7)**2)
    hourly_data(totalL-j,8) = GridData(Nlines,5) + (GridData(1,5)-GridData(Nlines,5))*j/steps_in_6H ! air presssure, Pa
    hourly_data(totalL-j,9) = WindS1 + (WindS2 - WindS1)*j/steps_in_6H
  enddo

  ! Shift data to fit a whole day
  m = int(timecols(1,3))
  if(m >= 1) then ! Move down
    tmp1(1:m,:) = hourly_data(totalL-m+1:totalL,:)
    hourly_data(m+1:totalL,:) = hourly_data(1:totalL-m,:)
    hourly_data(1:m,:) = tmp1(1:m,:)
  endif

  ! Add time columns
  m=0
  do iyr = year0, year1
    do iday=1, 365
      do ihour = 1, steps_per_day ! 24
        m =  m + 1
        hourly_data(m,1) = iyr
        hourly_data(m,2) = iday
        hourly_data(m,3) = 24.0 * (ihour - 1)/steps_per_day
      enddo
    enddo
  enddo

  ! Update radiation according to solar constant, zenith angle and SW fraction
  do i=1,totalL
    j = nint(hourly_data(i,3) * steps_per_day / 24.0) + 1 ! time step of the day
    hourly_data(i,6) = solarC * cosz_doy(nint(hourly_data(i,2)),j) * hourly_data(i,10)      ! W/m2
  enddo

  ! Shift up 182 days for Southern Hemisphere, Weng 2025-09-22
  if(ShiftSHdata .and. Lati < 0.0) then
    tmp2(1:SHshift,4:10) = hourly_data(1:SHshift,4:10)
    hourly_data(1:totalL-SHshift,4:10) = hourly_data(SHshift+1:totalL,4:10)
    hourly_data(totalL-SHshift+1:totalL,4:10) = tmp2(1:SHshift,4:10)
  endif

  ! -------------- Put the data into forcing -------------------
  do i=1,totalL
     !'tmp','pre','dswrf','spfh','pres','windU'
     climateData(i)%year  = int(hourly_data(i,1))     ! Year
     climateData(i)%doy   = int(hourly_data(i,2))     ! day of the year
     climateData(i)%hod   = hourly_data(i,3)          ! hour of the day
     climateData(i)%Tair  = hourly_data(i,4)          ! air temperature, K
     climateData(i)%Tsoil = (climateData(i)%Tair - 273.16) * 0.8 + 273.16 ! soil temperature, C
     climateData(i)%rain  = hourly_data(i,5)          ! kgH2O m-2 second-1
     climateData(i)%radiation = hourly_data(i,6)      ! W/m2
     climateData(i)%PAR       = hourly_data(i,6) * 2.0 ! umol/m2/s
     climateData(i)%RH    = Max(0.01, min(0.99, hourly_data(i,7) / mol_h2o * mol_air * &
                            hourly_data(i,8) / esat(hourly_data(i,4) - 273.16))) ! relative humidity (0.xx)
     climateData(i)%P_air = hourly_data(i,8)          ! pa
     climateData(i)%windU = hourly_data(i,9)          ! wind velocity (m s-1)
     climateData(i)%CO2   = CO2_Hist(Min(CO2Yrs,Max(1,climateData(i)%year-1700+1))) ! CO2_c   ! ppm
     climateData(i)%eCO2  = climateData(i)%CO2 + 200.       ! ppm
     climateData(i)%soilwater = 0.8    ! soil moisture, vol/vol
     climateData(i)%N_input = LandGrid%N_input
  enddo
  call move_alloc(climateData, forcingData)
  datalines = totalL
  data_days = totyr * 365
  data_yrs   = totyr
  dt_fast_yr= 1.0/(365.0 * 24.0 * steps_per_hour)
  step_hour = 1.0/steps_per_hour
  step_seconds  = 3600.0 * step_hour

  ! Write out a sample file
  if(WriteForcing)then
    write(GridStr, GridIDFMT) GridID

    ! Write interpolated data
    fout = trim(output_path)//trim(ncversion)//trim(GridStr)//'_forcing.csv' ! Data file name
    open(NEWUNIT=forcing_unit,file=trim(fout))
    write(forcing_unit,*)'Swdown,Tair,RH,RAIN,WIND,PRESSURE,Ndpst'
    do i=1,totalL
        write(forcing_unit,'(7(E15.8,","))') &
          forcingData(i)%radiation,forcingData(i)%Tair,forcingData(i)%RH,  &
          forcingData(i)%rain,forcingData(i)%windU,forcingData(i)%P_air,   &
          forcingData(i)%N_input
    enddo
    close(forcing_unit)
    command = 'gzip -f ' // trim(fout)
    call execute_command_line(command, exitstat=iostat)

    ! ------- Write Grid list files -------
    ! Write GridID, VegCover, and N_input for each grid
    write(Grids_UN1,'(I8,11(",",E9.4))') &
          GridID,(LandGrid%VegCover(i),i=1,N_vegs),LandGrid%N_input
#ifdef WIEMIP_setting
    write(Grids_UN2,'(I8,1176(",",E9.4))')GridID,(LandGrid%Farm(i),i=1,FM_Yrs)
#endif
  endif

  !Release memory
  deallocate(hourly_data, fdSW, timecols, cosz_doy)
end subroutine CRU_Interpolation

!==============================================
subroutine Release_grid_memory()
  if(WriteForcing) close(Grids_UN1)
#ifdef WIEMIP_setting
  if(WriteForcing) close(Grids_UN2)
#endif
  if(allocated(GridLonLat)) deallocate(GridLonLat)
  if(allocated(GridVegT))   deallocate(GridVegT)
  if(allocated(GridFarm))   deallocate(GridFarm)
#ifdef Use_6hourlyData
  if(allocated(CRUtime))  deallocate(CRUtime)
  if(allocated(ClimData)) deallocate(ClimData)
  if(allocated(LandGrid)) deallocate(LandGrid)
#endif
#ifndef Use_GridCellData
  !deallocate(CRUData)
  if(allocated(CRUtime))  deallocate(CRUtime)
  if(allocated(ClimData)) deallocate(ClimData)
  deallocate(LandGrid)
#endif
end subroutine Release_grid_memory

!=============================================================================
! Read the interpolated data file list
subroutine read_GridLonLat(fpath,file_exists)
  implicit none
  character(len=*),intent(in) :: fpath ! The path to GridListFile and FarmListFile
  logical, intent(inout) :: file_exists

  ! ------- Local vars ---------------
  integer, parameter :: maxGrids = Nlon*Nlat/3 ! Land grids
  real    :: GridVF(N_Vegs, maxGrids),tmpVF(N_Vegs, maxGrids) ! Veg cover for all grids
#ifdef WIEMIP_setting
  real    :: GFM(FM_Yrs, maxGrids),tmpFM(FM_Yrs, maxGrids)
#endif
  integer :: GridNo(maxGrids),tmpNo(maxGrids) ! maximum grids, 720*360
  integer :: GridCode, istat1, istat2
  integer :: i,j,k,m,n
  integer :: TotalFiles ! Each file represents a grid
  character(len=300) :: GridFile,FarmFile

  GridFile=trim(fpath)//trim(GridListFile)
  INQUIRE (file=trim(GridFile), EXIST=file_exists)
  if (.not. file_exists) then
    write (*, '("read_GridLonLat: ", a, " does not exist")') trim(GridFile)
    return
  endif
  open(11,file=GridFile,status='old',ACTION='read',IOSTAT=istat1)

#ifdef WIEMIP_setting
  FarmFile=trim(fpath)//trim(FarmListFile) !'GridFarmRatio.csv'
  INQUIRE (file=trim(FarmFile), EXIST=file_exists)
  if (.not. file_exists) then
    write (*, '("read_GridLonLat: ", a, " does not exist")') trim(FarmFile)
    return
  endif
  open(12,file=Farmfile,status='old',ACTION='read',IOSTAT=istat2)
#endif

  m = 0
  do
    read(11,*,IOSTAT=istat1) GridNo(m+1), (tmpVF(i,m+1),i=1,N_Vegs)
    if(istat1<0 ) exit
#ifdef WIEMIP_setting
    read(12,*,IOSTAT=istat2) GridCode, (tmpFM(i,m+1),i=1,FM_Yrs)
    if(istat2 < 0 .or. GridNo(m+1) /= GridCode) exit
#endif
    ! Next grid
    m = m + 1
  enddo
  write(*,*)'Total grids in the list file:',m

  ! Update GridNo and m with StepLatLon
  if(StepLatLon > 1 .or. UpperLon < 720)then ! Regional or partial run
    TotalFiles = m
    tmpNo = GridNo
    m = 0
    n = 1
    do i = LowerLon, UpperLon, StepLatLon
      do j = LowerLat, UpperLat, StepLatLon
        k = i*1000 + j
        if (k > tmpNo(n)) then
          do while(k > tmpNo(n) .and. n < TotalFiles)
            n = n + 1
          enddo
        elseif (k < tmpNo(n)) then
          cycle
        endif
        if (k == tmpNo(n))then
            m = m + 1
            GridNo(m) = tmpNo(n)
            GridVF(:,m) = tmpVF(:,n)
#ifdef WIEMIP_setting
            GFM(:,m) = tmpFM(:,n)
#endif
            n = n + 1
        endif
        if(n > TotalFiles)exit ! Exit LowerLat-UpperLat loop
      enddo
      if(n > TotalFiles)exit   ! Exit LowerLon-UpperLon loop
    enddo
  endif

  ! Update N_VegGrids and GridLonLat
  N_VegGrids = m
  grid_No1 = min(grid_No1,N_VegGrids)
  grid_No2 = min(grid_No2,N_VegGrids)

  ! Global variables
  allocate(GridLonLat(N_VegGrids))
  allocate(GridVegT(N_Vegs,N_VegGrids))
  GridLonLat(:)   = GridNo(1:N_VegGrids)
  GridVegT(:,:) = GridVF(:,1:N_VegGrids)
  close(11)

#ifdef WIEMIP_setting
  allocate(GridFarm(FM_Yrs,N_VegGrids))
  GridFarm(:,:)   = GFM(:,1:N_VegGrids)
  close(12)
#endif

  write(*,*)"StepLatLon:", StepLatLon
  write(*,*)'Selected grids:',N_VegGrids
  write(*,*)"LowerLon, UpperLon, LowerLat, UpperLat:", LowerLon, UpperLon, LowerLat, UpperLat
  write(*,*)"In read_GridLonLat, N_VegGrids, grid_No1, grid_No2:", N_VegGrids, grid_No1, grid_No2
end subroutine read_GridLonLat

!=============================================================================
! Read the 6-hourly forcing file of one grid (written by CRU_Interp.F90 with
! Interpolate=F) into LandGrid(1), so that CRU_Interpolation(LandGrid(1),forcingData)
! can then do the interpolation, local-time and Southern Hemisphere shifts.
! Use with -DUse_GridCellData -DUse_6hourlyData; m is the grid's index in GridVegT.
subroutine read_6hourlyCRU(fpath,fprefix,GridID,m,year0,year1,file_exists)
  character(len=*),intent(in) :: fpath,fprefix
  integer, intent(in) :: GridID, m, year0, year1
  logical, intent(out) :: file_exists

  !------------local var -------------------
  character(len=250) :: command, climfile
  character(len=6)   :: GridStr
  character(len=160) :: commts
  real    :: temp(8)
  integer :: istat2, u, exitstat
  integer :: i, n, totL, N_yrs
  logical :: unzip_ok

  write(GridStr,GridIDFMT) GridID
  climfile = trim(fpath)//trim(fprefix)//trim(GridStr)//'_forcing6h.csv'

  inquire(file=trim(climfile)//'.gz', exist=file_exists)
  if (.not. file_exists) then
    write (*, '("read_6hourlyCRU: ", a, " does not exist")') trim(climfile)//'.gz'
    return
  endif
  call unzip_gzip_file(trim(climfile)//'.gz', ok=unzip_ok)
  if (.not. unzip_ok) then
    file_exists = .false.
    write (*, '("read_6hourlyCRU: unzip failed for ", a)') trim(climfile)//'.gz'
    return
  endif

  N_yrs = year1 - year0 + 1
  totL  = N_yrs * Ntime

  ! Set up LandGrid(1) and the work arrays (allocated once, reused for each grid)
  if(.not. allocated(LandGrid)) allocate(LandGrid(1))
  if(allocated(ClimData))then
    if(size(ClimData,1) /= totL) deallocate(ClimData)
  endif
  if(.not. allocated(ClimData)) allocate(ClimData(totL, size(ncfields), 1))
  if(allocated(CRUtime))then
    if(size(CRUtime) /= totL) deallocate(CRUtime)
  endif
  if(.not. allocated(CRUtime)) allocate(CRUtime(totL))

  open(newunit=u, file=climfile, status='old', action='read', iostat=istat2)
  if (istat2 /= 0) then
    file_exists = .false.
    write (*, '("read_6hourlyCRU: cannot open ", a, ", iostat=", I0)') trim(climfile), istat2
    return
  endif
  read(u,'(a160)', iostat=istat2) commts ! Header line

  n = 0
  do while (n < totL .and. istat2 == 0)
    read(u,*, iostat=istat2) temp
    if (istat2 == 0) then
      n = n + 1
      ClimData(n,:,1) = temp(1:size(ncfields))
    endif
  enddo
  close(u)

  command = 'rm ' // trim(climfile) ! Remove unzipped CSV; keep .gz
  call execute_command_line(command, exitstat=exitstat)

  if (n /= totL) then
    write (*, '("In read_6hourlyCRU, File ",a," is shorter than needed: lines: ",I12)') trim(climfile), n
    file_exists = .false.
    return
  endif

  ! CRU time: days since 1901-01-01, 365-day calendar, 4 steps per day starting at 00:00
  do i = 1, totL
    CRUtime(i) = (year0 - 1901) * 365.0 + (i - 1) * 0.25
  enddo

  LandGrid(1)%iLon = GridID / 1000
  LandGrid(1)%iLat = mod(GridID, 1000)
#ifdef WIEMIP_setting
  LandGrid(1)%N_input = temp(8) ! last line's N input, kgN m-2 yr-1
#else
  LandGrid(1)%N_input = N_input
#endif
  LandGrid(1)%VegCover => GridVegT(:,m)
  LandGrid(1)%climate  => ClimData(:,:,1)
  write(*,*)"forcing from 6-hourly data: steps, years", totL, N_yrs
end subroutine read_6hourlyCRU

!=============================================================================
subroutine read_hourlyIntp(fpath,fprefix,GridID,year0,year1,forcingData,file_exists)
  character(len=*),intent(in) :: fpath,fprefix
  integer, intent(in) :: GridID, year0, year1
  type(climate_data_type), allocatable, intent(out) :: forcingData(:)
  logical, intent(out) :: file_exists

  !------------local var -------------------
  type(climate_data_type), allocatable :: climateData(:)
  character(len=250) :: command, climfile, fname
  character(len=6)  :: commts, GridStr
#ifdef WIEMIP_setting
  integer, parameter :: niterms = 7 !6 ! 7 columns (including N_input)
#else
  integer, parameter :: niterms = 6 ! No column of N deposition
#endif

  real,allocatable :: timecols(:,:), input_data(:,:)
  real    :: temp(niterms)
  integer :: istat2
  integer :: m,n,i,iyr,iday,ihour
  integer :: u, exitstat
  logical :: unzip_ok

  ! Find out the data file
  write(GridStr,GridIDFMT) GridID
  fname    = trim(fprefix)//trim(GridStr)//'_forcing.csv'
  climfile = trim(fpath)//trim(fname)

  ! Check gz exists
  inquire(file=trim(climfile)//'.gz', exist=file_exists)
  if (.not. file_exists) then
    if (allocated(forcingData)) deallocate(forcingData)
    write (*, '("read_hourlyIntp: ", a, " does not exist")') trim(climfile)//'.gz'
    return
  endif

  ! Unzip (keep original .gz) with explicit status
  call unzip_gzip_file(trim(climfile)//'.gz', ok=unzip_ok)
  if (.not. unzip_ok) then
    file_exists = .false.
    if (allocated(forcingData)) deallocate(forcingData)
    write (*, '("read_hourlyIntp: unzip failed for ", a)') trim(climfile)//'.gz'
    return
  endif

  ! Total days and lines
  steps_per_day = 24 ! Make sure to be consistent with interpolation
  data_yrs   = year1 - year0 + 1
  data_days = data_yrs * 365
  datalines = data_days * steps_per_day

  ! Allocate arrays for reading in data
  allocate(input_data(niterms,datalines))
  allocate(timecols(3,datalines))

  ! Read in forcing data (use newunit to avoid unit collisions)
  open(newunit=u, file=climfile, status='old', action='read', iostat=istat2)
  if (istat2 /= 0) then
    file_exists = .false.
    if (allocated(forcingData)) deallocate(forcingData)
    write (*, '("read_hourlyIntp: cannot open ", a, ", iostat=", I0)') trim(climfile), istat2
    deallocate(input_data, timecols)
    return
  endif

  ! Header line
  read(u,'(a160)', iostat=istat2) commts
  if (istat2 /= 0) then
    file_exists = .false.
    if (allocated(forcingData)) deallocate(forcingData)
    write (*, '("read_hourlyIntp: failed reading header from ", a, ", iostat=", I0)') trim(climfile), istat2
    close(u)
    deallocate(input_data, timecols)
    return
  endif

  m = 0
  do while (m < datalines .and. istat2 == 0)
    read(u,*, iostat=istat2) (temp(n), n = 1,niterms)
    if (istat2 == 0) then
      m = m + 1
      input_data(:,m) = temp(:)
    endif
  enddo

  close(u)

  ! Remove unzipped CSV (best effort; keep .gz)
  command = 'rm ' // trim(climfile)
  call execute_command_line(command, exitstat=exitstat)
  ! Not fatal if rm fails

  ! Check the consistency between the file data lines and required
  if (m /= datalines) then
    write (*, '("In read_hourlyIntp, File ",a," is shorter than needed: lines: ",I12)') trim(fname), m
    file_exists = .false.
    deallocate(input_data, timecols)
    if (allocated(forcingData)) deallocate(forcingData)
    return
  endif

  ! Setup the time table
  m = 0
  do iyr = year0, year1
    do iday = 1, 365
      do ihour = 1, steps_per_day
        m = m + 1
        timecols(1,m) = iyr
        timecols(2,m) = iday
        timecols(3,m) = 24.0 * (ihour - 1)/steps_per_day
      enddo
    enddo
  enddo

  ! Put the data into forcing
  allocate(climateData(datalines))
  do i = 1, datalines
     climateData(i)%year      = int(timecols(1,i))
     climateData(i)%doy       = int(timecols(2,i))
     climateData(i)%PAR       = input_data(1,i)*2.0
     climateData(i)%radiation = input_data(1,i)
     climateData(i)%Tair      = input_data(2,i)
     climateData(i)%Tsoil     = (input_data(2,i)-273.16)*0.8 + 273.16
     climateData(i)%RH        = max(0.01, min(0.99, input_data(3,i) ))
     climateData(i)%rain      = input_data(4,i)
     climateData(i)%windU     = input_data(5,i)
     climateData(i)%P_air     = input_data(6,i)
     climateData(i)%CO2       = CO2_Hist(min(CO2Yrs, max(1, climateData(i)%year-1700+1)))
     climateData(i)%eCO2      = climateData(i)%CO2 + 200.
     climateData(i)%soilwater = 0.8
#ifdef WIEMIP_setting
     climateData(i)%N_input   = input_data(7,i) ! for WIEMIP N deposition, kgN m-2 yr-1
#else
     climateData(i)%N_input   = N_input
#endif
  enddo

  call move_alloc(climateData, forcingData)
  write(*,*)"forcing from interpolated: hours,days,years", datalines,data_days,data_yrs

  ! Release memory
  deallocate(input_data, timecols)
end subroutine read_hourlyIntp

!==============================================================
subroutine unzip_gzip_file(filename_gz, ok, exitstat, out_file)
    character(len=*), intent(in)            :: filename_gz
    logical,          intent(out), optional :: ok
    integer,          intent(out), optional :: exitstat
    character(len=*), intent(out), optional :: out_file

    character(len=600) :: command
    character(len=600) :: filename_out
    logical :: gz_exists, out_exists
    integer :: est, Lfn

    if (present(ok)) ok = .false.
    if (present(exitstat)) exitstat = -999

    ! --------- Derive output filename by stripping trailing ".gz" if present
    filename_out = trim(filename_gz)
    Lfn = len_trim(filename_out)
    if (Lfn <= 3) stop 'Specify file types, .gz, .csv, or .txt'
    if (filename_out(Lfn-2: Lfn) == '.gz') filename_out = filename_out(1: Lfn-3)
    if (present(out_file)) out_file = trim(filename_out)

    ! If output already exists, treat as success (idempotent)
    inquire(file=trim(filename_out), exist=out_exists)
    if (out_exists) then
      est = 0
      if (present(exitstat)) exitstat = est
      if (present(ok)) ok = .true.
      return
    endif

    ! --------- Check input exists
    ! Check the netcdf file so that to skip unzipping if the file exists
    inquire(file=trim(filename_gz), exist=gz_exists)
    if (.not. gz_exists) then
      write(*,'("unzip_gzip_file: missing ",a)') trim(filename_gz)
      est = 2
      if (present(exitstat)) exitstat = est
      return
    endif

    ! Unzip: keep .gz (-k), force overwrite (-f)
    command = 'gunzip -kf ' // trim(filename_gz)
    call execute_command_line(command, exitstat=est)
    if (present(exitstat)) exitstat = est

    ! --------- Verify output exists
    inquire(file=trim(filename_out), exist=out_exists)
    if (out_exists .and. est == 0) then
      if (present(ok)) ok = .true.
    else
      write(*,'("unzip_gzip_file: expected output missing: ",a)') trim(filename_out)
      if (present(ok)) ok = .false.
      return
    endif
end subroutine unzip_gzip_file

!==============================================
  subroutine nc_read_3D(file_name, var_name, da, start, count)
    ! Read a 3-D netCDF variable. Optionally read a hyperslab using start/count.
    character(len=*), intent(in) :: file_name, var_name
    real, intent(out) :: da(:,:,:)
    integer, intent(in), optional :: start(3), count(3)

    integer :: ncid, varid, ndims, xtype
    integer :: dimids(3)
    integer :: dlen(3)
    integer :: s(3), c(3)

    call check( nf90_open(trim(file_name), NF90_NOWRITE, ncid) )
    call check( nf90_inq_varid(ncid, trim(var_name), varid) )
    call check( nf90_inquire_variable(ncid, varid, xtype=xtype, ndims=ndims, dimids=dimids) )
    if (ndims /= 3) then
      write(*,*) 'ERROR: variable is not 3-D: ', trim(var_name), ' in ', trim(file_name)
      stop
    endif

    call check( nf90_inquire_dimension(ncid, dimids(1), len=dlen(1)) )
    call check( nf90_inquire_dimension(ncid, dimids(2), len=dlen(2)) )
    call check( nf90_inquire_dimension(ncid, dimids(3), len=dlen(3)) )

    if (present(start) .and. present(count)) then
      s = start
      c = count
      if (size(da,1) /= c(1) .or. size(da,2) /= c(2) .or. size(da,3) /= c(3)) then
        write(*,*) 'ERROR: hyperslab shape mismatch reading ', trim(var_name)
        write(*,*) ' start/count=', s, c, ' array=', size(da,1), size(da,2), size(da,3)
        stop
      endif
      if (any(s < 1)) then
        write(*,*) 'ERROR: invalid start (<1) reading ', trim(var_name), ' start=', s
        stop
      endif
      if (any(s + c - 1 > dlen)) then
        write(*,*) 'ERROR: hyperslab out of bounds reading ', trim(var_name)
        write(*,*) ' dims=', dlen, ' start/count=', s, c
        stop
      endif
      call check( nf90_get_var(ncid, varid, da, start=s, count=c) )
    else
      if (size(da,1) /= dlen(1) .or. size(da,2) /= dlen(2) .or. size(da,3) /= dlen(3)) then
        write(*,*) 'ERROR: full-field shape mismatch reading ', trim(var_name)
        write(*,*) ' dims=', dlen, ' array=', size(da,1), size(da,2), size(da,3)
        stop
      endif
      call check( nf90_get_var(ncid, varid, da) )
    endif

    call check( nf90_close(ncid) )
  end subroutine nc_read_3D

  !==============================================
  subroutine nc_read_2D(file_name, var_name, da, start, count)
    ! Read a 2-D netCDF variable. Optionally read a hyperslab using start/count.
    character(len=*), intent(in) :: file_name, var_name
    real, intent(out) :: da(:,:)
    integer, intent(in), optional :: start(2), count(2)

    integer :: ncid, varid, ndims, xtype
    integer :: dimids(2)
    integer :: dlen(2)
    integer :: s(2), c(2)

    call check( nf90_open(trim(file_name), NF90_NOWRITE, ncid) )
    call check( nf90_inq_varid(ncid, trim(var_name), varid) )
    call check( nf90_inquire_variable(ncid, varid, xtype=xtype, ndims=ndims) )
    if (ndims /= 2) then
      write(*,*) 'ERROR: variable is not 2-D: ', trim(var_name), ' in ', trim(file_name)
      stop
    endif
    call check( nf90_inquire_variable(ncid, varid, dimids=dimids) )
    call check( nf90_inquire_dimension(ncid, dimids(1), len=dlen(1)) )
    call check( nf90_inquire_dimension(ncid, dimids(2), len=dlen(2)) )

    if (present(start) .and. present(count)) then
      s = start
      c = count
      if (size(da,1) /= c(1) .or. size(da,2) /= c(2)) then
        write(*,*) 'ERROR: hyperslab shape mismatch reading ', trim(var_name)
        write(*,*) ' start/count=', s, c, ' array=', size(da,1), size(da,2)
        stop
      endif
      if (any(s < 1)) then
        write(*,*) 'ERROR: invalid start (<1) reading ', trim(var_name), ' start=', s
        stop
      endif
      if (any(s + c - 1 > dlen)) then
        write(*,*) 'ERROR: hyperslab out of bounds reading ', trim(var_name)
        write(*,*) ' dims=', dlen, ' start/count=', s, c
        stop
      endif
      call check( nf90_get_var(ncid, varid, da, start=s, count=c) )
    else
      if (size(da,1) /= dlen(1) .or. size(da,2) /= dlen(2)) then
        write(*,*) 'ERROR: full-field shape mismatch reading ', trim(var_name)
        write(*,*) ' dims=', dlen, ' array=', size(da,1), size(da,2)
        stop
      endif
      call check( nf90_get_var(ncid, varid, da) )
    endif

    call check( nf90_close(ncid) )
  end subroutine nc_read_2D

  !==============================================
  subroutine nc_read_1D(file_name, var_name, da)
    ! Read a 1-D netCDF variable.
    character(len=*), intent(in) :: file_name, var_name
    real, intent(out) :: da(:)

    integer :: ncid, varid, ndims, xtype
    integer :: dimids(1)
    integer :: dlen(1)

    call check( nf90_open(trim(file_name), NF90_NOWRITE, ncid) )
    call check( nf90_inq_varid(ncid, trim(var_name), varid) )
    call check( nf90_inquire_variable(ncid, varid, xtype=xtype, ndims=ndims, dimids=dimids) )
    if (ndims /= 1) then
      write(*,*) 'ERROR: variable is not 1-D: ', trim(var_name), ' in ', trim(file_name)
      stop
    endif
    call check( nf90_inquire_dimension(ncid, dimids(1), len=dlen(1)) )

    if (size(da,1) /= dlen(1)) then
      write(*,*) 'ERROR: shape mismatch reading ', trim(var_name), ' dims=', dlen(1), ' array=', size(da,1)
      stop
    endif

    call check( nf90_get_var(ncid, varid, da) )
    call check( nf90_close(ncid) )
  end subroutine nc_read_1D

!===================================================
  subroutine nc_write(FILE_NAME,NDIMS,NX,NY)
    ! This is the name of the data file we will create.
    character (len = *), intent(in) :: FILE_NAME
    integer, intent(in) :: NDIMS, NX, NY ! , Ntime

    ! When we create netCDF files, variables and dimensions, we get back
    ! an ID for each one.
    integer :: ncid, varid
    integer :: x_dimid, y_dimid

    ! This is the data array we will write. It will just be filled with
    ! a progression of integers for this example.
    integer,allocatable :: data_out(:,:) !(NY, NX)
    integer,allocatable :: dimids(:)

    ! Loop indexes, and error handling.
    integer :: x, y

    ! Create some pretend data. If this wasn't an example program, we
    ! would have some real data to write, for example, model output.
    allocate(dimids(NDIMS))
    allocate(data_out(NY,NX))
    do x = 1, NX
       do y = 1, NY
          data_out(y, x) = (x - 1) * NY + (y - 1)
       end do
    end do

    ! Always check the return code of every netCDF function call. In
    ! this example program, wrapping netCDF calls with "call check()"
    ! makes sure that any return which is not equal to nf90_noerr (0)
    ! will print a netCDF error message and exit.

    ! Create the netCDF file. The nf90_clobber parameter tells netCDF to
    ! overwrite this file, if it already exists.
    call check( nf90_create(FILE_NAME, NF90_CLOBBER, ncid) )

    ! Define the dimensions. NetCDF will hand back an ID for each.
    call check( nf90_def_dim(ncid, "x", NX, x_dimid) )
    call check( nf90_def_dim(ncid, "y", NY, y_dimid) )

    ! The dimids array is used to pass the IDs of the dimensions of
    ! the variables. Note that in fortran arrays are stored in
    ! column-major format.
    dimids =  (/ y_dimid, x_dimid /)

    ! Define the variable. The type of the variable in this case is
    ! NF90_INT (4-byte integer).
    call check( nf90_def_var(ncid, "data", NF90_INT, dimids, varid) )

    ! End define mode. This tells netCDF we are done defining metadata.
    call check( nf90_enddef(ncid) )

    ! Write the pretend data to the file. Although netCDF supports
    ! reading and writing subsets of data, in this case we write all the
    ! data in one operation.
    call check( nf90_put_var(ncid, varid, data_out) )

    ! Close the file. This frees up any internal netCDF resources
    ! associated with the file, and flushes any buffers.
    call check( nf90_close(ncid) )
    write(*,*)data_out
    print *, "*** SUCCESS writing ncfile simple_xy.nc! "

    deallocate(data_out)
    deallocate(dimids)

  end subroutine nc_write

!===================================================
  subroutine nc_read(FILE_NAME,NDIMS,NX,NY)
    ! This is the name of the data file we will create.
    character (len = *), intent(in) :: FILE_NAME
    integer, intent(in) :: NDIMS, NX, NY

    ! When we create netCDF files, variables and dimensions, we get back
    ! an ID for each one.
    integer :: ncid, varid
    ! We are reading 2D data, a 6 x 12 grid.
    integer,allocatable :: data_in(:,:) !(NY, NX)

    ! Loop indexes, and error handling.
    integer :: x, y

    allocate(data_in(NY,NX))
    ! Open the file. NF90_NOWRITE tells netCDF we want read-only access to
    ! the file.
    call check( nf90_open(FILE_NAME, NF90_NOWRITE, ncid) )
    print *, 'ncid=',ncid
    ! Get the varid of the data variable, based on its name.
    call check( nf90_inq_varid(ncid, "data", varid) )
    print *, 'varid=',varid
    ! Read the data.
    call check( nf90_get_var(ncid, varid, data_in) )

    ! Check the data.
    do x = 1, NX
       do y = 1, NY
          print *, "data_in(", y, ", ", x, ") = ", data_in(y, x)
       end do
    end do

    ! Close the file, freeing all resources.
    call check( nf90_close(ncid) )

    print *,"*** SUCCESS reading ncfile ", FILE_NAME, "! "

    deallocate(data_in)
  end subroutine nc_read

!=================================================================
  subroutine check(status)
    integer, intent ( in) :: status

    if(status /= nf90_noerr) then
      print *, trim(nf90_strerror(status))
      stop "Stopped"
    end if
  end subroutine check

#endif
end module
!=================================================================