!-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-
! MODEL  BFM - Biogeochemical Flux Model
!-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-
!
! ROUTINE: external_data
!
! DESCRIPTION
!   Read other external data, interpolate in time
!
! COPYING
!
!   Copyright (C) 2023 BFM System Team (bfm_st@cmcc.it)
!
!   This program is free software: you can redistribute it and/or modify
!   it under the terms of the GNU General Public License as published by
!   the Free Software Foundation.
!   This program is distributed in the hope that it will be useful,
!   but WITHOUT ANY WARRANTY; without even the implied warranty of
!   MERCHANTEABILITY or FITNESS FOR A PARTICULAR PURPOSE.
!   See the GNU General Public License for more details.
!-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-
!
! INCLUDE
#include "cppdefs.h"
!
! INTERFACE
   subroutine external_data
!
! USES
   use global_mem, only: RLEN,ZERO
   use EBM_mem,        only: Q_river, Q_tide, S_ll, Q_ll, & !!EBM Additions
             S_ocean, SL, T_river, T_ll, T_ocean, &
              Q_sw, Lx, Sul, Temp, Qul, KcH, Lx_1, &
              SL_1, Criver, Criver_N, Criver_P, Criver_S, &
			 Criver_NO3, Criver_NH4, Criver_PO4
   use time,       only: julianday, secondsofday, time_diff, &
                         julian_day,calendar_date
   use envforcing
   use standalone
   use api_bfm

   IMPLICIT NONE

  !-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=
  ! Local Variables
  !-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=
   integer,parameter         :: NOBS=20 ! no of columns
   integer,parameter         :: iQ_river=1 ! column for upper layer river volume flux at head (m**3/s)
   integer,parameter         :: iQ_tide=2 ! column for flood tide phase inflowing volume flux (m**3/s)
   integer,parameter         :: iS_ll=3 ! column for lower layer ocean salinity (PSU)
   integer,parameter         :: iQ_ll=4 ! column for lower layer inflowing volume flux (m**3/s, positive if entering)
   integer,parameter         :: iS_ocean=5 ! column for vertical averaged ocean salinity at mouth (PSU)
   integer,parameter         :: iSL=6 ! column for estuary mouth water level (m)
   integer,parameter         :: iT_river=7 ! column for vertical averaged river temperature at head (˚C)
   integer,parameter         :: iT_ll=8 ! column for lower layer ocean temperature  (˚C)
   integer,parameter         :: iT_ocean=9 ! column for vertical averaged ocean temperatre at mouth  (˚C)
   integer,parameter         :: iQ_sw=10 ! column for net downward solar irradiance averaged over the estuary surface (J/m2*s)
   integer,parameter         :: iLx=11 ! column for estuary salt-wedge intrusion length (km) - ML predictions
   integer,parameter         :: iSul=12 ! column for upper layer salinity (PSU) - ML predictions
   integer,parameter         :: iTemp=13 ! column for temperature at river mouth (˚C) - ML predictions
   integer,parameter         :: iQul=14 ! column for outflowing volume flux (m3/s)
   integer,parameter         :: iCriver_N=15 ! column for concentration of total nitrogen [mmol/m3]
   integer,parameter         :: iCriver_P=16 ! column for concentration of total phosphorus [mmol/m3]
   integer,parameter         :: iCriver_S=17 ! column for concentration of total silica [mmol/m3]
   integer,parameter         :: iCriver_NO3=18 ! column for concentration of nitrate [mmol/m3]
   integer,parameter         :: iCriver_NH4=19 ! column for concentration of ammonia [mmol/m3]
   integer,parameter         :: iCriver_PO4=20 ! column for concentration of phosphate [mmol/m3]
 

   integer                   :: yy,mm,dd,hh,min,sec
   real(RLEN)                :: t,alpha
   real(RLEN), save          :: dt
   integer, save             :: data_jul1,data_secs1
   integer, save             :: data_jul2=0,data_secs2=0
   real(RLEN), save          :: obs1(NOBS),obs2(NOBS)=0.
   real(RLEN)                :: k_x1, k_x2=0.
   integer                   :: rc,jh,jn
   real(RLEN)                :: jday
   real              :: Qriver_mean = 218.00 !River multiannual average discharge m3/s
   real              :: Eta,Fr_box,Ro_s,Fr,u_river,vel_tide, C_k
   real              :: Ly = 200.00
  !-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=



   if (use_external_data) then
#ifdef DEBUG
      LEVEL1 'external_data (jul,sec): ',julianday,secondsofday
      call  calendar_date(real(julianday,RLEN),yy,mm,dd,jh,jn)
      LEVEL2 'Calendar day:',yy,mm,dd
#endif
      if (init_forcing_vars) then
        data_jul2=0
        data_secs2=0
        obs2(:)=ZERO
      end if
      !  This part initialise and read in new values if necesecary.
      if(time_diff(data_jul2,data_secs2,julianday,secondsofday) .lt. 0) then
         do
            data_jul1 = data_jul2
            data_secs1 = data_secs2
            obs1 = obs2
            k_x1 = k_x2
            call read_obs(unit_data,yy,mm,dd,hh,min,sec,NOBS,obs2,rc)
            call julian_day(yy,mm,dd,0,0,jday)
            data_jul2 = int(jday)
            data_secs2 = hh*3600 + min*60 + sec
            if(time_diff(data_jul2,data_secs2,julianday,secondsofday) .gt. 0) EXIT
         end do
         dt = time_diff(data_jul2,data_secs2,data_jul1,data_secs1)
      end if

      !  Do the time interpolation
      t  = time_diff(julianday,secondsofday,data_jul1,data_secs1)
      alpha = (obs2(1)-obs1(1))/dt
      Q_river = obs1(1) + t*alpha
      alpha = (obs2(2)-obs1(2))/dt
      Q_tide = obs1(2) + t*alpha
      alpha = (obs2(3)-obs1(3))/dt
      S_ll = obs1(3) + t*alpha
      alpha = (obs2(4)-obs1(4))/dt
      Q_ll = obs1(4) + t*alpha
      alpha = (obs2(5)-obs1(5))/dt
      S_ocean = obs1(5) + t*alpha

      alpha = (obs2(6)-obs1(6))/dt

      SL_1 = SL
      SL = obs1(6) + t*alpha
      if (ntime .eq. 0) then
        SL_1 = SL
      endif

      alpha = (obs2(7)-obs1(7))/dt
      T_river = obs1(7) + t*alpha
      alpha = (obs2(8)-obs1(8))/dt
      T_ll = obs1(8) + t*alpha
      alpha = (obs2(9)-obs1(9))/dt
      T_ocean = obs1(9) + t*alpha
      alpha = (obs2(10)-obs1(10))/dt
      Q_sw = obs1(10) + t*alpha

      alpha = (obs2(11)-obs1(11))/dt
      Lx_1 = Lx
      Lx = (obs1(11) + t*alpha) * 1000
      if (ntime .eq. 0) then
        Lx_1 = Lx
      endif

      alpha = (obs2(12)-obs1(12))/dt
      Sul = obs1(12) + t*alpha
      alpha = (obs2(13)-obs1(13))/dt
      Temp = obs1(13) + t*alpha
      alpha = (obs2(14)-obs1(14))/dt
      Qul = obs1(14) + t*alpha

      alpha = (obs2(15)-obs1(15))/dt
      Criver_N = obs1(15) + t*alpha
      alpha = (obs2(16)-obs1(16))/dt
      Criver_P = obs1(16) + t*alpha
      alpha = (obs2(17)-obs1(17))/dt
      Criver_S = obs1(17) + t*alpha
      alpha = (obs2(18)-obs1(18))/dt
      Criver_NO3 = obs1(18) + t*alpha
      alpha = (obs2(19)-obs1(19))/dt
      Criver_NH4 = obs1(19) + t*alpha
      alpha = (obs2(20)-obs1(20))/dt
      Criver_PO4 = obs1(20) + t*alpha   

!! KcH Calculations
       vel_tide = Q_tide/(Ly*SL)
       u_river = Q_river/((SL/2)*Ly)
       Fr=Q_river/((SL/2)*SL*((SL/2)*9.81)**0.5)
       Ro_s = 1000*(1+((7.7*(1E-4)) * S_ll))
       Fr_box = vel_tide/((SL*9.81)**0.5)
       Eta = (Fr_box)**2*(Ly/SL)

   !!!--C_k dimensional equation--!!!
    IF (Q_river > Qriver_mean) THEN
      C_k =((Ro_s/1000)**20)*((vel_tide/u_river)**(-0.5))*exp(-2000*Eta)
    ELSE
      C_k = 200*((Ro_s/1000)**20)*(vel_tide/u_river)**0.1*exp(-2000*Eta)
    END IF

   !!!--Compute horiz. diff coeff--!!!
    k_x2 = Ly*vel_tide*C_k

    alpha = (k_x2-k_x1)/dt
    KcH = k_x1 + t*alpha
   end if

  return

   end subroutine external_data

!-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-
! MODEL  BFM - Biogeochemical Flux Model
!-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-
