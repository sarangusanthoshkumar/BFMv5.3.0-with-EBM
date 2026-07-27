!-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-
! MODEL  BFM - Biogeochemical Flux Model
!-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-
!
! ROUTINE: Euler-forward time-integration
!
! DESCRIPTION
!   Euler-forward integration with time step adjustment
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
   SUBROUTINE integrationEfw
!
! USES
   use global_mem, ONLY:RLEN
   use mem,  ONLY: NO_D3_BOX_STATES,NO_BOXES,D3SOURCE,D3STATE, &
                   D3STATETYPE
   use EBM_mem, ONLY: Q_river, Q_tide, S_ll, Q_ll, & !!EBM Additions
            S_ocean, SL, T_river, T_ll, T_ocean, &
             Q_sw, Lx, Sul, Temp, Qul, KcH, Vul, Lx_1, &
             SL_1, Criver, Criver_N, Criver_P, Criver_S, &
    		   Criver_NO3, Criver_NH4, Criver_PO4


#if defined INCLUDE_SEAICE
   use mem, ONLY: NO_D2_BOX_STATES_ICE, D2SOURCE_ICE, &
        D2STATE_ICE, D2STATETYPE_ICE
#endif

   use mem, ONLY: NO_D2_BOX_STATES_BEN, D2SOURCE_BEN, &
        D2STATE_BEN, D2STATETYPE_BEN
   use standalone
   use api_bfm
   use time, ONLY: update_time

   implicit none

  !-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=
  ! Local Variables
  !-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=
   real(RLEN),parameter      :: eps=0.00
   real(RLEN)                :: min3D,min2D
   logical                   :: cut,cut_pel
   integer                   :: i,j,ll
   integer,dimension(2,2)    :: blccc
#if defined INCLUDE_SEAICE
   real(RLEN)                :: min2D_ice
   integer,dimension(2,2)    :: blccc_ice
   logical                   :: cut_ice
#endif
   real(RLEN)                :: min2D_ben
   integer,dimension(2,2)    :: blccc_ben
   logical                   :: cut_ben
    real          :: C_ll(1,51)
    real          :: DVDt,Vulthrshld
    real          :: Ly = 200.0
    real          :: w_b = -0.00005787
    real :: Ocean_Param = 0.35
    real :: Lx_Param = 1.25
    real		    :: N_resid, P_resid


#ifdef DEBUG
   LEVEL1 'integration efw: starting delt = ',delt
#endif
   bbccc3D=D3STATE
   C_ll=bbccc3D*Ocean_Param
#if defined INCLUDE_SEAICE
   bbccc2D_ice=D2STATE_ICE
#endif
   bbccc2D_ben=D2STATE_BEN

   TLOOP : DO
   ! Integration step:
    ! Assigning River Concentration values
	Criver(1) = 300.0

! Measured inorganic pools
	Criver(2) = Criver_PO4   ! DIP, N1p
	Criver(3) = Criver_NO3   ! NO3, N3n
	Criver(4) = Criver_NH4   ! NH4, N4n
	Criver(5) = Criver_S * 0.90   ! DIS, N5s

! Fixed carbon system values
	Criver(38) = 32740.8     ! DIC, O3c
	Criver(39) = 2728.4      ! TA, O3h
	Criver(41) = 54568.00 * 0.25   ! LDOC, R1c
	Criver(46) = 54568.00 * 0.15   ! POC, R6c

! Residual budgets after inorganic assignment
	N_resid = max(Criver_N - Criver_NO3 - Criver_NH4, 0.0)
	P_resid = max(Criver_P - Criver_PO4, 0.0)

! Organic N split: preserve old internal ratio 75/25
	Criver(42) = N_resid * 0.75      ! LDON, R1n
	Criver(47) = N_resid * 0.25      ! PON, R6n

! Organic P split: preserve old internal ratio 0.15:0.55
	Criver(43) = P_resid * 0.2142857 ! LDOP, R1p
	Criver(48) = P_resid * 0.7857143 ! POP, R6p

! Silica residual
	Criver(49) = Criver_S * 0.10             ! POS, R6s

  ! Lx: Estuary Length tuning
   Lx = Lx * Lx_Param

      DO j = 1, NO_D3_BOX_STATES
         IF (D3STATETYPE(j) .ge. 0) THEN
      Vul = Lx * Ly * SL
           DVDt = Ly*(SL*(Lx-Lx_1)+ Lx*(SL-SL_1))/delt

           D3STATE(:,j)= D3STATE(:,j) + (delt/Vul)* &
        (Criver(j)*Q_river + &
        C_ll(:,j)*Q_ll + &
        C_ll(:,j)*Q_tide - &
        D3STATE(:,j)*Qul + &
        KcH*SL*Ly*((C_ll(:,j)-Criver(j)))/Lx + &
        D3STATE(:,j)*w_b*Ly*Lx - &
        D3STATE(:,j)*DVDt+ &
        D3SOURCE(:,j)*Vul)

          IF (D3STATE(1,j) .lt. 0.0) THEN
             D3STATE(:,j)= D3STATE(:,j) + (delt/Vul)* &
                (Criver(j)*Q_river + &
                C_ll(:,j)*Q_ll + &
                C_ll(:,j)*Q_tide - &
                D3STATE(:,j)*Qul + &
                KcH*SL*Ly*(abs(C_ll(:,j)-Criver(j)))/Lx + &
                D3STATE(:,j)*w_b*Ly*Lx - &
                D3STATE(:,j)*DVDt+ &
                D3SOURCE(:,j)*Vul)
          END IF

         END IF
      END DO
      
   !print *,D3STATE(:,1),delt*D3SOURCE(:,1)
   
#if defined INCLUDE_SEAICE
      DO j=1,NO_D2_BOX_STATES_ICE
         IF (D2STATETYPE_ICE(j).ge.0) THEN
            D2STATE_ICE(:,j) = D2STATE_ICE(:,j) + delt*D2SOURCE_ICE(:,j)
         END IF
      END DO
#endif

      DO j=1,NO_D2_BOX_STATES_BEN
         IF (D2STATETYPE_BEN(j).ge.0) THEN
            D2STATE_BEN(:,j) = D2STATE_BEN(:,j) + delt*D2SOURCE_BEN(:,j)
         END IF
      END DO

      nmin=nmin+nstep 
   !  Check for negative concentrations
      min3D=minval(D3STATE)
      cut_pel = ( min3D.lt.eps )
      cut = cut_pel
#if defined INCLUDE_SEAICE
      min2D_ice=minval(D2STATE_ICE)
      cut_ice = ( min2D_ice .lt. eps )
      cut = ( cut .OR. cut_ice )
#endif
      min2D_ben=minval(D2STATE_BEN)
      cut_ben = ( min2D_ben .lt. eps )
      cut = ( cut .OR. cut_ben )

      IF ( cut ) THEN ! cut timestep
         IF (nstep.eq.1) THEN   
            LEVEL1 'Necessary Time Step too small! Exiting from the following systems:'
            if ( cut_pel) then
               blccc(:,1)=minloc(D3STATE)
               bbccc3D = D3SOURCE(:,:)
               LEVEL1 'Pelagic Variable:',trim(var_names(stPelStateS+blccc(1,1)-1))
               !LEVEL1 'Value: ',D3STATE(blccc(2,1),blccc(1,1)),' Rate: ', &
                !        bbccc3D(blccc(2,1),blccc(1,1))
            end if

#if defined INCLUDE_SEAICE
            if (cut_ice) then
               blccc_ice(:,2)=minloc(D2STATE_ICE)
               bbccc2D_ice = D2SOURCE_ICE(:,:)
               LEVEL1 'Sea ice Variable:',trim(var_names(stIceStateS+blccc_ice(1,2)-1))
               LEVEL1 'Value: ',D2STATE_ICE(blccc_ice(2,2),blccc_ice(1,2)),' Rate: ', &
                           bbccc2D_ice(blccc_ice(2,2),blccc_ice(1,2))
            end if
#endif

            if (cut_ben) then
               blccc_ben(:,2)=minloc(D2STATE_BEN)
               bbccc2D_ben = D2SOURCE_BEN(:,:)
               LEVEL1 'Benthic Variable:',trim(var_names(stBenStateS+blccc_ben(1,2)-1))
               LEVEL1 'Value: ',D2STATE_BEN(blccc_ben(2,2),blccc_ben(1,2)),' Rate: ', &
                           bbccc2D_ben(blccc_ben(2,2),blccc_ben(1,2))
            end if

            LEVEL1 'EXIT at  time ',timesec
            STOP 'integration-efw'
         END IF
         nstep=nstep/2
         nmin=0
         D3STATE=bbccc3D
#if defined INCLUDE_SEAICE
         D2STATE_ICE=bbccc2D_ice
#endif
         D2STATE_BEN=bbccc2D_ben
         dtm1=delt
         delt=nstep*mindelt
         timesec=ntime*maxdelt
         LEVEL1 'Time Step cut! delt= ',delt,' nstep= ',nstep
      ELSE
#ifdef DEBUG
      LEVEL2 'Internal time step= ',nmin
#endif
         IF(nmin.eq.nmaxdelt) EXIT TLOOP
         timesec=timesec+delt
#ifdef DEBUG
      LEVEL2 'Internal time= ',timesec
#endif
      END IF
      ! Recalculate Sources:
      call ResetFluxes
      call envforcing_bfm
      call EcologyDynamics
   END DO TLOOP
   nstep=nmaxdelt
   nmin=0
   ntime=ntime+1
   call update_time(ntime)
   dtm1=delt
   delt=nstep*mindelt
   timesec=delt*ntime
#ifdef DEBUG
   LEVEL1 'ntime: ',ntime
   LEVEL1 'Integration time: ',timesec
#endif

   END SUBROUTINE integrationEfw

!-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-
! MODEL  BFM - Biogeochemical Flux Model
!-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-
