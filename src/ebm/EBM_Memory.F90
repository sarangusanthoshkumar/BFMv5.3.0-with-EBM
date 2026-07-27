!-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-
! MODEL  BFM - Biogeochemical Flux Model
!-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-
!
! MODULE: EBM_mem
!
! DESCRIPTION
!   Definition of Estuary Box Model Variable Memory
!   COPYING
!-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-
!
! INCLUDE
#include"cppdefs.h"
#include "DEBUG.h"
!
      module EBM_mem
        !-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=
        ! Modules can optionally use (import) other modules
        !-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=
        use global_mem
        use constants
        use time
        !-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=
        ! Implicit typing is never allowed
        !-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=
        implicit none
        !-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=
        ! Default all is private
        !-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=
        !private
        !-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=

        !-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-
        !! GLOBAL definition of Pelagic (D3/D2) variables which can be outputted in netcdf
        !-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-==-=-=-

!    3d name                                                  description           unit
! ---------- ------------------------------------------------------------ ---------------
!	Q_river 		: Upper layer river volume flux at head : m3/s
!	Q_tide 			: Flood tide phase inflowing volume flux : m3/s 
!	S_ll 				: Lower layer ocean salinity : PSU
!	Q_ll 				: Lower layer inflowing volume flux (+ve if entering) : m3/s, 
!	S_ocean 		: Vertical averaged ocean salinity at mouth : PSU
!	SL 					: Estuary mouth water level : m
!	T_river 		: Vertical averaged river temperature at head : ˚C
!	T_ll 				: Lower layer ocean temperature  : ˚C
!	T_ocean 		: Vertical averaged ocean temperatre at mouth  : ˚C
!	Q_sw 		: Net downward solar irradiance averaged over the estuary surface : J/m2s
!	Lx 				: Estuary salt-wedge intrusion length (ML predictions) : km 
!	Sul 				: Upper layer salinity (ML predictions) : PSU
!	Temp 				: Temperature at river mouth (ML predictions) : ˚C 
!	Qul 				: Outflowing volume flux : m3/s
!	KcH  				: Horizontal mixing coefficient : m2/s
!	Vul					: Volume of upper layer : m3
!       Criver_N 			: Concentration of total nitrogen [mmol/m3]
!       Criver_P 			: Concentration of total phosphorus [mmol/m3]
!       Criver_S 			: Concentration of dissolved silica [mmol/m3]
!       Criver_NO3 			: Concentration of nitrate [mmol/m3]
!       Criver_NH4 			: Concentration of ammonia [mmol/m3]
!       Criver_PO4 			: Concentration of phosphate [mmol/m3]

real,public :: Q_river, Q_tide, S_ll, Q_ll, &
S_ocean, SL, SL_1, T_river, T_ll, T_ocean, &
Q_sw, Lx, Lx_1, Sul, Temp, Qul, KcH, Vul, &
 Criver_N, Criver_P,Criver_S, Criver_NO3, Criver_NH4, Criver_PO4
real,public :: Criver(51)=0.1

  end module EBM_mem

!-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-
! MODEL  BFM - Biogeochemical Flux Model
!-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-    		  


