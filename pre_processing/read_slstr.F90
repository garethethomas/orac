!-------------------------------------------------------------------------------
! Name: read_slstr.F90
!
! Purpose:
! Module for SLSTR read routines.
!
! History:
! 2016/06/14, SP: First version.
! 2020/05/22, AP: Moved definition of constants here.
!
! Bugs:
! None known.
!-------------------------------------------------------------------------------

module read_slstr_m

   implicit none
   ! Note: From Baseline Collection 5.0, no vicarious corrections (factor
   ! or drift) should be applied to SLSTR L1B data.
   
   ! The calibration of SLSTR is under ongoing revisions, such that the
   ! application of empirical correction factors is currently required.
   ! These were orginally published in the SLSTR Vicarious Calibration
   ! Adjustments Document: S3MPC.RAL.TN.020, Issue 2.0, Sep 2020.
   real, parameter :: slstr_correction_factor(18) = [ &
         0.97, & ! Ch1
         0.98, & ! Ch2
         0.98, & ! Ch3
        -1.0, & ! Ch4
         1.11, & ! Ch5
         1.13, & ! Ch6
        -1.0, & ! Ch7
        -1.0, & ! Ch8
        -1.0, & ! Ch9
         0.94, & ! Ch10
         0.95, & ! Ch11
         0.95, & ! Ch12
        -1.0, & ! Ch13
         1.04, & ! Ch14
         1.07, & ! Ch15
        -1.0, & ! Ch16
        -1.0, & ! Ch17
        -1.0 ]  ! Ch18

   ! In addition to the fixed calibration, there is also a published
   ! drift correction for each of the SLSTRs, as provided in the
   ! Sentinel-3 SLSTR VIS and SWIR Channel Vicarious Calibration
   ! Adjustments, S3MPC.RL.TN.020, Issue 3.0, 2021
   real, parameter :: slstra_drift_correction(18) = [ &
         9.3e-6, & ! Ch1
         5.4e-6, & ! Ch2
         7.8e-6, & ! Ch3
         0.0,    & ! Ch4
        -3.8e-7, & ! Ch5
        -2.8e-6, & ! Ch6
         0.0,    & ! Ch7
         0.0,    & ! Ch8
         0.0,    & ! Ch9
         9.3e-6, & ! Ch10
         5.4e-6, & ! Ch11
         7.8e-6, & ! Ch12
         0.0,    & ! Ch13
        -3.8e-7, & ! Ch14
        -2.8e-6, & ! Ch15
         0.0,    & ! Ch16
         0.0,    & ! Ch17
         0.0 ]     ! Ch18

   real, parameter :: slstrb_drift_correction(18) = [ &
         7.2e-6, & ! Ch1
         3.8e-6, & ! Ch2
         1.4e-5, & ! Ch3
         0.0,    & ! Ch4
         1.9e-6, & ! Ch5
         3.7e-6, & ! Ch6
         0.0,    & ! Ch7
         0.0,    & ! Ch8
         0.0,    & ! Ch9
         7.2e-6, & ! Ch10
         3.8e-6, & ! Ch11
         1.4e-5, & ! Ch12
         0.0,    & ! Ch13
         1.9e-6, & ! Ch14
         3.7e-6, & ! Ch15
         0.0,    & ! Ch16
         0.0,    & ! Ch17
         0.0 ]     ! Ch18   

contains

#include "read_slstr_funcs.F90"
#include "read_slstr_main.F90"

end module read_slstr_m
