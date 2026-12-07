!-------------------------------------------------------------------------------
! Name: su_constraints.F90
!
! Purpose:
! Implements additional constraints (which are added to the cost function in
! Invert Marquardt) when runnning the Swansea style dual-view aerosol retrieval.
!
! Description and Algorithm details:
! This implements a range of "regularizing constraints" used in the v4.x Swansea
! SLSTR products that they have found to help with poor constraint of the dual
! view system in back-scattering geometries (i.e. the northern hemisphere for
! SLSTR). The Swansea aerosol_cci ATBD v1.14 describes 7 different constraints,
! which I would hope is a bit of an overkill, but they cannot be directly
! transferred to ORAC, as the Swansea optimisation algorithm (the Brent's
! method) does not need the Jacobians - they simply add something to the cost
! function.
!
! Arguments:
! Name        Type    In/Out/Both Description
! ------------------------------------------------------------------------------
! Ctrl        struct  In          Control struct, as defined in Ctrl_m
!
! History:
! 2026/06/19, GT: Original version
!
! Bugs:
! None known.
!-------------------------------------------------------------------------------

module su_constraints_m

  use ORAC_Constants_m
  implicit none

  private

  public :: su_sc_t, &
       su_constraints

  type su_sc_t
     real          :: deltaJ               ! Increment to add to cost function
     real          :: dJ_dx(MaxStateVar,1) ! Jacobian of this delta
     integer       :: i067=0, i087=0, i160=0, iNIR=0    
  end type su_sc_t
  
contains

  subroutine su_constraints(Ctrl, SPixel, su_sc, d_RS)

    use Ctrl_m
    use SPixel_m
    use FM_Routines_m

    implicit none

    type(Ctrl_t),             intent(in)    :: Ctrl
                                  ! ORAC Ctrl structure
    type(SPixel_t),           intent(in)    :: SPixel
                                  ! Spixel structure (measurements, state etc)
    type(su_sc_t),            intent(inout) :: su_sc
                                  ! See above
    real,                     intent(in)    :: d_Rs(:,:)
                                  ! Derivatives of surface reflectance WRT state
                                  ! parameters, as returned by
                                  ! rs_derivative_wrt_crp_parameter()
    

    integer                                 :: i067, i087, i160, iNIR
    integer                                 :: tmp(1)
    real                                    :: alpha0, alpha1, beta0, beta1
    real                                    :: alpha, beta, ndvi, Rsdiff
    real                                    :: dJ_dRsNIR, dJ_dRs067


    su_sc%deltaJ = 0.0

    if ( (iand(Ctrl%Invpar%su_constraint,  64) .gt. 0) .or. &
         (iand(Ctrl%Invpar%su_constraint, 128) .gt. 0) ) then
       if (su_sc%i067 == 0) then
          if ( minval(abs(Ctrl%Rs%Wvl - 0.67)) .lt. 0.05 .and. &
               minval(abs(Ctrl%Rs%Wvl - 0.87)) .lt. 0.05 ) then
             tmp = minloc(abs(Ctrl%Rs%Wvl - 0.67))
             su_sc%i067 = tmp(1)
             tmp = minloc(abs(Ctrl%Rs%Wvl - 0.87))
             su_sc%i087 = tmp(1)
          else
             write(*,*) 'ERROR: To calculate NDVI we need 0.67 and 0.87 micron ' // &
                  'channels in the state vector'
             stop
          end if
          tmp = minloc(abs(Ctrl%Rs%Wvl - 0.67))
          su_sc%i067 = tmp(1)
          tmp = minloc(abs(Ctrl%Rs%Wvl - 0.87))
          su_sc%i087 = tmp(1)

          ndvi = (SPixel%Surface%Rs(su_sc%i087) - Spixel%Surface%Rs(su_sc%i067)) / &
                 (SPixel%Surface%Rs(su_sc%i087) + Spixel%Surface%Rs(su_sc%i067))
       end if
    end if
    
    if ( iand(Ctrl%Invpar%su_constraint,  64) .gt. 0 ) then
       ! Swansea constraint vi:
       ! "Constraint on AOD over bright surfaces"

       ! If the NDVI is less than 0.5 and surface reflectance at 1.6 microns is
       ! over 0.1 and the AOD is higher than the AEROCOM climatology (~0.5 for
       ! desert regions), then we add in a additional cost proportional to the
       ! square of the AOD different to 0.5.
       if (su_sc%i067 == 0) then
          if ( minval(abs(Ctrl%Rs%Wvl - 1.6))  .lt. 0.1 ) then
             tmp = minloc(abs(Ctrl%Rs%Wvl - 1.6))
             su_sc%i160 = tmp(1)
          else
             write(*,*) 'ERROR: To apply bright-surface AOD constraint ' // &
                  'we need 1.6 micron channel in the state vector'
             stop
          end if

          if ( (ndvi .lt. 0.5) .and. &
               (SPixel%Surface%Rs(su_sc%i160) .gt. 0.1) .and. &
               (SPixel%XI(ITau) .gt. 0.5) ) then
             su_sc%deltaJ = su_sc%deltaJ + 0.5*(SPixel%XI(ITau) + 0.5)**2

             su_sc%dJ_dx(ITau,1) = su_sc%dJ_dx(ITau,1) + SPixel%XI(ITau)
          end if
             
       end if
    end if

    
    if (iand(Ctrl%Invpar%su_constraint, 128) .gt. 0) then
       !write(*,*) 'Applying Swansea constraint vii'
       ! Swansea constraint vii:
       ! "Spectral constraint on modelled surface reflectance" - 

       ! Calculate the NDVI from the current surface reflectance
       ! Need to define the index numbers of 0.67, 0.87 and 2.2 micron channels
       ! in the surface reflectance array, and throw an error if any of these
       ! channels are missing
       ! There is also a version of this constraint using 1.6 microns instead of
       ! 2.2, with its own values of alpha and beta (to work for ATSR) - to be
       ! implemented.
       if (su_sc%iNIR == 0) then
          if ( minval(abs(Ctrl%Rs%Wvl - 2.2))  .lt. 0.1 ) then
             tmp = minloc(abs(Ctrl%Rs%Wvl - 2.2))
             su_sc%iNIR  = tmp(1)
             alpha0 = 100.0  ! Model parameters at NDVI = 0.0
             beta0  = 1.0
             alpha1 = 200.0  ! Model parameters at NDVI = 1.0
             beta1  = 0.775
          else if ( minval(abs(Ctrl%Rs%Wvl - 1.6))  .lt. 0.1 ) then
             tmp = minloc(abs(Ctrl%Rs%Wvl - 1.6))
             su_sc%iNIR  = tmp(1)
             alpha0 = 100.0  ! Model parameters at NDVI = 0.0
             beta0  =   0.5
             alpha1 =  50.0  ! Model parameters at NDVI = 1.0
             beta1  =   0.65
          else
             write(*,*) 'ERROR: To apply surface reflectance ratio constraint ' // &
                  'we need 0.67, 0.87 and 1.6/2.2 micron channels in the state vector'
             stop
          end if          
       end if

       !write(*,*) Spixel%Surface%Rs(su_sc%i067), SPixel%Surface%Rs(su_sc%i087)
       !write(*,*) SPixel%Surface%Rs(su_sc%i087) - Spixel%Surface%Rs(su_sc%i067), SPixel%Surface%Rs(su_sc%i087) + Spixel%Surface%Rs(su_sc%i067), ndvi
       !stop
       ! Interpolate to get the alpha and beta values for this NDVI
       alpha = (alpha1 - alpha0)*NDVI + alpha0
       beta  = (beta1 - beta0)*NDVI + beta0
       ! Update cost with resulting increment
       Rsdiff = beta * Spixel%Surface%Rs(su_sc%iNIR) - SPixel%Surface%Rs(su_sc%i067)
       su_sc%deltaJ = su_sc%deltaJ + alpha * Rsdiff**2

       ! Calculate the Jacobian wrt to this constraint - wrt surface reflectance
       ! Note that we ignore the dependence through the NDVI test at the moment.
       ! Hopefully the NDVI should be relatively independant of aerosol
       dJ_dRsNIR = 2.0 * alpha * beta * Rsdiff 
       dJ_dRs067 = -2.0 * alpha * Rsdiff

       ! Combine with surface reflectance derivatives to give derivatives wrt to
       ! state parameters
       su_sc%dJ_dx(ITau,1) = su_sc%dJ_dx(ITau,1) + &
            dJ_dRsNIR * d_Rs(su_sc%iNIR,ITau) + dJ_dRs067 * d_Rs(su_sc%i067,ITau)
       su_sc%dJ_dx(IRe,1)  = su_sc%dJ_dx(IRe,1) +  &
            dJ_dRsNIR * d_Rs(su_sc%iNIR,IRe) + dJ_dRs067 * d_Rs(su_sc%i067,IRe)
       su_sc%dJ_dx(ISv,1)  = su_sc%dJ_dx(ISv,1) +  &
            dJ_dRsNIR * d_Rs(su_sc%iNIR,ISv) + dJ_dRs067 * d_Rs(su_sc%i067,ISv)
       su_sc%dJ_dx(IPv,1)  = su_sc%dJ_dx(IPv,1) +  &
            dJ_dRsNIR * d_Rs(su_sc%iNIR,IPv) + dJ_dRs067 * d_Rs(su_sc%i067,IPv)
       su_sc%dJ_dx(IGv,1)  = su_sc%dJ_dx(IGv,1) +  &
            dJ_dRsNIR * d_Rs(su_sc%iNIR,IGv) + dJ_dRs067 * d_Rs(su_sc%i067,IGv)
    end if
  end subroutine su_constraints
  
end module su_constraints_m
