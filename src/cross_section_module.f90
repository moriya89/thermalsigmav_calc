module cross_section_module
    !
    ! Module for D-T fusion reaction cross section
    ! Cross section data for D-T -> He-4 + n reaction
    !
    implicit none
    private
    public :: sigma_dt, get_cross_section

contains

    !
    ! D-T reaction cross section as a function of center-of-mass energy
    ! Based on empirical fit to experimental data
    ! Reference: Duane et al., Nucl. Fusion 2, 23 (1962)
    !
    real(kind=8) function sigma_dt(E_cm)
        implicit none
        real(kind=8), intent(in) :: E_cm  ! Center-of-mass energy in keV
        real(kind=8) :: E_keV, sigma_barn, sigma_cm2

        E_keV = E_cm

        ! Cross section parameterization for D-T reaction (keV -> barn)
        ! Valid range: 0.1 keV to several MeV
        if (E_keV < 0.1d0) then
            ! Extrapolate for very low energies
            sigma_barn = 1000.d0 * (0.1d0 / E_keV)**2
        else if (E_keV < 1.0d0) then
            ! Low energy region
            sigma_barn = 23.d0 / E_keV - 0.02d0
        else if (E_keV < 50.d0) then
            ! Intermediate energy region - fit to experimental data
            sigma_barn = 67.38d0 / sqrt(E_keV) - 0.0625d0
        else
            ! High energy region
            sigma_barn = 20.d0 / E_keV + 0.0005d0 * E_keV
        end if

        ! Ensure positive cross section
        if (sigma_barn < 0.d0) sigma_barn = 1.d-3

        ! Convert from barn to cm^2 (1 barn = 10^-24 cm^2)
        sigma_cm2 = sigma_barn * 1.d-24

        sigma_dt = sigma_cm2

    end function sigma_dt

    !
    ! Get cross section with error checking
    !
    real(kind=8) function get_cross_section(E_cm)
        implicit none
        real(kind=8), intent(in) :: E_cm

        if (E_cm < 0.d0) then
            write(*,*) "ERROR: Energy must be positive"
            get_cross_section = 0.d0
        else
            get_cross_section = sigma_dt(E_cm)
        end if

    end function get_cross_section

end module cross_section_module
