!> System description and integrals (replaces NECI's SystemData, OneEInts, IntegralsData,
!> UMatCache and the get_umat_el procedure pointer).
!>
!> Copyright (c) 2026 Werner Dobrautz (modifications and new code), GNU GPL v3.
!> This file is part of guga-subspace-solver (GPL-3, see LICENSE and NOTICE).
!>
!> Orbital conventions (as in NECI): spatial orbital p carries the spin orbitals 2p-1 (beta)
!> and 2p (alpha). The Hamiltonian is
!>     H = ecore + sum_pq h1(p,q) E_pq + 1/2 sum_pqrs (pq|rs) e_pqrs
!> with chemists' integrals (pq|rs). The GUGA code reads two-electron integrals in physicists'
!> order through get_umat_el(i,j,k,l) = <ij|kl> = (ik|jl), stored here as a dense array.
module gss_system
    use gss_constants, only: dp
    implicit none
    private
    public :: nEl, nBasis, nSpatOrbs, STOT, ECore, set_system, get_umat_el, GetTMatEl, &
              h1_spatial, umat_phys

    !> Number of electrons, spin orbitals, spatial orbitals; STOT = 2S.
    integer :: nEl = 0, nBasis = 0, nSpatOrbs = 0, STOT = 0
    real(dp) :: ECore = 0.0_dp
    !> One-electron integrals over spatial orbitals.
    real(dp), allocatable :: h1_spatial(:, :)
    !> umat_phys(i,j,k,l) = <ij|kl> = (ik|jl) over spatial orbitals.
    real(dp), allocatable :: umat_phys(:, :, :, :)

contains

    !> Store the system: norb spatial orbitals, nel electrons, 2S = stot, one-electron
    !> integrals h1(p,q), chemists' two-electron integrals eri(p,q,r,s) = (pq|rs), core energy.
    subroutine set_system(norb, nel_, stot_, h1, eri, ecore_)
        integer, intent(in) :: norb, nel_, stot_
        real(dp), intent(in) :: h1(norb, norb), eri(norb, norb, norb, norb), ecore_
        integer :: i, j, k, l

        nEl = nel_
        nSpatOrbs = norb
        nBasis = 2 * norb
        STOT = stot_
        ECore = ecore_
        if (allocated(h1_spatial)) deallocate(h1_spatial)
        if (allocated(umat_phys)) deallocate(umat_phys)
        allocate(h1_spatial, source=h1)
        allocate(umat_phys(norb, norb, norb, norb))
        do l = 1, norb
            do k = 1, norb
                do j = 1, norb
                    do i = 1, norb
                        umat_phys(i, j, k, l) = eri(i, k, j, l)
                    end do
                end do
            end do
        end do
    end subroutine set_system

    !> <ij|kl> = (ik|jl) over spatial orbitals.
    pure function get_umat_el(i, j, k, l) result(hel)
        integer, intent(in) :: i, j, k, l
        real(dp) :: hel
        hel = umat_phys(i, j, k, l)
    end function get_umat_el

    !> One-electron integral between spin orbitals i and j (zero for different spins).
    elemental function GetTMatEl(i, j) result(hel)
        integer, intent(in) :: i, j
        real(dp) :: hel
        if (mod(i, 2) == mod(j, 2)) then
            hel = h1_spatial((i + 1) / 2, (j + 1) / 2)
        else
            hel = 0.0_dp
        end if
    end function GetTMatEl

end module gss_system
