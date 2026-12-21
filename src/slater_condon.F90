!> Slater-Condon rules for the determinant basis (`basis sd`).
!>
!> Copyright (c) 2026 Werner Dobrautz (modifications and new code), GNU GPL v3.
!> This file is part of guga-subspace-solver (GPL-3, see LICENSE and NOTICE). The kernels and
!> the parity follow NECI's src/sltcnd.fpp (sltcnd_0_base, sltcnd_1_kernel, sltcnd_2_kernel)
!> and GetBitExcitation in src/DetBitOps.F90 (GNU GPL v3, Copyright (c) 2013, Ali Alavi and
!> the NECI contributors) for the non-relativistic, non-transcorrelated case, so that the
!> matrix elements and their signs are those of NECI's determinant mode.
!>
!> Phase convention: a determinant is the product of its creators in ascending spin-orbital
!> order (2p-1 beta, 2p alpha).
module slater_condon
    use gss_constants, only: dp, n_int, bits_n_int
    use gss_system, only: nEl, ECore, get_umat_el, GetTMatEl
    use gss_bits, only: nifd, FindBitExcitLevel
    implicit none
    private
    public :: det_matel

contains

    !> <D_I|H|D_J> (core energy included on the diagonal; zero beyond double excitations).
    function det_matel(nI, ilutI, ilutJ) result(hel)
        integer, intent(in) :: nI(nEl)
        integer(n_int), intent(in) :: ilutI(0:nifd), ilutJ(0:nifd)
        real(dp) :: hel
        integer :: ic, ex(2, 2)
        logical :: odd
        ic = FindBitExcitLevel(ilutI, ilutJ)
        select case (ic)
        case (0)
            hel = sltcnd_0(nI) + ECore
        case (1)
            call bit_excitation(ilutI, ilutJ, 1, ex, odd)
            hel = sltcnd_1(nI, ex(:, 1))
            if (odd) hel = -hel
        case (2)
            call bit_excitation(ilutI, ilutJ, 2, ex, odd)
            hel = sltcnd_2(ex)
            if (odd) hel = -hel
        case default
            hel = 0.0_dp
        end select
    end function det_matel

    !> Orbitals of I not in J (ex(1,:)) and of J not in I (ex(2,:)), ascending, and the parity of
    !> the permutation (NECI's GetBitExcitation: perm = sum of the positions of the removed
    !> orbitals among the electrons of I plus those of the added ones among the electrons of J).
    pure subroutine bit_excitation(ilutI, ilutJ, max_excit, ex, odd)
        integer(n_int), intent(in) :: ilutI(0:nifd), ilutJ(0:nifd)
        integer, intent(in) :: max_excit
        integer, intent(out) :: ex(2, 2)
        logical, intent(out) :: odd
        integer :: i, j, iexcit1, iexcit2, iel1, iel2, perm
        logical :: testI, testJ
        ex = 0
        iexcit1 = 0
        iexcit2 = 0
        iel1 = 0
        iel2 = 0
        perm = 0
        do i = 0, nifd
            if (ilutI(i) == ilutJ(i)) then
                if (iexcit1 /= iexcit2) then
                    iel1 = iel1 + popcnt(ilutI(i))
                    iel2 = iel2 + popcnt(ilutI(i))
                end if
                cycle
            end if
            do j = 0, bits_n_int - 1
                testI = btest(ilutI(i), j)
                testJ = btest(ilutJ(i), j)
                if (testJ) iel2 = iel2 + 1
                if (testI) then
                    iel1 = iel1 + 1
                    if (.not. testJ) then
                        iexcit1 = iexcit1 + 1
                        ex(1, iexcit1) = i * bits_n_int + j + 1
                        perm = perm + iel1
                    end if
                else if (testJ) then
                    iexcit2 = iexcit2 + 1
                    ex(2, iexcit2) = i * bits_n_int + j + 1
                    perm = perm + iel2
                end if
                if (iexcit1 == max_excit .and. iexcit2 == max_excit) exit
            end do
            if (iexcit1 == max_excit .and. iexcit2 == max_excit) exit
        end do
        odd = mod(perm, 2) == 1
    end subroutine bit_excitation

    pure function sltcnd_0(nI) result(hel)
        integer, intent(in) :: nI(nEl)
        real(dp) :: hel, hel_sing, hel_doub, hel_tmp, row
        integer :: id(nEl), i, j
        hel_sing = sum(GetTMatEl(nI, nI))
        id = (nI + 1) / 2
        hel_doub = 0.0_dp
        do i = 1, nEl - 1
            row = 0.0_dp
            do j = i + 1, nEl
                row = row + get_umat_el(id(i), id(j), id(i), id(j))
            end do
            hel_doub = hel_doub + row
        end do
        hel_tmp = 0.0_dp
        do i = 1, nEl - 1
            do j = i + 1, nEl
                if (mod(nI(i), 2) == mod(nI(j), 2)) hel_tmp = hel_tmp - get_umat_el(id(i), id(j), id(j), id(i))
            end do
        end do
        hel = hel_doub + hel_tmp + hel_sing
    end function sltcnd_0

    !> Single excitation ex(1) (in I) -> ex(2) (in J), without the parity.
    pure function sltcnd_1(nI, ex) result(hel)
        integer, intent(in) :: nI(nEl), ex(2)
        real(dp) :: hel
        integer :: i, id, id_ex(2)
        id_ex = (ex + 1) / 2
        hel = 0.0_dp
        if (mod(ex(1), 2) == mod(ex(2), 2)) then
            do i = 1, nEl
                if (ex(1) /= nI(i)) then
                    id = (nI(i) + 1) / 2
                    hel = hel + get_umat_el(id_ex(1), id, id_ex(2), id)
                end if
            end do
            do i = 1, nEl
                if (ex(1) /= nI(i)) then
                    if (mod(ex(1), 2) == mod(nI(i), 2)) then
                        id = (nI(i) + 1) / 2
                        hel = hel - get_umat_el(id_ex(1), id, id, id_ex(2))
                    end if
                end if
            end do
        end if
        hel = hel + GetTMatEl(ex(1), ex(2))
    end function sltcnd_1

    !> Double excitation ex(1,:) (in I) -> ex(2,:) (in J), without the parity.
    pure function sltcnd_2(ex) result(hel)
        integer, intent(in) :: ex(2, 2)
        real(dp) :: hel
        integer :: id(2, 2)
        id = (ex + 1) / 2
        if (mod(ex(1, 1), 2) == mod(ex(2, 1), 2) .and. mod(ex(1, 2), 2) == mod(ex(2, 2), 2)) then
            hel = get_umat_el(id(1, 1), id(1, 2), id(2, 1), id(2, 2))
        else
            hel = 0.0_dp
        end if
        if (mod(ex(1, 1), 2) == mod(ex(2, 2), 2) .and. mod(ex(1, 2), 2) == mod(ex(2, 1), 2)) then
            hel = hel - get_umat_el(id(1, 1), id(1, 2), id(2, 2), id(2, 1))
        end if
    end function sltcnd_2

end module slater_condon
