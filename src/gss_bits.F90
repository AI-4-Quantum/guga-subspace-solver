!> Bit representation of determinants and CSFs (replaces NECI's bit_rep_data, bit_reps and
!> the parts of DetBitOps the solver uses).
!>
!> Copyright (c) 2026 Werner Dobrautz (modifications and new code), GNU GPL v3.
!> This file is part of guga-subspace-solver (GPL-3, see LICENSE and NOTICE).
!>
!> A bit string ilut(0:nifd) holds one bit per spin orbital: spin orbital k is bit
!> mod(k-1, 64) of word (k-1)/64, i.e. spatial orbital p uses bits 2p-2 (beta, spin orbital
!> 2p-1) and 2p-1 (alpha, spin orbital 2p). For a CSF the two bits encode the GUGA step value
!> d_p = (beta bit) + 2 (alpha bit): 0 empty, 1 (u), 2 (d), 3 doubly occupied, as in NECI.
!> MaskBeta / MaskAlpha are NECI's masks of the beta and alpha bits.
module gss_bits
    use gss_constants, only: n_int, bits_n_int
    implicit none
    private
    public :: nifd, niftot, MaskAlpha, MaskBeta, init_bits, EncodeBitDet, decode_bit_det, &
              DetBitEQ, FindBitExcitLevel, count_open_orbs

    !> Last word index of a bit string; niftot = nifd (no sign or flag words here).
    integer :: nifd = 0, niftot = 0
    integer(n_int), parameter :: MaskBeta = 6148914691236517205_n_int
    integer(n_int), parameter :: MaskAlpha = ishft(MaskBeta, 1)

contains

    subroutine init_bits(n_basis)
        integer, intent(in) :: n_basis
        nifd = (n_basis - 1) / bits_n_int
        niftot = nifd
    end subroutine init_bits

    !> Bit string of the spin orbitals nI.
    pure subroutine EncodeBitDet(nI, ilut)
        integer, intent(in) :: nI(:)
        integer(n_int), intent(out) :: ilut(0:nifd)
        integer :: i, pos
        ilut = 0_n_int
        do i = 1, size(nI)
            pos = (nI(i) - 1) / bits_n_int
            ilut(pos) = ibset(ilut(pos), mod(nI(i) - 1, bits_n_int))
        end do
    end subroutine EncodeBitDet

    !> Occupied spin orbitals of a bit string in ascending order.
    pure subroutine decode_bit_det(nI, ilut)
        integer, intent(out) :: nI(:)
        integer(n_int), intent(in) :: ilut(0:nifd)
        integer :: i, j, elec
        integer(n_int) :: w
        elec = 0
        do i = 0, nifd
            w = ilut(i)
            do while (w /= 0_n_int)
                j = trailz(w)
                elec = elec + 1
                nI(elec) = bits_n_int * i + j + 1
                w = ibclr(w, j)
            end do
        end do
    end subroutine decode_bit_det

    pure logical function DetBitEQ(iLutI, iLutJ)
        integer(n_int), intent(in) :: iLutI(0:nifd), iLutJ(0:nifd)
        DetBitEQ = all(iLutI(0:nifd) == iLutJ(0:nifd))
    end function DetBitEQ

    !> Number of spin orbitals in which two determinants differ (excitation level).
    pure integer function FindBitExcitLevel(iLutI, iLutJ)
        integer(n_int), intent(in) :: iLutI(0:nifd), iLutJ(0:nifd)
        FindBitExcitLevel = sum(popcnt(ieor(iLutI(0:nifd), iLutJ(0:nifd)))) / 2
    end function FindBitExcitLevel

    !> Number of singly occupied spatial orbitals.
    pure integer function count_open_orbs(iLut)
        integer(n_int), intent(in) :: iLut(0:nifd)
        integer(n_int) :: alpha(0:nifd), beta(0:nifd)
        alpha = iand(iLut, MaskAlpha)
        beta = iand(iLut, MaskBeta)
        alpha = ishft(alpha, -1)
        alpha = ieor(alpha, beta)
        count_open_orbs = sum(popcnt(alpha))
    end function count_open_orbs

end module gss_bits
