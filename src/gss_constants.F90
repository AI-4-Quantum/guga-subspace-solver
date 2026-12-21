!> Kinds and constants (the subset of NECI's lib/constants.F90 the GUGA code needs).
!>
!> Copyright (c) 2026 Werner Dobrautz (modifications and new code), GNU GPL v3.
!> This file is part of guga-subspace-solver (GPL-3, see LICENSE and NOTICE).
module gss_constants
    use, intrinsic :: iso_fortran_env, only: stdout => output_unit, stderr => error_unit, int32, int64
    implicit none
    private
    public :: sp, dp, int32, int64, n_int, int_rdm, bits_n_int, bni_, bn2_, &
              Root2, OverR2, EPS, stdout, stderr

    integer, parameter :: sp = selected_real_kind(6, 37)
    integer, parameter :: dp = selected_real_kind(15, 307)
    !> Integer kind of the bit strings (determinants and CSFs, two bits per spatial orbital).
    integer, parameter :: n_int = int64
    !> Integer kind of the packed RDM indices of the GUGA code.
    integer, parameter :: int_rdm = int64
    integer, parameter :: bits_n_int = bit_size(0_n_int)
    integer, parameter :: bni_ = bits_n_int
    !> Spatial orbitals per n_int word.
    integer, parameter :: bn2_ = bits_n_int / 2
    real(dp), parameter :: Root2 = sqrt(2._dp)
    real(dp), parameter :: OverR2 = 1.0_dp / Root2
    !> Zero threshold of near_zero and .isclose. (as in NECI).
    real(dp), parameter :: EPS = 1e-13_dp
end module gss_constants
