!> Small utilities replacing the parts of NECI's util_mod, basic_float_math and
!> error_handling_neci that the GUGA code uses.
!>
!> Copyright (c) 2026 Werner Dobrautz (modifications and new code), GNU GPL v3.
!> This file is part of guga-subspace-solver (GPL-3, see LICENSE and NOTICE).
!> near_zero, isclose, .isclose. and EnumBase_t follow NECI's definitions exactly
!> (NECI, src/lib/basic_float_math.fpp and src/lib/util_mod.fpp, GPL-3,
!> Copyright (c) 2013, Ali Alavi and the NECI contributors).
module gss_util
    use gss_constants, only: dp, EPS, stdout, stderr
    implicit none
    private
    public :: stop_all, near_zero, isclose, operator(.isclose.), operator(.div.), EnumBase_t, &
              wall_time

    interface operator(.isclose.)
        module procedure isclose_for_operator
    end interface

    interface operator(.div.)
        module procedure div_int
    end interface

    !> Base of the enumeration types (an integer value with == and /=).
    type, abstract :: EnumBase_t
        integer :: val
    contains
        private
        procedure :: eq_EnumBase_t
        procedure :: neq_EnumBase_t
        generic, public :: operator(==) => eq_EnumBase_t
        generic, public :: operator(/=) => neq_EnumBase_t
    end type

contains

    !> Abort with a message (on stderr, via error stop; exit status 1).
    pure subroutine stop_all(sub_name, error_msg)
        character(*), intent(in) :: sub_name, error_msg
        error stop 'ERROR in '//sub_name//': '//error_msg
    end subroutine stop_all

    !> |a - b| <= max(atol, rtol min(|a|, |b|)), defaults atol = 0, rtol = 1e-9.
    elemental function isclose(a, b, atol, rtol) result(res)
        real(dp), intent(in) :: a, b
        real(dp), intent(in), optional :: atol, rtol
        logical :: res
        real(dp) :: atol_, rtol_
        rtol_ = 1e-9_dp
        if (present(rtol)) rtol_ = rtol
        atol_ = 0._dp
        if (present(atol)) atol_ = atol
        res = abs(a - b) <= max(atol_, rtol_ * min(abs(a), abs(b)))
    end function isclose

    elemental function isclose_for_operator(a, b) result(res)
        real(dp), intent(in) :: a, b
        logical :: res
        res = isclose(a, b, atol=EPS)
    end function isclose_for_operator

    !> |x| <= epsilon (default EPS = 1e-13).
    elemental function near_zero(x, epsilon) result(res)
        real(dp), intent(in) :: x
        real(dp), intent(in), optional :: epsilon
        logical :: res
        real(dp) :: epsilon_
        epsilon_ = EPS
        if (present(epsilon)) epsilon_ = epsilon
        res = isclose(x, 0._dp, atol=epsilon_, rtol=0._dp)
    end function near_zero

    elemental integer function div_int(a, b)
        integer, intent(in) :: a, b
        div_int = a / b
    end function div_int

    elemental logical function eq_EnumBase_t(this, other)
        class(EnumBase_t), intent(in) :: this, other
        eq_EnumBase_t = this%val == other%val
    end function eq_EnumBase_t

    elemental logical function neq_EnumBase_t(this, other)
        class(EnumBase_t), intent(in) :: this, other
        neq_EnumBase_t = this%val /= other%val
    end function neq_EnumBase_t

    !> Wall-clock time in seconds (for the timings in the result file).
    function wall_time() result(t)
        use gss_constants, only: int64
        real(dp) :: t
        integer(int64) :: count, rate
        call system_clock(count, rate)
        t = real(count, dp) / real(rate, dp)
    end function wall_time

end module gss_util
