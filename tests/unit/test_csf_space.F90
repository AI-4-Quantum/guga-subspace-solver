!> Unit test: CSF generation from configurations.
!>
!> * The number of CSFs of total spin S on a configuration with n_o open shells is
!>   f(n_o, S) = (2S+1)/(n_o+1) * binom(n_o+1, n_o/2 - S) (and count_csfs_of_configuration).
!> * Every generated step vector is a valid CSF (b_k >= 0, final b = 2S, N electrons) with
!>   the occupations of its configuration, all are distinct, and their number equals a
!>   brute-force count over all u/d assignments: the set is complete.
!> * On full configuration spaces, with and without an irrep filter, the CSFs of a
!>   configuration are contiguous, conf_of_csf is right, and the total is the Weyl-Paldus
!>   dimension (2S+1)/(n+1) binom(n+1, N/2-S) binom(n+1, N/2+S+1) without filter.
module csf_space_checks
    use gss_constants, only: dp, n_int, int64
    use gss_bits, only: nifd
    use guga_bitRepOps, only: calc_step_vector, is_proper_csf
    use guga_subspace_solver, only: guga_subspace_init, generate_csfs_from_configurations, &
                                    count_csfs_of_configuration, configuration_irrep
    implicit none

    integer :: n_fail = 0, n_checks = 0

contains

    subroutine check(cond, msg)
        logical, intent(in) :: cond
        character(*), intent(in) :: msg
        n_checks = n_checks + 1
        if (.not. cond) then
            n_fail = n_fail + 1
            write(*, '(a)') 'FAIL: '//msg
        end if
    end subroutine check

    !> Zero integrals: only the dimensions matter here.
    subroutine setup(norb_, nel_, stot_)
        integer, intent(in) :: norb_, nel_, stot_
        real(dp), allocatable :: h1(:, :), eri(:, :, :, :)
        allocate(h1(norb_, norb_), eri(norb_, norb_, norb_, norb_), source=0.0_dp)
        call guga_subspace_init(norb_, nel_, stot_, h1, eri, 0.0_dp)
    end subroutine setup

    !> Occupations with open shells, doubles and holes interleaved (2 1 0 1 2 1 ...).
    function interleaved(no, nc, ne) result(o)
        integer, intent(in) :: no, nc, ne
        integer :: o(no + nc + ne), k, a, b, c
        a = 0; b = 0; c = 0
        do k = 1, no + nc + ne
            if (mod(k, 3) == 1 .and. b < nc) then
                o(k) = 2; b = b + 1
            else if (mod(k, 3) == 0 .and. c < ne) then
                o(k) = 0; c = c + 1
            else if (a < no) then
                o(k) = 1; a = a + 1
            else if (b < nc) then
                o(k) = 2; b = b + 1
            else
                o(k) = 0; c = c + 1
            end if
        end do
    end function interleaved

    pure function binom(n, k) result(res)
        integer, intent(in) :: n, k
        integer(int64) :: res
        integer :: i
        res = 0
        if (k < 0 .or. k > n) return
        res = 1
        do i = 1, min(k, n - k)
            res = (res * (n - i + 1)) / i
        end do
    end function binom

    !> f(n_o, S) = (2S+1)/(n_o+1) * binom(n_o+1, n_o/2 - S).
    pure function n_csf_formula(no, stot_) result(f)
        integer, intent(in) :: no, stot_
        integer(int64) :: f
        f = (int(stot_ + 1, int64) * binom(no + 1, (no - stot_) / 2)) / int(no + 1, int64)
    end function n_csf_formula

    !> Brute force: u/d assignments of the open shells with b_k >= 0 and final b = 2S.
    function brute_force_count(no, stot_) result(cnt)
        integer, intent(in) :: no, stot_
        integer(int64) :: cnt
        integer :: mask, k, b
        logical :: ok
        cnt = 0
        do mask = 0, 2**no - 1
            b = 0
            ok = .true.
            do k = 0, no - 1
                if (btest(mask, k)) then
                    b = b - 1
                else
                    b = b + 1
                end if
                if (b < 0) ok = .false.
            end do
            if (ok .and. b == stot_) cnt = cnt + 1
        end do
    end function brute_force_count

    subroutine check_single(occ_, stot_, no)
        integer, intent(in) :: occ_(:, :), stot_, no
        integer(n_int), allocatable :: iluts(:, :)
        integer, allocatable :: conf_of(:), step(:)
        integer :: i, j, n
        character(len=64) :: tag
        logical :: valid, distinct

        write(tag, '(a, i0, a, i0)') 'n_open=', no, ' 2S=', stot_
        call generate_csfs_from_configurations(occ_, stot_, iluts, conf_of)
        n = size(iluts, 2)
        call check(int(n, int64) == n_csf_formula(no, stot_), 'count vs f(n_o,S): '//trim(tag))
        call check(int(n, int64) == count_csfs_of_configuration(no, stot_), 'count vs count_csfs_of_configuration: '//trim(tag))
        call check(int(n, int64) == brute_force_count(no, stot_), 'count vs brute force: '//trim(tag))
        valid = .true.
        do i = 1, n
            step = calc_step_vector(iluts(:, i))
            valid = valid .and. is_proper_csf(step, stot_, sum(occ_(:, 1)))
            valid = valid .and. all(merge(1, merge(2, 0, step == 3), step == 1 .or. step == 2) == occ_(:, 1))
            valid = valid .and. conf_of(i) == 1
        end do
        call check(valid, 'valid step vectors with the configuration occupations: '//trim(tag))
        distinct = .true.
        do i = 1, n
            do j = i + 1, n
                if (all(iluts(0:nifd, i) == iluts(0:nifd, j))) distinct = .false.
            end do
        end do
        call check(distinct, 'distinct CSFs: '//trim(tag))
    end subroutine check_single

    subroutine check_full(norb_, nel_, stot_, orbsym)
        integer, intent(in) :: norb_, nel_, stot_, orbsym(norb_)
        integer, allocatable :: confs(:, :), conf_of(:), cur(:), step(:)
        integer(n_int), allocatable :: iluts(:, :)
        integer :: nconf, irrep, a, i
        integer(int64) :: expected, total
        logical :: ok
        character(len=64) :: tag

        write(tag, '(a, i0, a, i0, a, i0)') 'norb=', norb_, ' nel=', nel_, ' 2S=', stot_
        call setup(norb_, nel_, stot_)
        allocate(confs(norb_, 3**norb_), cur(norb_))
        nconf = 0
        call enumerate(1, 0)
        confs = confs(:, 1:nconf)

        ! no filter: Weyl-Paldus dimension
        call generate_csfs_from_configurations(confs, stot_, iluts, conf_of)
        expected = (int(stot_ + 1, int64) * binom(norb_ + 1, (nel_ - stot_) / 2) &
                    * binom(norb_ + 1, (nel_ + stot_) / 2 + 1)) / int(norb_ + 1, int64)
        call check(int(size(iluts, 2), int64) == expected, 'Weyl-Paldus dimension: '//trim(tag))
        call check_layout('no filter: '//trim(tag))

        ! irrep filter: sum over the irreps is the total, each block holds its irrep only
        total = 0
        do irrep = 0, 7
            call generate_csfs_from_configurations(confs, stot_, iluts, conf_of, orbsym, irrep)
            total = total + size(iluts, 2)
            ok = .true.
            do i = 1, size(iluts, 2)
                if (configuration_irrep(confs(:, conf_of(i)), orbsym) /= irrep) ok = .false.
            end do
            expected = 0
            do a = 1, nconf
                if (configuration_irrep(confs(:, a), orbsym) == irrep) &
                    expected = expected + count_csfs_of_configuration(count(confs(:, a) == 1), stot_)
            end do
            call check(ok .and. int(size(iluts, 2), int64) == expected, 'irrep filter: '//trim(tag))
            call check_layout('irrep filter: '//trim(tag))
        end do
        expected = (int(stot_ + 1, int64) * binom(norb_ + 1, (nel_ - stot_) / 2) &
                    * binom(norb_ + 1, (nel_ + stot_) / 2 + 1)) / int(norb_ + 1, int64)
        call check(total == expected, 'sum over irreps: '//trim(tag))

    contains

        !> CSFs of a configuration contiguous, configurations in input order, step vectors
        !> valid and on the right configuration.
        subroutine check_layout(what)
            character(*), intent(in) :: what
            logical :: good
            integer :: k
            good = .true.
            do k = 1, size(iluts, 2)
                step = calc_step_vector(iluts(:, k))
                good = good .and. is_proper_csf(step, stot_, nel_)
                good = good .and. all(merge(1, merge(2, 0, step == 3), step == 1 .or. step == 2) == confs(:, conf_of(k)))
                if (k > 1) good = good .and. conf_of(k) >= conf_of(k - 1)
            end do
            call check(good, 'layout and validity, '//what)
        end subroutine check_layout

        recursive subroutine enumerate(p, n)
            integer, intent(in) :: p, n
            integer :: k
            if (p > norb_) then
                if (n == nel_) then
                    nconf = nconf + 1
                    confs(:, nconf) = cur
                end if
                return
            end if
            do k = 0, 2
                if (n + k > nel_) exit
                cur(p) = k
                call enumerate(p + 1, n + k)
            end do
        end subroutine enumerate
    end subroutine check_full

end module csf_space_checks

program test_csf_space
    use csf_space_checks
    implicit none

    integer :: n_open, stot, norb, nel, n_closed, n_empty
    integer, allocatable :: occ(:, :)

    ! ---- single configurations: counts, validity, completeness --------------------------
    do n_open = 0, 14
        do stot = mod(n_open, 2), n_open, 2
            n_closed = mod(n_open, 3)
            n_empty = 2 - mod(n_open, 2)
            norb = n_open + n_closed + n_empty
            nel = n_open + 2 * n_closed
            call setup(norb, nel, stot)
            occ = reshape(interleaved(n_open, n_closed, n_empty), [norb, 1])
            call check_single(occ, stot, n_open)
        end do
    end do

    ! ---- full configuration spaces ------------------------------------------------------
    call check_full(6, 6, 0, [1, 2, 1, 3, 4, 1])
    call check_full(6, 6, 2, [1, 2, 1, 3, 4, 1])
    call check_full(6, 6, 4, [1, 2, 1, 3, 4, 1])
    call check_full(6, 6, 6, [1, 2, 1, 3, 4, 1])
    call check_full(7, 5, 1, [1, 1, 2, 1, 3, 2, 4])
    call check_full(7, 5, 3, [1, 1, 2, 1, 3, 2, 4])
    call check_full(8, 8, 0, [1, 2, 3, 4, 5, 6, 7, 8])
    call check_full(8, 8, 4, [1, 2, 3, 4, 5, 6, 7, 8])
    call check_full(10, 10, 0, [1, 1, 1, 2, 3, 5, 5, 5, 6, 7])
    call check_full(10, 10, 2, [1, 1, 1, 2, 3, 5, 5, 5, 6, 7])
    call check_full(10, 9, 5, [1, 1, 1, 2, 3, 5, 5, 5, 6, 7])

    write(*, '(a, i0, a, i0)') 'test_csf_space: checks ', n_checks, ', failures ', n_fail
    if (n_fail > 0) error stop 1

end program test_csf_space
