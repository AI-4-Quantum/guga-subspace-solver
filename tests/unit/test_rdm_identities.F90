!> Unit test: identities of the packed RDMs (DMAT, PSMAT, PAMAT) of subspace eigenstates.
!>
!> For random Hamiltonians (positive semidefinite two-electron integrals, no symmetry), full
!> and truncated configuration lists, several spins and roots, in the CSF basis and in the
!> determinant basis, the unpacked spin-free RDMs satisfy
!>   tr D = N,   sum_r G(p,q,r,r) = (N-1) D(p,q),
!>   ecore + sum h D + 1/2 sum (pq|rs) G = eigenvalue,
!> to 1e-10 (energy 1e-9). In the CSF basis the output 2-RDM is normalised to its trace and
!> DMAT is its partial trace (as in NECI), so there the first two hold by construction; the
!> test therefore also checks that the trace of the accumulated 2-RDM before normalisation
!> is N(N-1) (last_rdm2_trace). In the determinant basis D and G are accumulated separately.
module rdm_identity_checks
    use gss_constants, only: dp, n_int, int64
    use guga_subspace_solver, only: guga_subspace_init, generate_csfs_from_configurations, &
                                    solve_subspace_states, compute_subspace_molcas_rdms, &
                                    compute_det_subspace_molcas_rdms, subspace_use_determinants, &
                                    determinant_ilut
    use gss_bits, only: niftot
    use guga_rdm, only: last_rdm2_trace
    implicit none

    integer :: n_fail = 0, n_checks = 0
    integer(int64) :: seed = 12345_int64
    real(dp), allocatable :: h1(:, :), eri(:, :, :, :)
    real(dp) :: ecore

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

    real(dp) function uniform()
        seed = ieor(seed, ishft(seed, 13))
        seed = ieor(seed, ishft(seed, -7))
        seed = ieor(seed, ishft(seed, 17))
        uniform = 2.0_dp * real(modulo(seed, 1000003_int64), dp) / 1000003.0_dp - 1.0_dp
    end function uniform

    subroutine random_hamiltonian(n)
        integer, intent(in) :: n
        real(dp), allocatable :: b(:, :, :)
        integer :: p, q, r, s, l, nl
        if (allocated(h1)) deallocate(h1, eri)
        allocate(h1(n, n), eri(n, n, n, n), source=0.0_dp)
        do p = 1, n
            h1(p, p) = -2.0_dp + 0.45_dp * p + 0.1_dp * uniform()
            do q = 1, p - 1
                h1(p, q) = 0.15_dp * uniform()
                h1(q, p) = h1(p, q)
            end do
        end do
        nl = n * (n + 1) / 2
        allocate(b(n, n, nl))
        do l = 1, nl
            do p = 1, n
                do q = 1, p
                    b(p, q, l) = merge(0.35_dp, 0.12_dp, p == q) * uniform()
                    b(q, p, l) = b(p, q, l)
                end do
            end do
        end do
        do s = 1, n
            do r = 1, n
                do q = 1, n
                    do p = 1, n
                        eri(p, q, r, s) = sum(b(p, q, :) * b(r, s, :))
                    end do
                end do
            end do
        end do
        ecore = 0.75_dp
    end subroutine random_hamiltonian

    !> All configurations of nel electrons in n orbitals; keep (> 0) of them chosen at random.
    function configurations(n, nel, keep) result(confs)
        integer, intent(in) :: n, nel, keep
        integer, allocatable :: confs(:, :), all_(:, :), cur(:)
        logical, allocatable :: take(:)
        integer :: nconf, k
        allocate(all_(n, 3**n), cur(n))
        nconf = 0
        call enumerate(1, 0)
        if (keep <= 0 .or. keep >= nconf) then
            confs = all_(:, 1:nconf)
            return
        end if
        allocate(take(nconf), source=.false.)
        do while (count(take) < keep)
            k = 1 + int((uniform() + 1.0_dp) / 2.0_dp * nconf)
            take(min(k, nconf)) = .true.
        end do
        confs = all_(:, pack([(k, k=1, nconf)], take))
    contains
        recursive subroutine enumerate(p, m)
            integer, intent(in) :: p, m
            integer :: o
            if (p > n) then
                if (m == nel) then
                    nconf = nconf + 1
                    all_(:, nconf) = cur
                end if
                return
            end if
            do o = 0, 2
                if (m + o > nel) exit
                cur(p) = o
                call enumerate(p + 1, m + o)
            end do
        end subroutine enumerate
    end function configurations

    !> Spin-free RDMs (PySCF convention) from the packed OpenMolcas arrays.
    subroutine unpack(n, dmat, psmat, pamat, d1, d2)
        integer, intent(in) :: n
        real(dp), intent(in) :: dmat(:), psmat(:), pamat(:)
        real(dp), allocatable, intent(out) :: d1(:, :), d2(:, :, :, :)
        integer :: p, q, r, s, t, u, v, x, k
        allocate(d1(n, n), d2(n, n, n, n))
        do q = 1, n
            do p = 1, n
                d1(p, q) = dmat(itri(p, q))
            end do
        end do
        do s = 1, n
            do r = 1, n
                do q = 1, n
                    do p = 1, n
                        ! G(pq,rs) = G(rs,pq): larger pair first; G(pq,rs) = G(qp,sr): t >= u
                        if (itri(p, q) >= itri(r, s)) then
                            t = p; u = q; v = r; x = s
                        else
                            t = r; u = s; v = p; x = q
                        end if
                        if (t < u) then
                            k = t; t = u; u = k
                            k = v; v = x; x = k
                        end if
                        k = itri(itri(t, u), itri(v, x))
                        if (v == x) then
                            d2(p, q, r, s) = 2.0_dp * psmat(k)
                        else if (v > x) then
                            d2(p, q, r, s) = psmat(k) + pamat(k)
                        else
                            d2(p, q, r, s) = psmat(k) - pamat(k)
                        end if
                    end do
                end do
            end do
        end do
    end subroutine unpack

    pure integer function itri(p, q)
        integer, intent(in) :: p, q
        itri = max(p, q) * (max(p, q) - 1) / 2 + min(p, q)
    end function itri

    subroutine check_rdms(tag, n, nel, energy, dmat, psmat, pamat)
        character(*), intent(in) :: tag
        integer, intent(in) :: n, nel
        real(dp), intent(in) :: energy, dmat(:), psmat(:), pamat(:)
        real(dp), allocatable :: d1(:, :), d2(:, :, :, :)
        real(dp) :: tr, dev_contr, e_rdm
        integer :: p, q, r, s
        call unpack(n, dmat, psmat, pamat, d1, d2)
        tr = 0.0_dp
        do p = 1, n
            tr = tr + d1(p, p)
        end do
        dev_contr = 0.0_dp
        do q = 1, n
            do p = 1, n
                dev_contr = max(dev_contr, abs(sum([(d2(p, q, r, r), r=1, n)]) - (nel - 1) * d1(p, q)))
            end do
        end do
        e_rdm = ecore + sum(h1 * d1)
        do s = 1, n
            do r = 1, n
                do q = 1, n
                    do p = 1, n
                        e_rdm = e_rdm + 0.5_dp * eri(p, q, r, s) * d2(p, q, r, s)
                    end do
                end do
            end do
        end do
        call check(abs(tr - nel) < 1e-10_dp, 'tr D = N: '//tag)
        call check(dev_contr < 1e-10_dp, 'sum_r G(p,q,r,r) = (N-1) D(p,q): '//tag)
        call check(abs(e_rdm - energy) < 1e-9_dp, 'energy from the RDMs: '//tag)
        write(*, '(a, 3es10.2)') 'rdm identities '//tag//': |trD-N|, contraction, |E_rdm-E| =', &
            abs(tr - nel), dev_contr, abs(e_rdm - energy)
    end subroutine check_rdms

    subroutine run_csf(n, nel, stot, keep, nroots, dense_limit)
        integer, intent(in) :: n, nel, stot, keep, nroots, dense_limit
        integer, allocatable :: confs(:, :), conf_of(:)
        integer(n_int), allocatable :: iluts(:, :)
        real(dp), allocatable :: energies(:), vecs(:, :), dmat(:), psmat(:), pamat(:)
        integer :: k
        character(len=80) :: tag
        call random_hamiltonian(n)
        call guga_subspace_init(n, nel, stot, h1, eri, ecore)
        confs = configurations(n, nel, keep)
        call generate_csfs_from_configurations(confs, stot, iluts, conf_of)
        call solve_subspace_states(iluts, conf_of, confs, nroots, energies, vecs, dense_limit=dense_limit, &
                                   tolerance=1e-11_dp)
        do k = 1, nroots
            write(tag, '(a, 4(i0, a))') 'csf norb=', n, ' nel=', nel, ' 2S=', stot, ' root ', k, ''
            vecs(:, k) = vecs(:, k) / norm2(vecs(:, k))
            call compute_subspace_molcas_rdms(iluts, conf_of, confs, vecs(:, k), dmat, psmat, pamat)
            call check(abs(last_rdm2_trace - nel * (nel - 1)) < 1e-10_dp, '2-RDM trace before normalisation: '//trim(tag))
            write(*, '(a, es10.2)') 'rdm identities '//trim(tag)//': |tr G - N(N-1)| before normalisation =', &
                abs(last_rdm2_trace - nel * (nel - 1))
            call check_rdms(trim(tag), n, nel, energies(k), dmat, psmat, pamat)
        end do
    end subroutine run_csf

    subroutine run_sd(n, nel, ms2, keep, nroots)
        integer, intent(in) :: n, nel, ms2, keep, nroots
        integer, allocatable :: confs(:, :), conf_of(:), oa(:), ob(:)
        integer(n_int), allocatable :: iluts(:, :)
        real(dp), allocatable :: energies(:), vecs(:, :), dmat(:), psmat(:), pamat(:)
        integer :: a, k, ndet, mask, p, na
        character(len=80) :: tag
        call random_hamiltonian(n)
        call guga_subspace_init(n, nel, ms2, h1, eri, ecore)
        call subspace_use_determinants()
        confs = configurations(n, nel, keep)
        na = (nel + ms2) / 2
        allocate(iluts(0:niftot, 100000), conf_of(100000), oa(n), ob(n))
        ndet = 0
        ! all determinants with M_s = ms2/2 of each configuration (contiguous)
        do a = 1, size(confs, 2)
            do mask = 0, 2**n - 1
                oa = 0
                do p = 1, n
                    if (confs(p, a) == 2) oa(p) = 1
                    if (confs(p, a) == 1 .and. btest(mask, p - 1)) oa(p) = 1
                    if (confs(p, a) /= 1 .and. btest(mask, p - 1)) oa(p) = -9
                end do
                if (any(oa < 0) .or. sum(oa) /= na) cycle
                ob = confs(:, a) - oa
                ndet = ndet + 1
                call determinant_ilut(oa, ob, iluts(:, ndet))
                conf_of(ndet) = a
            end do
        end do
        iluts = iluts(:, 1:ndet)
        conf_of = conf_of(1:ndet)
        call solve_subspace_states(iluts, conf_of, confs, nroots, energies, vecs, dense_limit=0, tolerance=1e-11_dp)
        do k = 1, nroots
            write(tag, '(a, 4(i0, a))') 'sd norb=', n, ' nel=', nel, ' 2Ms=', ms2, ' root ', k, ''
            vecs(:, k) = vecs(:, k) / norm2(vecs(:, k))
            call compute_det_subspace_molcas_rdms(iluts, conf_of, confs, vecs(:, k), dmat, psmat, pamat)
            call check_rdms(trim(tag), n, nel, energies(k), dmat, psmat, pamat)
        end do
    end subroutine run_sd

end module rdm_identity_checks

program test_rdm_identities
    use rdm_identity_checks
    implicit none

    ! CSF basis: (norb, nel, 2S, number of configurations kept (0: all), roots, dense limit)
    call run_csf(6, 6, 0, 0, 3, 0)
    call run_csf(6, 6, 2, 0, 2, 200)
    call run_csf(6, 5, 1, 0, 2, 0)
    call run_csf(7, 6, 4, 0, 1, 0)
    call run_csf(7, 7, 3, 60, 2, 0)
    call run_csf(8, 8, 0, 150, 2, 0)
    call run_csf(8, 6, 2, 120, 2, 200)
    call run_csf(8, 8, 8, 0, 1, 200)
    ! determinant basis: (norb, nel, 2 M_s, configurations kept (0: all), roots)
    call run_sd(6, 6, 0, 0, 2)
    call run_sd(6, 5, 1, 40, 2)
    call run_sd(7, 6, 2, 60, 1)

    write(*, '(a, i0, a, i0)') 'test_rdm_identities: checks ', n_checks, ', failures ', n_fail
    if (n_fail > 0) error stop 1

end program test_rdm_identities
