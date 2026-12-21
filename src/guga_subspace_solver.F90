#include "macros.h"
!> Spin-adapted (GUGA) subspace solver: diagonalise an active-space Hamiltonian in the space
!> of all CSFs of a given total spin built on a user-supplied list of spatial configurations
!> (e.g. from sample-based quantum diagonalisation), and compute exact RDMs of the states.
!>
!> Copyright (c) 2026 Werner Dobrautz (modifications and new code), GNU GPL v3.
!> This file is part of guga-subspace-solver. It is adapted from NECI,
!> src/GUGA/guga_subspace_solver.F90 of the fork github.com/fkfest/NECI, branch
!> feature/guga-subspace-solver, commit 2e887f38f (GNU GPL v3; NECI: Copyright (c) 2013,
!> Ali Alavi and the NECI contributors). Changes: the NECI global state (SystemData,
!> integrals, bit representations, sparse_ham, rdm_spawn_t hash lists, sltcnd pointers) is
!> replaced by the gss_* modules, a CSR sparse matrix and a dense 2-RDM; NECI's own
!> Davidson (perform_davidson) is not included.
!>
!> * guga_subspace_init: store the integrals and set up the GUGA tables.
!> * generate_csfs_from_configurations: all CSFs (step vectors with intermediate spin
!>   b_k >= 0 and final b = 2S) on each spatial configuration.
!> * guga_subspace_matel / build_dense_subspace_hamiltonian: CSF-basis matrix elements.
!> * subspace_use_determinants: switch the builders and the solver to a determinant basis
!>   (Slater-Condon rules) for comparisons on exactly the same footing, e.g. a list of sampled
!>   determinants without forming an alpha x beta product space.
!>
!> Conventions:
!> * occupation vectors occ(norb) contain 0, 1 or 2 electrons per spatial orbital,
!> * h1(p,q) is the one-electron operator in the active space (e.g. inactive Fock),
!> * eri(p,q,r,s) are chemists' integrals (pq|rs),
!> * orbsym are 1-based irrep labels whose product is (i-1) XOR (j-1) (as in OpenMolcas),
!>   the target irrep is 0-based.
module guga_subspace_solver
    use gss_constants, only: dp, n_int, int64, stdout, bits_n_int
    use gss_util, only: stop_all, wall_time
    use gss_system, only: nEl, nBasis, nSpatOrbs, ECore, set_system
    use gss_bits, only: niftot, nifd, init_bits, EncodeBitDet, decode_bit_det, FindBitExcitLevel
    use guga_data, only: init_guga_data_procPtrs, ExcitationInformation_t
    use guga_bitRepOps, only: CSF_Info_t, convert_stepvector_to_nI
    use guga_matrixElements, only: calc_guga_matrix_element
    use guga_rdm, only: rdm2_t, init_rdm2, add_rdm_from_ij_pair_guga_exact, fill_spawn_rdm_diag_guga, &
                        finalise_molcas_rdms
    use slater_condon, only: det_matel

    implicit none

    private
    public :: guga_subspace_init, guga_subspace_reset, generate_csfs_from_configurations, &
              count_csfs_of_configuration, configuration_irrep, csf_ilut_from_stepvector, &
              guga_subspace_matel, build_dense_subspace_hamiltonian, &
              configuration_excitation_level, build_sparse_subspace_hamiltonian, &
              free_sparse_subspace_hamiltonian, solve_subspace_ground_state, &
              compute_subspace_molcas_rdms, compute_det_subspace_molcas_rdms, &
              subspace_use_determinants, determinant_ilut, &
              det_subspace_matel, use_prescreen, solve_subspace_states, &
              davidson_verbose, n_matvec, davidson_block_precond, davidson_olsen, davidson_buffer, wall_time

    logical :: env_ready = .false.
    !> Pre-screen of configuration pairs in the sparse builders (see screen_configuration_pair).
    logical :: use_prescreen = .true.
    !> Print the residuals of restarted_davidson every iteration.
    logical :: davidson_verbose = .false.
    !> Matrix-vector products of the last restarted_davidson call.
    integer :: n_matvec = 0
    !> Davidson preconditioner: exact inverse of (H - theta) on the block of each configuration
    !> (all its CSFs or determinants; blocks above max_precond_block use the diagonal), or the diagonal.
    logical :: davidson_block_precond = .true.
    !> Olsen correction t = M^-1 r - eps M^-1 x with eps = x.M^-1 r / x.M^-1 x.
    logical :: davidson_olsen = .true.
    !> Extra Ritz pairs tracked (not converged) by restarted_davidson; negative: as many as roots.
    integer :: davidson_buffer = -1
    integer, parameter :: max_precond_block = 400
    !> Integrals below this magnitude count as zero in the pre-screen.
    real(dp), parameter :: integral_zero = 1.0e-14_dp
    !> screen_single(p,q) = max(|h_pq|, max_r |(pq|rr)|, max_r |(pr|rq)|); screen_eri = (pq|rs)
    real(dp), allocatable :: screen_single(:, :), screen_eri(:, :, :, :)
    !> Basis of the subspace builders and solver: CSFs (default) or determinants.
    logical :: det_mode = .false.

    !> Matrix elements with smaller magnitude are not stored in the sparse Hamiltonian.
    real(dp), parameter :: sparse_threshold = 1.0e-14_dp

    !> The sparse Hamiltonian (all elements of each row, both triangles, in CSR format) and its
    !> diagonal; diag_pos(i) is the position of the diagonal element of row i in vals.
    integer(int64), allocatable :: row_ptr(:)
    integer, allocatable :: cols(:)
    real(dp), allocatable :: vals(:), hamil_diag(:)
    integer(int64), allocatable :: diag_pos(:)

    !> CSF index ranges per configuration (CSFs of a configuration are contiguous) and two
    !> occupation bit strings per configuration (occ >= 1, occ == 2) for the pair pre-screen:
    !> sum |occ_a - occ_b| = popcnt(xor of the first) + popcnt(xor of the second).
    type :: subspace_layout_t
        integer, allocatable :: first(:), last(:), act(:)
        integer(int64), allocatable :: single_bits(:, :), double_bits(:, :)
    end type subspace_layout_t

contains

    !> Set up the state for matrix elements of
    !> H = ecore + sum_pq h1(p,q) E_pq + 1/2 sum_pqrs eri(p,q,r,s) e_pqrs.
    subroutine guga_subspace_init(norb, nel_, stot_, h1, eri, ecore_)
        integer, intent(in) :: norb, nel_, stot_
        real(dp), intent(in) :: h1(norb, norb), eri(norb, norb, norb, norb), ecore_
        integer :: p, q, r

        if (env_ready) call guga_subspace_reset()
        det_mode = .false.

        call set_system(norb, nel_, stot_, h1, eri, ecore_)
        call init_bits(nBasis)

        ! integral bounds for the configuration-pair pre-screen
        if (allocated(screen_single)) deallocate(screen_single, screen_eri)
        allocate(screen_eri, source=eri)
        allocate(screen_single(norb, norb))
        do q = 1, norb
            do p = 1, norb
                screen_single(p, q) = abs(h1(p, q))
                do r = 1, norb
                    screen_single(p, q) = max(screen_single(p, q), abs(eri(p, q, r, r)), abs(eri(p, r, r, q)))
                end do
            end do
        end do

        call init_guga_data_procPtrs()

        env_ready = .true.
    end subroutine guga_subspace_init

    subroutine guga_subspace_reset()
        if (allocated(screen_single)) deallocate(screen_single, screen_eri)
        env_ready = .false.
    end subroutine guga_subspace_reset

    !> Switch to a determinant basis (after guga_subspace_init): Slater-Condon matrix elements
    !> from the same integrals.
    subroutine subspace_use_determinants()
        if (.not. env_ready) call stop_all('subspace_use_determinants', 'call guga_subspace_init first')
        det_mode = .true.
    end subroutine subspace_use_determinants

    !> Bit representation of the determinant with alpha / beta occupations occ_a, occ_b (0/1).
    subroutine determinant_ilut(occ_a, occ_b, ilut)
        integer, intent(in) :: occ_a(:), occ_b(:)
        integer(n_int), intent(out) :: ilut(0:niftot)
        integer :: nI(nEl), p, k
        k = 0
        do p = 1, size(occ_a)
            if (occ_b(p) == 1) then
                k = k + 1
                nI(k) = 2 * p - 1
            end if
            if (occ_a(p) == 1) then
                k = k + 1
                nI(k) = 2 * p
            end if
        end do
        if (k /= nEl) call stop_all('determinant_ilut', 'wrong number of electrons')
        ilut = 0_n_int
        call EncodeBitDet(nI, ilut)
    end subroutine determinant_ilut

    !> <D_I|H|D_J> by the Slater-Condon rules (zero beyond double excitations).
    function det_subspace_matel(nI, ilutI, ilutJ) result(hel)
        integer, intent(in) :: nI(nEl)
        integer(n_int), intent(in) :: ilutI(0:niftot), ilutJ(0:niftot)
        real(dp) :: hel
        hel = det_matel(nI, ilutI, ilutJ)
    end function det_subspace_matel

    !> Irrep (0-based) of a spatial configuration: XOR of (orbsym - 1) over singly occupied orbitals.
    pure function configuration_irrep(occ, orbsym) result(irrep)
        integer, intent(in) :: occ(:), orbsym(:)
        integer :: irrep, p
        irrep = 0
        do p = 1, size(occ)
            if (occ(p) == 1) irrep = ieor(irrep, orbsym(p) - 1)
        end do
    end function configuration_irrep

    !> Number of CSFs with total spin S (stot = 2S) on a configuration with n_open singly
    !> occupied orbitals: C(n, n/2 - S) - C(n, n/2 - S - 1).
    pure function count_csfs_of_configuration(n_open, stot_) result(n)
        integer, intent(in) :: n_open, stot_
        integer(int64) :: n
        integer :: n_down
        n = 0
        if (stot_ > n_open .or. mod(n_open - stot_, 2) /= 0) return
        n_down = (n_open - stot_) / 2
        n = binom(n_open, n_down) - binom(n_open, n_down - 1)
    end function count_csfs_of_configuration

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

    !> All CSFs (as NECI iluts) of total spin S on the given configurations, optionally
    !> restricted to configurations of irrep `irrep` (0-based). CSFs of one configuration are
    !> contiguous and in lexical order of their open-shell step sequence (u = 1 before d = 2).
    subroutine generate_csfs_from_configurations(occ, stot_, ilut_list, conf_of_csf, orbsym, irrep)
        integer, intent(in) :: occ(:, :), stot_
        integer(n_int), allocatable, intent(out) :: ilut_list(:, :)
        integer, allocatable, intent(out) :: conf_of_csf(:)
        integer, intent(in), optional :: orbsym(:), irrep
        character(*), parameter :: this_routine = 'generate_csfs_from_configurations'
        integer :: norb, nconf, iconf, n_open, ncsf, counter, k
        integer(int64) :: n_total
        integer, allocatable :: open_orbs(:), step(:)
        logical, allocatable :: keep(:)

        norb = size(occ, 1)
        nconf = size(occ, 2)
        if (norb /= nSpatOrbs) call stop_all(this_routine, 'configuration length /= number of orbitals')
        if (present(orbsym) .neqv. present(irrep)) call stop_all(this_routine, 'orbsym and irrep go together')

        allocate(keep(nconf))
        n_total = 0
        do iconf = 1, nconf
            if (any(occ(:, iconf) < 0 .or. occ(:, iconf) > 2)) call stop_all(this_routine, 'occupation not in 0..2')
            if (sum(occ(:, iconf)) /= nEl) call stop_all(this_routine, 'configuration with wrong electron number')
            keep(iconf) = .true.
            if (present(irrep)) keep(iconf) = configuration_irrep(occ(:, iconf), orbsym) == irrep
            if (keep(iconf)) n_total = n_total + count_csfs_of_configuration(count(occ(:, iconf) == 1), stot_)
        end do
        if (n_total > huge(ncsf)) call stop_all(this_routine, 'too many CSFs for default integers')
        ncsf = int(n_total)

        allocate(ilut_list(0:niftot, ncsf), conf_of_csf(ncsf))
        allocate(step(norb))
        counter = 0
        do iconf = 1, nconf
            if (.not. keep(iconf)) cycle
            open_orbs = pack([(k, k=1, norb)], occ(:, iconf) == 1)
            n_open = size(open_orbs)
            where (occ(:, iconf) == 2)
                step = 3
            elsewhere
                step = 0
            end where
            call add_couplings(1, 0)
        end do
        if (counter /= ncsf) call stop_all(this_routine, 'CSF count mismatch')

    contains

        !> Assign u/d to open orbital k with current intermediate 2S value b.
        recursive subroutine add_couplings(k, b)
            integer, intent(in) :: k, b
            integer :: n_left
            n_left = n_open - k + 1
            if (k > n_open) then
                if (b == stot_) then
                    counter = counter + 1
                    call csf_ilut_from_stepvector(step, ilut_list(:, counter))
                    conf_of_csf(counter) = iconf
                end if
                return
            end if
            ! prune: the final value 2S must stay reachable
            if (abs(b - stot_) > n_left) return
            step(open_orbs(k)) = 1
            call add_couplings(k + 1, b + 1)
            if (b > 0) then
                step(open_orbs(k)) = 2
                call add_couplings(k + 1, b - 1)
            end if
        end subroutine add_couplings
    end subroutine generate_csfs_from_configurations

    !> Step vector (0,1,2,3 per spatial orbital) -> NECI ilut (step 1 = beta bit, step 2 = alpha bit).
    pure subroutine csf_ilut_from_stepvector(step, ilut)
        integer, intent(in) :: step(:)
        integer(n_int), intent(out) :: ilut(0:niftot)
        call EncodeBitDet(convert_stepvector_to_nI(step), ilut)
    end subroutine csf_ilut_from_stepvector

    !> <I|H|J> for two CSFs (including ecore on the diagonal).
    function guga_subspace_matel(ilutI, csf_i, ilutJ, csf_j) result(hel)
        integer(n_int), intent(in) :: ilutI(0:niftot), ilutJ(0:niftot)
        type(CSF_Info_t), intent(in) :: csf_i, csf_j
        real(dp) :: hel
        type(ExcitationInformation_t) :: excit_info
        call calc_guga_matrix_element(ilutI, csf_i, ilutJ, csf_j, excit_info, hel, t_hamil=.true.)
    end function guga_subspace_matel

    !> Dense CSF-basis Hamiltonian (validation / small spaces only).
    subroutine build_dense_subspace_hamiltonian(ilut_list, hamil)
        integer(n_int), intent(in) :: ilut_list(0:, :)
        real(dp), allocatable, intent(out) :: hamil(:, :)
        type(CSF_Info_t), allocatable :: csfs(:)
        integer, allocatable :: nIs(:, :)
        integer :: i, j, n

        n = size(ilut_list, 2)
        call prepare_basis(ilut_list, csfs, nIs)
        allocate(hamil(n, n))
        do j = 1, n
            do i = j, n
                if (det_mode) then
                    hamil(i, j) = det_subspace_matel(nIs(:, i), ilut_list(:, i), ilut_list(:, j))
                else
                    hamil(i, j) = guga_subspace_matel(ilut_list(:, i), csfs(i), ilut_list(:, j), csfs(j))
                end if
                hamil(j, i) = hamil(i, j)
            end do
        end do
    end subroutine build_dense_subspace_hamiltonian

    !> Per-basis-function data for the matrix elements: CSF_Info_t (CSFs) or nI (determinants).
    subroutine prepare_basis(ilut_list, csfs, nIs)
        integer(n_int), intent(in) :: ilut_list(0:, :)
        type(CSF_Info_t), allocatable, intent(out) :: csfs(:)
        integer, allocatable, intent(out) :: nIs(:, :)
        integer :: i, n
        n = size(ilut_list, 2)
        if (det_mode) then
            allocate(nIs(nEl, n))
            do i = 1, n
                call decode_bit_det(nIs(:, i), ilut_list(:, i))
            end do
        else
            allocate(csfs(n))
            do i = 1, n
                csfs(i) = CSF_Info_t(ilut_list(:, i))
            end do
        end if
    end subroutine prepare_basis

    !> Spatial excitation level between two configurations, i.e. half the summed absolute
    !> occupation differences. H couples CSFs of two configurations only if it is <= 2.
    pure function configuration_excitation_level(occ_a, occ_b) result(level)
        integer, intent(in) :: occ_a(:), occ_b(:)
        integer :: level
        level = sum(abs(occ_a - occ_b)) / 2
    end function configuration_excitation_level

    !> Build the sparse Hamiltonian (CSR arrays row_ptr, cols, vals and hamil_diag) in the CSF basis.
    !>
    !> CSFs of one configuration must be contiguous (as produced by
    !> generate_csfs_from_configurations). Only configuration pairs with spatial excitation
    !> level <= 2 are visited, and only the upper triangle is evaluated; the configuration
    !> pre-screen uses two bit strings per configuration (occ >= 1 and occ == 2), for which
    !> sum |occ_a - occ_b| = popcnt(xor of the first) + popcnt(xor of the second).
    !> CSF ranges per configuration and the bit strings of the configuration pre-screen.
    subroutine init_layout(layout, conf_of_csf, occ)
        type(subspace_layout_t), intent(out) :: layout
        integer, intent(in) :: conf_of_csf(:), occ(:, :)
        character(*), parameter :: this_routine = 'init_layout'
        integer :: n, norb, nconf, nwords, a, i, p, w, bitpos

        n = size(conf_of_csf)
        norb = size(occ, 1)
        nconf = size(occ, 2)
        allocate(layout%first(nconf), layout%last(nconf), source=0)
        do i = 1, n
            a = conf_of_csf(i)
            if (layout%first(a) == 0) layout%first(a) = i
            if (i > 1) then
                if (conf_of_csf(i - 1) /= a .and. layout%last(a) /= 0) &
                    call stop_all(this_routine, 'CSFs of a configuration not contiguous')
            end if
            layout%last(a) = i
        end do
        layout%act = pack([(a, a=1, nconf)], layout%first > 0)

        nwords = (norb - 1) / 64 + 1
        allocate(layout%single_bits(nwords, nconf), layout%double_bits(nwords, nconf), source=0_int64)
        do a = 1, nconf
            do p = 1, norb
                w = (p - 1) / 64 + 1
                bitpos = mod(p - 1, 64)
                if (occ(p, a) >= 1) layout%single_bits(w, a) = ibset(layout%single_bits(w, a), bitpos)
                if (occ(p, a) == 2) layout%double_bits(w, a) = ibset(layout%double_bits(w, a), bitpos)
            end do
        end do
    end subroutine init_layout

    !> Can H (or a 2-body operator) couple CSFs of configurations a and b?
    pure logical function connected(layout, a, b)
        type(subspace_layout_t), intent(in) :: layout
        integer, intent(in) :: a, b
        connected = sum(popcnt(ieor(layout%single_bits(:, a), layout%single_bits(:, b)))) &
                    + sum(popcnt(ieor(layout%double_bits(:, a), layout%double_bits(:, b)))) <= 4
    end function connected

    !> Pre-screen for two different configurations that differ by a single or double excitation.
    !>
    !> skip: all integrals the configuration difference can involve vanish, so every CSF (or
    !>   determinant) pair between the two configurations has a zero matrix element. Single
    !>   excitation p -> q: h_pq, (pq|rr) and (pr|rq) for all r; double excitation p, p' -> q, q':
    !>   (pq|p'q') and (pq'|p'q).
    !> mask: for a double excitation, all four indices are changed orbitals, so two basis functions
    !>   can only couple if they agree outside [lo, hi], the range of the changed orbitals; mask
    !>   holds the bits of the orbitals outside that range (zero for single excitations). This part
    !>   does not depend on the integrals and is also valid for the RDMs.
    subroutine screen_configuration_pair(occ_a, occ_b, use_integrals, skip, level, mask)
        integer, intent(in) :: occ_a(:), occ_b(:)
        logical, intent(in) :: use_integrals
        logical, intent(out) :: skip
        integer, intent(out) :: level
        integer(n_int), intent(out) :: mask(0:nifd)
        integer :: diff(size(occ_a)), ann(2), cre(2), na, nc, p, k, lo, hi, bit

        diff = occ_b - occ_a
        level = sum(abs(diff)) / 2
        skip = .false.
        mask = 0_n_int
        if (level == 0 .or. level > 2) return
        na = 0
        nc = 0
        lo = size(diff)
        hi = 1
        do p = 1, size(diff)
            if (diff(p) /= 0) then
                lo = min(lo, p)
                hi = max(hi, p)
            end if
            do k = 1, -diff(p)
                na = na + 1
                ann(na) = p
            end do
            do k = 1, diff(p)
                nc = nc + 1
                cre(nc) = p
            end do
        end do
        if (use_integrals) then
            if (level == 1) then
                skip = screen_single(ann(1), cre(1)) < integral_zero
            else
                skip = max(abs(screen_eri(ann(1), cre(1), ann(2), cre(2))), &
                           abs(screen_eri(ann(1), cre(2), ann(2), cre(1)))) < integral_zero
            end if
        end if
        if (level == 2) then
            do p = 1, size(diff)
                if (p >= lo .and. p <= hi) cycle
                do bit = 2 * p - 2, 2 * p - 1
                    mask(bit / bits_n_int) = ibset(mask(bit / bits_n_int), mod(bit, bits_n_int))
                end do
            end do
        end if
    end subroutine screen_configuration_pair

    subroutine build_sparse_subspace_hamiltonian(ilut_list, conf_of_csf, occ, n_nonzero)
        integer(n_int), intent(in) :: ilut_list(0:, :)
        integer, intent(in) :: conf_of_csf(:), occ(:, :)
        integer(int64), intent(out), optional :: n_nonzero
        character(*), parameter :: this_routine = 'build_sparse_subspace_hamiltonian'
        integer :: n, nact, a, b, ia, ib, i, j, j_start
        integer(int64) :: p8
        integer, allocatable :: row_size(:)
        integer(int64), allocatable :: fill(:)
        type(subspace_layout_t) :: layout
        type(CSF_Info_t), allocatable :: csfs(:)
        integer, allocatable :: nIs(:, :)
        integer, allocatable :: coo_i(:), coo_j(:)
        real(dp), allocatable :: coo_v(:)
        integer(int64) :: nnz
        real(dp) :: hel
        integer(n_int) :: mask(0:nifd)
        integer :: level
        logical :: skip

        n = size(ilut_list, 2)
        if (size(conf_of_csf) /= n) call stop_all(this_routine, 'conf_of_csf has the wrong size')
        call init_layout(layout, conf_of_csf, occ)
        nact = size(layout%act)

        call prepare_basis(ilut_list, csfs, nIs)

        ! upper triangle in coordinate format
        allocate(coo_i(max(16, 4 * n)), coo_j(max(16, 4 * n)), coo_v(max(16, 4 * n)))
        nnz = 0
        do ia = 1, nact
            a = layout%act(ia)
            do ib = ia, nact
                b = layout%act(ib)
                if (.not. connected(layout, a, b)) cycle
                level = 0
                if (use_prescreen .and. a /= b) then
                    call screen_configuration_pair(occ(:, a), occ(:, b), .true., skip, level, mask)
                    if (skip) cycle
                end if
                do i = layout%first(a), layout%last(a)
                    j_start = layout%first(b)
                    if (a == b) j_start = i
                    do j = j_start, layout%last(b)
                        if (level == 2) then
                            if (any(iand(ieor(ilut_list(0:nifd, i), ilut_list(0:nifd, j)), mask) /= 0_n_int)) cycle
                        end if
                        if (det_mode) then
                            hel = det_subspace_matel(nIs(:, i), ilut_list(:, i), ilut_list(:, j))
                        else
                            hel = guga_subspace_matel(ilut_list(:, i), csfs(i), ilut_list(:, j), csfs(j))
                        end if
                        if (i /= j .and. abs(hel) <= sparse_threshold) cycle
                        if (nnz == size(coo_i, kind=int64)) call grow()
                        nnz = nnz + 1
                        coo_i(nnz) = i
                        coo_j(nnz) = j
                        coo_v(nnz) = hel
                    end do
                end do
            end do
        end do

        ! symmetric rows (both triangles) in CSR format, in the order of NECI's row fill
        allocate(row_size(n), source=0)
        do p8 = 1, nnz
            row_size(coo_i(p8)) = row_size(coo_i(p8)) + 1
            if (coo_i(p8) /= coo_j(p8)) row_size(coo_j(p8)) = row_size(coo_j(p8)) + 1
        end do
        call free_sparse_subspace_hamiltonian()
        allocate(row_ptr(n + 1), hamil_diag(n), diag_pos(n))
        row_ptr(1) = 1
        do i = 1, n
            row_ptr(i + 1) = row_ptr(i) + row_size(i)
        end do
        allocate(cols(row_ptr(n + 1) - 1), vals(row_ptr(n + 1) - 1))
        allocate(fill(n))
        fill = row_ptr(1:n) - 1
        do p8 = 1, nnz
            i = coo_i(p8)
            j = coo_j(p8)
            fill(i) = fill(i) + 1
            cols(fill(i)) = j
            vals(fill(i)) = coo_v(p8)
            if (i == j) then
                hamil_diag(i) = coo_v(p8)
                diag_pos(i) = fill(i)
            else
                fill(j) = fill(j) + 1
                cols(fill(j)) = i
                vals(fill(j)) = coo_v(p8)
            end if
        end do
        if (present(n_nonzero)) n_nonzero = sum(int(row_size, int64))

    contains

        subroutine grow()
            integer, allocatable :: ti(:)
            real(dp), allocatable :: tv(:)
            integer(int64) :: m
            m = size(coo_i, kind=int64)
            allocate(ti(2 * m))
            ti(1:m) = coo_i
            call move_alloc(ti, coo_i)
            allocate(ti(2 * m))
            ti(1:m) = coo_j
            call move_alloc(ti, coo_j)
            allocate(tv(2 * m))
            tv(1:m) = coo_v
            call move_alloc(tv, coo_v)
        end subroutine grow
    end subroutine build_sparse_subspace_hamiltonian

    subroutine free_sparse_subspace_hamiltonian()
        if (allocated(row_ptr)) deallocate(row_ptr)
        if (allocated(cols)) deallocate(cols)
        if (allocated(vals)) deallocate(vals)
        if (allocated(hamil_diag)) deallocate(hamil_diag)
        if (allocated(diag_pos)) deallocate(diag_pos)
    end subroutine free_sparse_subspace_hamiltonian

    !> Lowest eigenpair (one state); see solve_subspace_states.
    subroutine solve_subspace_ground_state(ilut_list, conf_of_csf, occ, energy, vector, &
                                           dense_limit, tolerance, max_iter, n_nonzero)
        integer(n_int), intent(in) :: ilut_list(0:, :)
        integer, intent(in) :: conf_of_csf(:), occ(:, :)
        real(dp), intent(out) :: energy
        real(dp), allocatable, intent(out) :: vector(:)
        integer, intent(in), optional :: dense_limit, max_iter
        real(dp), intent(in), optional :: tolerance
        integer(int64), intent(out), optional :: n_nonzero
        real(dp), allocatable :: energies(:), vectors(:, :)

        call solve_subspace_states(ilut_list, conf_of_csf, occ, 1, energies, vectors, dense_limit=dense_limit, &
                                   tolerance=tolerance, max_iter=max_iter, n_nonzero=n_nonzero)
        energy = energies(1)
        vector = vectors(:, 1)
    end subroutine solve_subspace_ground_state

    !> Lowest `nroots` eigenpairs in the subspace (CSFs, or determinants after
    !> subspace_use_determinants). Spaces up to `dense_limit` functions are diagonalised densely;
    !> larger ones with a restarted block Davidson on the sparse Hamiltonian (restarted_davidson).
    subroutine solve_subspace_states(ilut_list, conf_of_csf, occ, nroots, energies, vectors, &
                                     dense_limit, tolerance, max_iter, max_space, n_nonzero, n_iter, &
                                     t_build, t_solve)
        integer(n_int), intent(in) :: ilut_list(0:, :)
        integer, intent(in) :: conf_of_csf(:), occ(:, :), nroots
        real(dp), allocatable, intent(out) :: energies(:), vectors(:, :)
        integer, intent(in), optional :: dense_limit, max_iter, max_space
        real(dp), intent(in), optional :: tolerance
        integer(int64), intent(out), optional :: n_nonzero
        integer, intent(out), optional :: n_iter
        !> Wall times (s) of the Hamiltonian build and of the diagonalisation.
        real(dp), intent(out), optional :: t_build, t_solve
        real(dp), allocatable :: hamil(:, :), evals(:), work(:)
        integer :: n, info, n_dense, k, iters
        real(dp) :: t0, t1

        n = size(ilut_list, 2)
        k = min(nroots, n)
        n_dense = 200
        if (present(dense_limit)) n_dense = dense_limit
        if (present(n_iter)) n_iter = 0

        t0 = wall_time()
        if (n <= max(n_dense, k)) then
            call build_dense_subspace_hamiltonian(ilut_list, hamil)
            t1 = wall_time()
            allocate(evals(n), work(max(1, 3 * n)))
            call dsyev('V', 'U', n, hamil, n, evals, work, size(work), info)
            if (info /= 0) call stop_all('solve_subspace_states', 'dsyev failed')
            energies = evals(1:k)
            vectors = hamil(:, 1:k)
            if (present(n_nonzero)) n_nonzero = int(n, int64)**2
            if (present(t_build)) t_build = t1 - t0
            if (present(t_solve)) t_solve = wall_time() - t1
            return
        end if

        call build_sparse_subspace_hamiltonian(ilut_list, conf_of_csf, occ, n_nonzero)
        t1 = wall_time()
        if (present(t_build)) t_build = t1 - t0
        allocate(energies(k), vectors(n, k))
        call restarted_davidson(n, k, energies, vectors, iters, tolerance=tolerance, max_iter=max_iter, &
                                max_space=max_space, conf_of=conf_of_csf)
        if (present(n_iter)) n_iter = iters
        if (present(t_solve)) t_solve = wall_time() - t1
        call free_sparse_subspace_hamiltonian()
    end subroutine solve_subspace_states

    !> y = H x with the stored sparse Hamiltonian (rows hold all their elements, diagonal included).
    subroutine sparse_matvec(x, y)
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: y(:)
        integer :: i
        integer(int64) :: e
        real(dp) :: acc
        do i = 1, size(x)
            acc = 0.0_dp
            do e = row_ptr(i), row_ptr(i + 1) - 1
                acc = acc + vals(e) * x(cols(e))
            end do
            y(i) = acc
        end do
    end subroutine sparse_matvec

    !> Restarted block Davidson for the lowest k eigenpairs of the stored sparse Hamiltonian.
    !>
    !> Tracks k + buffer Ritz pairs (davidson_buffer, default k extra), so that a state missing from
    !> the start guess is less likely to enter late; only the k lowest are converged, on H minus the
    !> lowest diagonal element. Start: lowest eigenvectors of H on the 200 lowest-diagonal functions. Each iteration adds, for every
    !> unconverged root j, the preconditioned residual (M - theta_j)^-1 r_j (Olsen-corrected),
    !> orthonormalised against the search space; M is the configuration-block part of H if conf_of
    !> is given (davidson_block_precond), else its diagonal. When the space would exceed max_space vectors
    !> (default max(50, 4(k + buffer))), it restarts from the current Ritz vectors plus those of the
    !> previous iteration (k extra matrix-vector products per restart; n_matvec counts all of them).
    !> Converged when every residual norm is below tolerance (default 1e-9).
    subroutine restarted_davidson(n, k, theta, x, iters, tolerance, max_iter, max_space, conf_of)
        integer, intent(in) :: n, k
        real(dp), intent(out) :: theta(k), x(n, k)
        integer, intent(out) :: iters
        real(dp), intent(in), optional :: tolerance
        integer, intent(in), optional :: max_iter, max_space
        integer, intent(in), optional :: conf_of(:)
        character(*), parameter :: this_routine = 'restarted_davidson'
        real(dp), allocatable :: v(:, :), av(:, :), hs(:, :), evals(:), work(:), xb(:, :), axb(:, :), r(:, :)
        real(dp), allocatable :: xprev(:, :), t(:), y2(:), coef(:), guess(:, :)
        integer, allocatable :: order(:)
        integer, parameter :: pspace_size = 200
        ! configuration blocks of the preconditioner: functions bperm(bstart(c):bstart(c+1)-1),
        ! eigenvectors at bvec(boff(c)+1:) (boff(c) < 0: diagonal), eigenvalues bval in bperm order
        integer, allocatable :: bperm(:), bstart(:), boff(:)
        real(dp), allocatable :: bvec(:), bval(:)
        logical :: use_blocks
        real(dp) :: tol, nrm, denom, res(k), shift
        integer :: mmax, itmax, m, i, j, info, nprev, pass, kb, mb
        logical :: done
        logical :: converged(k)

        tol = 1.0e-9_dp
        if (present(tolerance)) tol = tolerance
        itmax = 1000
        if (present(max_iter)) itmax = max_iter
        ! kb Ritz pairs are tracked (k wanted + buffer); only the k wanted ones are expanded and tested
        kb = k + k
        if (davidson_buffer >= 0) kb = k + davidson_buffer
        kb = min(kb, n)
        mmax = max(50, 4 * kb)
        if (present(max_space)) then
            if (max_space > 0) mmax = max_space
        end if
        mmax = min(max(mmax, kb + 3 * k), n)

        allocate(v(n, mmax), av(n, mmax), hs(mmax, mmax), evals(mmax), work(max(1, 3 * mmax)))
        allocate(xb(n, kb), axb(n, kb), r(n, k), xprev(n, k), t(n), y2(n), coef(mmax))
        n_matvec = 0
        nprev = 0

        ! work with H - shift: the constant (core energy, typically 10^3 Eh) would otherwise set the
        ! rounding floor of the residuals
        shift = minval(hamil_diag(1:n))
        call shift_diagonal(-shift)
        use_blocks = davidson_block_precond .and. present(conf_of)
        if (use_blocks) call setup_blocks(conf_of)

        ! start vectors: lowest eigenvectors of H restricted to the basis functions with the lowest
        ! diagonal elements (as PySCF's pspace guess), embedded in the full space
        order = sort_index(hamil_diag(1:n))
        call pspace_guess(order(1:min(n, max(pspace_size, 4 * kb))))
        ! plus a small fixed pseudo-random part: H and the preconditioner keep any symmetry of the
        ! integrals, also one the orbital labels do not show (a point group in a C1 run), so a
        ! symmetry sector absent from the guess would never enter. Fe2S2 CAS(10,10), determinant
        ! basis: the 200-function guess lay entirely in another spatial irrep than the singlet
        ! ground state, and the run converged to the M_s = 0 triplet.
        m = 0
        do j = 1, kb
            do i = 1, n
                t(i) = guess(i, j) + 1.0e-3_dp * (modulo(sin(real(i, dp) * 12.9898_dp + real(j, dp) * 78.233_dp) &
                                                         * 43758.5453_dp, 1.0_dp) - 0.5_dp)
            end do
            call append(t)
        end do

        done = .false.
        do iters = 1, itmax
            hs(1:m, 1:m) = matmul(transpose(v(:, 1:m)), av(:, 1:m))
            hs(1:m, 1:m) = 0.5_dp * (hs(1:m, 1:m) + transpose(hs(1:m, 1:m)))
            call dsyev('V', 'U', m, hs, mmax, evals, work, size(work), info)
            if (info /= 0) then
                write(stdout, '(a, i0, a, i0)') 'restarted_davidson: dsyev info ', info, ' m ', m
                flush(stdout)
                call stop_all(this_routine, 'dsyev failed')
            end if
            mb = min(kb, m)
            theta = evals(1:k)
            xb(:, 1:mb) = matmul(v(:, 1:m), hs(1:m, 1:mb))
            axb(:, 1:mb) = matmul(av(:, 1:m), hs(1:m, 1:mb))
            do j = 1, k
                r(:, j) = axb(:, j) - theta(j) * xb(:, j)
                res(j) = norm2(r(:, j))
            end do
            converged = res < tol
            if (davidson_verbose) write(stdout, '(a, i5, a, i4, a, *(es10.2))') 'davidson iter', iters, ' m', m, &
                ' residuals', res
            if (all(converged)) then
                done = .true.
                exit
            end if
            if (m + count(.not. converged) > mmax) then
                ! restart: current Ritz vectors (orthonormal) + previous ones, orthonormalised
                v(:, 1:mb) = xb(:, 1:mb)
                av(:, 1:mb) = axb(:, 1:mb)
                m = mb
                do j = 1, nprev
                    if (m >= mmax - k) exit
                    ! near convergence the previous Ritz vector differs from the current one only by
                    ! about the residual: its H-image is recomputed (subtracting images would lose
                    ! all digits), and only directions lost to rounding are skipped
                    t = xprev(:, j)
                    do pass = 1, 2
                        coef(1:m) = matmul(transpose(v(:, 1:m)), t)
                        t = t - matmul(v(:, 1:m), coef(1:m))
                    end do
                    nrm = norm2(t)
                    if (nrm < 1.0e-10_dp) cycle
                    t = t / nrm
                    coef(1:m) = matmul(transpose(v(:, 1:m)), t)
                    t = t - matmul(v(:, 1:m), coef(1:m))
                    nrm = norm2(t)
                    if (nrm < 0.5_dp) cycle
                    m = m + 1
                    v(:, m) = t / nrm
                    call sparse_matvec(v(:, m), av(:, m))
                    n_matvec = n_matvec + 1
                end do
            end if
            xprev = xb(:, 1:k)
            nprev = k
            do j = 1, k
                if (converged(j)) cycle
                if (m >= mmax) exit
                call precondition(r(:, j), theta(j), t)
                if (davidson_olsen) then
                    call precondition(xb(:, j), theta(j), y2)
                    denom = dot_product(xb(:, j), y2)
                    if (abs(denom) > 1.0e-12_dp) t = t - (dot_product(xb(:, j), t) / denom) * y2
                end if
                call append(t)
            end do
        end do
        call shift_diagonal(shift)
        if (.not. done) then
            write(stdout, '(a, i0, a, *(es10.2))') 'restarted_davidson: not converged after ', itmax, &
                ' iterations, residuals', res
            flush(stdout)
            call stop_all(this_routine, 'not converged; increase davidson_max_iter or the tolerance')
        end if
        theta = theta + shift
        x = xb(:, 1:k)

    contains

        !> Add d to the diagonal of the stored sparse Hamiltonian and to hamil_diag.
        subroutine shift_diagonal(d)
            real(dp), intent(in) :: d
            integer :: ii
            do ii = 1, n
                hamil_diag(ii) = hamil_diag(ii) + d
                vals(diag_pos(ii)) = vals(diag_pos(ii)) + d
            end do
        end subroutine shift_diagonal

        !> y = (M - th)^-1 r with M the configuration-block (or diagonal) part of H.
        subroutine precondition(rin, th, y)
            real(dp), intent(in) :: rin(:), th
            real(dp), intent(out) :: y(:)
            real(dp), allocatable :: w(:)
            integer :: c, i0, nb, ii
            if (.not. use_blocks) then
                do ii = 1, n
                    y(ii) = rin(ii) / safe(hamil_diag(ii) - th)
                end do
                return
            end if
            do c = 1, size(bstart) - 1
                i0 = bstart(c)
                nb = bstart(c + 1) - i0
                if (nb == 0) cycle
                if (boff(c) < 0) then
                    do ii = i0, i0 + nb - 1
                        y(bperm(ii)) = rin(bperm(ii)) / safe(bval(ii) - th)
                    end do
                else
                    associate(u => reshape(bvec(boff(c) + 1:boff(c) + nb * nb), [nb, nb]), &
                              idx => bperm(i0:i0 + nb - 1))
                        w = matmul(rin(idx), u)
                        do ii = 1, nb
                            w(ii) = w(ii) / safe(bval(i0 + ii - 1) - th)
                        end do
                        y(idx) = matmul(u, w)
                    end associate
                end if
            end do
        end subroutine precondition

        elemental real(dp) function safe(d)
            real(dp), intent(in) :: d
            safe = d
            if (abs(d) < 1.0e-8_dp) safe = sign(1.0e-8_dp, d)
        end function safe

        !> Eigen-decompose the block of H on each configuration (from the sparse rows).
        subroutine setup_blocks(conf)
            integer, intent(in) :: conf(:)
            integer :: nconf, c, ii, nb, i0, inf, total
            integer(int64) :: e
            integer, allocatable :: cnt(:), loc(:), fill(:)
            real(dp), allocatable :: b(:, :), eb(:), wb(:)
            nconf = maxval(conf)
            allocate(cnt(nconf), source=0)
            do ii = 1, n
                cnt(conf(ii)) = cnt(conf(ii)) + 1
            end do
            allocate(bstart(nconf + 1), boff(nconf), bperm(n), loc(n), bval(n), fill(nconf))
            bstart(1) = 1
            do c = 1, nconf
                bstart(c + 1) = bstart(c) + cnt(c)
            end do
            fill = bstart(1:nconf)
            do ii = 1, n
                bperm(fill(conf(ii))) = ii
                loc(ii) = fill(conf(ii)) - bstart(conf(ii)) + 1
                fill(conf(ii)) = fill(conf(ii)) + 1
            end do
            total = 0
            do c = 1, nconf
                boff(c) = -1
                if (cnt(c) > 1 .and. cnt(c) <= max_precond_block) then
                    boff(c) = total
                    total = total + cnt(c)**2
                end if
            end do
            allocate(bvec(max(1, total)))
            do c = 1, nconf
                nb = cnt(c)
                i0 = bstart(c)
                if (boff(c) < 0) then
                    do ii = i0, i0 + nb - 1
                        bval(ii) = hamil_diag(bperm(ii))
                    end do
                    cycle
                end if
                allocate(b(nb, nb), source=0.0_dp)
                do ii = i0, i0 + nb - 1
                    do e = row_ptr(bperm(ii)), row_ptr(bperm(ii) + 1) - 1
                        if (conf(cols(e)) == c) b(ii - i0 + 1, loc(cols(e))) = vals(e)
                    end do
                end do
                allocate(eb(nb), wb(max(1, 3 * nb)))
                call dsyev('V', 'U', nb, b, nb, eb, wb, size(wb), inf)
                if (inf /= 0) call stop_all(this_routine, 'dsyev failed in a preconditioner block')
                bval(i0:i0 + nb - 1) = eb
                bvec(boff(c) + 1:boff(c) + nb * nb) = reshape(b, [nb * nb])
                deallocate(b, eb, wb)
            end do
        end subroutine setup_blocks

        !> guess(:, 1:k): lowest eigenvectors of H on the basis functions sel (dense, from the sparse rows).
        subroutine pspace_guess(sel)
            integer, intent(in) :: sel(:)
            real(dp), allocatable :: hp(:, :), ep(:), wp(:)
            integer, allocatable :: where(:)
            integer :: np_, a, b, inf
            integer(int64) :: e
            np_ = size(sel)
            allocate(where(n), source=0)
            do a = 1, np_
                where(sel(a)) = a
            end do
            allocate(hp(np_, np_), source=0.0_dp)
            do a = 1, np_
                do e = row_ptr(sel(a)), row_ptr(sel(a) + 1) - 1
                    b = where(cols(e))
                    if (b > 0) hp(a, b) = vals(e)
                end do
            end do
            allocate(ep(np_), wp(max(1, 3 * np_)))
            call dsyev('V', 'U', np_, hp, np_, ep, wp, size(wp), inf)
            if (inf /= 0) call stop_all(this_routine, 'dsyev failed in the start guess')
            allocate(guess(n, kb), source=0.0_dp)
            do a = 1, min(kb, np_)
                guess(sel, a) = hp(:, a)
            end do
        end subroutine pspace_guess

        !> Orthonormalise t against v(:, 1:m) (twice, classical Gram-Schmidt) and append it with H t.
        !> t is normalised first: corrections become tiny near convergence and must not be judged by
        !> their absolute size; only a direction already in the space (relative norm < 1e-8) is dropped.
        subroutine append(t)
            real(dp), intent(inout) :: t(:)
            integer :: pass
            nrm = norm2(t)
            if (nrm == 0.0_dp) return
            t = t / nrm
            do pass = 1, 2
                if (m > 0) t = t - matmul(v(:, 1:m), matmul(transpose(v(:, 1:m)), t))
            end do
            nrm = norm2(t)
            if (nrm < 1.0e-8_dp) return
            m = m + 1
            v(:, m) = t / nrm
            call sparse_matvec(v(:, m), av(:, m))
            n_matvec = n_matvec + 1
        end subroutine append
    end subroutine restarted_davidson

    !> Indices that sort a in ascending order (insertion sort on the k smallest is enough here, but
    !> a full sort keeps it simple and is negligible next to the Hamiltonian build).
    function sort_index(a) result(idx)
        real(dp), intent(in) :: a(:)
        integer, allocatable :: idx(:)
        integer :: i, j, tmp
        idx = [(i, i=1, size(a))]
        call quicksort(1, size(a))
    contains
        recursive subroutine quicksort(lo, hi)
            integer, intent(in) :: lo, hi
            integer :: i, j
            real(dp) :: pivot
            if (lo >= hi) return
            pivot = a(idx((lo + hi) / 2))
            i = lo
            j = hi
            do while (i <= j)
                do while (a(idx(i)) < pivot)
                    i = i + 1
                end do
                do while (a(idx(j)) > pivot)
                    j = j - 1
                end do
                if (i <= j) then
                    tmp = idx(i)
                    idx(i) = idx(j)
                    idx(j) = tmp
                    i = i + 1
                    j = j - 1
                end if
            end do
            call quicksort(lo, j)
            call quicksort(i, hi)
        end subroutine quicksort
    end function sort_index

    !> Spin-free 1- and 2-RDMs of a CSF-subspace vector, entirely in the CSF basis, in the
    !> packed OpenMolcas format (DMAT, PSMAT, PAMAT; 2-RDM trace N(N-1)).
    !>
    !> Uses NECI's exact GUGA RDM kernels the same way NECI's deterministic (core-space) RDM
    !> filling does: add_rdm_from_ij_pair_guga_exact over all *ordered* pairs of connected
    !> CSFs, fill_spawn_rdm_diag_guga for the diagonal, then hermitisation, trace normalisation
    !> and the OpenMolcas packing (finalise_molcas_rdms). The 2-RDM is accumulated in a dense
    !> array; DMAT is obtained from it by partial trace.
    subroutine compute_subspace_molcas_rdms(ilut_list, conf_of_csf, occ, vector, dmat, psmat, pamat)
        integer(n_int), intent(in) :: ilut_list(0:, :)
        integer, intent(in) :: conf_of_csf(:), occ(:, :)
        real(dp), intent(in) :: vector(:)
        real(dp), allocatable, intent(out) :: dmat(:), psmat(:), pamat(:)
        character(*), parameter :: this_routine = 'compute_subspace_molcas_rdms'
        type(subspace_layout_t) :: layout
        type(CSF_Info_t), allocatable :: csfs(:)
        type(rdm2_t) :: rdm2
        integer :: n, nact, a, b, ia, ib, i, j
        integer :: nI(nEl), level
        logical :: skip
        integer(n_int) :: mask(0:nifd)

        n = size(ilut_list, 2)
        if (size(vector) /= n .or. size(conf_of_csf) /= n) call stop_all(this_routine, 'size mismatch')
        if (det_mode) call stop_all(this_routine, 'CSF basis only')
        call init_layout(layout, conf_of_csf, occ)
        nact = size(layout%act)
        allocate(csfs(n))
        do i = 1, n
            csfs(i) = CSF_Info_t(ilut_list(:, i))
        end do
        call init_rdm2(rdm2, nSpatOrbs)

        do ia = 1, nact
            a = layout%act(ia)
            do ib = 1, nact
                b = layout%act(ib)
                if (.not. connected(layout, a, b)) cycle
                level = 0
                if (use_prescreen .and. a /= b) call screen_configuration_pair(occ(:, a), occ(:, b), .false., skip, level, mask)
                do i = layout%first(a), layout%last(a)
                    if (abs(vector(i)) < 1.0e-14_dp) cycle
                    do j = layout%first(b), layout%last(b)
                        if (i == j .or. abs(vector(j)) < 1.0e-14_dp) cycle
                        if (level == 2) then
                            if (any(iand(ieor(ilut_list(0:nifd, i), ilut_list(0:nifd, j)), mask) /= 0_n_int)) cycle
                        end if
                        call add_rdm_from_ij_pair_guga_exact(rdm2, ilut_list(:, i), csfs(i), &
                                                             ilut_list(:, j), csfs(j), vector(i), vector(j))
                    end do
                end do
            end do
        end do
        do i = 1, n
            call decode_bit_det(nI, ilut_list(:, i))
            call fill_spawn_rdm_diag_guga(rdm2, nI, vector(i)**2)
        end do

        call finalise_molcas_rdms(rdm2, dmat, psmat, pamat)
    end subroutine compute_subspace_molcas_rdms

    !> Spin-free 1- and 2-RDMs of a vector in the determinant basis (`basis sd`), packed in the
    !> OpenMolcas format of compute_subspace_molcas_rdms.
    !>
    !> The determinant pairs come from connected configuration pairs, as in the CSF routine. For a
    !> pair with excitation level <= 2, every operator string a+_A a_D (1-RDM) and a+_A a+_B a_C a_D
    !> (2-RDM) that maps the ket onto the bra is applied to the ket's bit string. This gives its sign
    !> in NECI's order of spin orbitals (2p-1 beta, 2p alpha; a determinant is the product of its
    !> creators in ascending order), the order of the Slater-Condon matrix elements and hence of the
    !> eigenvector. No spin constraint: the RDMs are those of the given vector.
    !> dm1(p,q) = sum_s <a+_ps a_qs>, dm2(p,q,r,s) = sum_st <a+_ps a+_rt a_st a_qs> (PySCF convention).
    subroutine compute_det_subspace_molcas_rdms(ilut_list, conf_of_det, occ, vector, dmat, psmat, pamat)
        integer(n_int), intent(in) :: ilut_list(0:, :)
        integer, intent(in) :: conf_of_det(:), occ(:, :)
        real(dp), intent(in) :: vector(:)
        real(dp), allocatable, intent(out) :: dmat(:), psmat(:), pamat(:)
        character(*), parameter :: this_routine = 'compute_det_subspace_molcas_rdms'
        type(subspace_layout_t) :: layout
        real(dp), allocatable :: dm1(:, :), dm2(:, :, :, :)
        integer :: n, norb, nact, a, b, ia, ib, i, j, ic, k, x, y, nh, np_
        integer :: holes(2), parts(2), occd(nEl)
        real(dp) :: c

        if (.not. det_mode) call stop_all(this_routine, 'determinant basis only')
        n = size(ilut_list, 2)
        if (size(vector) /= n .or. size(conf_of_det) /= n) call stop_all(this_routine, 'size mismatch')
        norb = nBasis / 2
        call init_layout(layout, conf_of_det, occ)
        nact = size(layout%act)
        allocate(dm1(norb, norb), dm2(norb, norb, norb, norb), source=0.0_dp)

        do ia = 1, nact
            a = layout%act(ia)
            do ib = 1, nact
                b = layout%act(ib)
                if (.not. connected(layout, a, b)) cycle
                do i = layout%first(a), layout%last(a)          ! ket
                    if (abs(vector(i)) < 1.0e-14_dp) cycle
                    call decode_bit_det(occd, ilut_list(:, i))
                    do j = layout%first(b), layout%last(b)      ! bra
                        if (abs(vector(j)) < 1.0e-14_dp) cycle
                        ic = FindBitExcitLevel(ilut_list(:, i), ilut_list(:, j))
                        if (ic > 2) cycle
                        c = vector(i) * vector(j)
                        call excitation_orbitals(ilut_list(0:nifd, i), ilut_list(0:nifd, j), holes, nh, parts, np_)
                        select case (ic)
                        case (0)
                            do x = 1, nEl
                                call add_1(occd(x), occd(x))
                                do y = 1, nEl
                                    if (y == x) cycle
                                    call add_2(occd(x), occd(y), occd(y), occd(x))
                                    call add_2(occd(x), occd(y), occd(x), occd(y))
                                end do
                            end do
                        case (1)
                            call add_1(parts(1), holes(1))
                            do x = 1, nEl
                                k = occd(x)
                                if (k == holes(1)) cycle
                                call add_2(parts(1), k, k, holes(1))
                                call add_2(parts(1), k, holes(1), k)
                                call add_2(k, parts(1), k, holes(1))
                                call add_2(k, parts(1), holes(1), k)
                            end do
                        case (2)
                            call add_2(parts(1), parts(2), holes(2), holes(1))
                            call add_2(parts(1), parts(2), holes(1), holes(2))
                            call add_2(parts(2), parts(1), holes(2), holes(1))
                            call add_2(parts(2), parts(1), holes(1), holes(2))
                        end select
                    end do
                end do
            end do
        end do
        call pack_molcas_rdms(dm1, dm2, dmat, psmat, pamat)

    contains

        !> a+_p a_q |ket> = sign |bra>: add c * sign to dm1(p,q) (same spin only).
        subroutine add_1(p, q)
            integer, intent(in) :: p, q
            integer(n_int) :: bits(0:nifd)
            real(dp) :: sgn
            logical :: ok
            if (mod(p, 2) /= mod(q, 2)) return
            bits = ilut_list(0:nifd, i)
            sgn = 1.0_dp
            ok = .true.
            call apply_operator(bits, q, .false., sgn, ok)
            call apply_operator(bits, p, .true., sgn, ok)
            if (.not. ok) return
            if (any(bits /= ilut_list(0:nifd, j))) call stop_all(this_routine, 'one-body string does not map ket to bra')
            dm1((p + 1) / 2, (q + 1) / 2) = dm1((p + 1) / 2, (q + 1) / 2) + c * sgn
        end subroutine add_1

        !> a+_A a+_B a_C a_D |ket> = sign |bra>: add c * sign to dm2(A,D,B,C), if spin(A) = spin(D)
        !> and spin(B) = spin(C) (the terms of the spin-free 2-RDM).
        subroutine add_2(o_a, o_b, o_c, o_d)
            integer, intent(in) :: o_a, o_b, o_c, o_d
            integer(n_int) :: bits(0:nifd)
            real(dp) :: sgn
            logical :: ok
            if (mod(o_a, 2) /= mod(o_d, 2) .or. mod(o_b, 2) /= mod(o_c, 2)) return
            bits = ilut_list(0:nifd, i)
            sgn = 1.0_dp
            ok = .true.
            call apply_operator(bits, o_d, .false., sgn, ok)
            call apply_operator(bits, o_c, .false., sgn, ok)
            call apply_operator(bits, o_b, .true., sgn, ok)
            call apply_operator(bits, o_a, .true., sgn, ok)
            if (.not. ok) return
            if (any(bits /= ilut_list(0:nifd, j))) call stop_all(this_routine, 'two-body string does not map ket to bra')
            dm2((o_a + 1) / 2, (o_d + 1) / 2, (o_b + 1) / 2, (o_c + 1) / 2) = &
                dm2((o_a + 1) / 2, (o_d + 1) / 2, (o_b + 1) / 2, (o_c + 1) / 2) + c * sgn
        end subroutine add_2

    end subroutine compute_det_subspace_molcas_rdms

    !> Apply a+_k (create) or a_k to a determinant bit string; the sign is (-1)^(number of
    !> occupied spin orbitals below k). ok becomes .false. if the result vanishes.
    pure subroutine apply_operator(bits, k, create, sgn, ok)
        integer(n_int), intent(inout) :: bits(0:nifd)
        integer, intent(in) :: k
        logical, intent(in) :: create
        real(dp), intent(inout) :: sgn
        logical, intent(inout) :: ok
        integer :: w, b, cnt, iw
        if (.not. ok) return
        w = (k - 1) / bits_n_int
        b = mod(k - 1, bits_n_int)
        if (create .eqv. btest(bits(w), b)) then
            ok = .false.
            return
        end if
        cnt = 0
        do iw = 0, w - 1
            cnt = cnt + popcnt(bits(iw))
        end do
        if (b > 0) cnt = cnt + popcnt(ibits(bits(w), 0, b))
        if (mod(cnt, 2) == 1) sgn = -sgn
        if (create) then
            bits(w) = ibset(bits(w), b)
        else
            bits(w) = ibclr(bits(w), b)
        end if
    end subroutine apply_operator

    !> Spin orbitals occupied in the ket but not in the bra (holes) and vice versa (particles),
    !> in ascending order; at most two of each are recorded.
    pure subroutine excitation_orbitals(ket, bra, holes, nh, parts, np_)
        integer(n_int), intent(in) :: ket(0:nifd), bra(0:nifd)
        integer, intent(out) :: holes(2), nh, parts(2), np_
        integer :: k, w, b
        holes = 0
        parts = 0
        nh = 0
        np_ = 0
        do k = 1, nBasis
            w = (k - 1) / bits_n_int
            b = mod(k - 1, bits_n_int)
            if (btest(ket(w), b) .and. .not. btest(bra(w), b)) then
                nh = nh + 1
                if (nh <= 2) holes(nh) = k
            else if (btest(bra(w), b) .and. .not. btest(ket(w), b)) then
                np_ = np_ + 1
                if (np_ <= 2) parts(np_) = k
            end if
        end do
    end subroutine excitation_orbitals

    !> Dense spin-free RDMs (PySCF convention) -> packed OpenMolcas DMAT, PSMAT, PAMAT:
    !> DMAT(itri(t,u)) = D_tu; for t >= u, v >= x, tu >= vx and k = itri(tu,vx):
    !> PSMAT(k) = (G_tuvx + G_tuxv)/2 (v /= x) or G_tuvv/2, PAMAT(k) = (G_tuvx - G_tuxv)/2 (t /= u, v /= x).
    subroutine pack_molcas_rdms(dm1, dm2, dmat, psmat, pamat)
        real(dp), intent(in) :: dm1(:, :), dm2(:, :, :, :)
        real(dp), allocatable, intent(out) :: dmat(:), psmat(:), pamat(:)
        integer :: n, npair, t, u, v, x, xmax, tu, k
        n = size(dm1, 1)
        npair = n * (n + 1) / 2
        allocate(dmat(npair), psmat(npair * (npair + 1) / 2), pamat(npair * (npair + 1) / 2), source=0.0_dp)
        do t = 1, n
            do u = 1, t
                dmat(itri(t, u)) = dm1(t, u)
            end do
        end do
        do t = 1, n
            do u = 1, t
                tu = itri(t, u)
                do v = 1, t
                    xmax = v
                    if (v == t) xmax = u
                    do x = 1, xmax
                        k = itri(tu, itri(v, x))
                        if (v == x) then
                            psmat(k) = 0.5_dp * dm2(t, u, v, x)
                        else
                            psmat(k) = 0.5_dp * (dm2(t, u, v, x) + dm2(t, u, x, v))
                            if (t /= u) pamat(k) = 0.5_dp * (dm2(t, u, v, x) - dm2(t, u, x, v))
                        end if
                    end do
                end do
            end do
        end do
    contains
        pure integer function itri(p, q)
            integer, intent(in) :: p, q
            itri = max(p, q) * (max(p, q) - 1) / 2 + min(p, q)
        end function itri
    end subroutine pack_molcas_rdms

end module guga_subspace_solver
