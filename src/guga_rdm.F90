#include "macros.h"
! Exact spin-free 2-RDM contributions of pairs of CSFs, accumulated in a dense array, and the
! conversion to the packed OpenMolcas format (DMAT, PSMAT, PAMAT).
!
! Copyright (c) 2026 Werner Dobrautz (modifications and new code), GNU GPL v3.
! This file is part of guga-subspace-solver. It is adapted from NECI, src/GUGA/guga_rdm.F90
! and src/rdm_finalising.F90 / src/rdm_data_utils.F90 (https://github.com/ghb24/NECI_STABLE;
! taken from the fork github.com/fkfest/NECI, branch feature/guga-subspace-solver, commit
! 2e887f38f), GNU GPL v3, Copyright (c) 2013, Ali Alavi and the NECI contributors; GUGA RDMs
! by W. Dobrautz (PhD thesis, Stuttgart 2019, doi:10.18419/opus-10593).
! Changes: add_rdm_from_ij_pair_guga_exact, fill_sings_2rdm_guga and fill_spawn_rdm_diag_guga
! add to a dense 2-RDM (rdm2_t: values g(p,q,r,s) over spatial orbitals in the index order of
! NECI's GUGA RDM entries, and a mask of the entries that received contributions) instead of
! NECI's distributed rdm_spawn_t hash lists, with one sign per CSF; the CSF information is
! passed in instead of being rebuilt. finalise_molcas_rdms applies NECI's annihilate_rdm_list
! (drop entries with |value| <= 1e-12 except the last one in index order),
! make_hermitian_rdm, annihilate_rdm_list again, calc_rdm_trace and fill_molcas_rdms to the
! dense array, visiting the entries in NECI's (sorted) index order.
module guga_rdm
    use gss_constants, only: dp, n_int, int_rdm
    use gss_system, only: nEl, nSpatOrbs
    use gss_bits, only: nifd
    use gss_util, only: near_zero, stop_all
    use guga_data, only: ExcitationInformation_t, excit_type, gen_type, &
                         getDoubleMatrixElement, funA_0_2overR2, funA_m1_1_overR2, &
                         funA_3_1_overR2, funA_2_0_overR2, minFunA_2_0_overR2, &
                         minFunA_0_2_overR2, getDoubleContribution, getMixedFullStop
    use guga_bitRepOps, only: isDouble, CSF_Info_t, extract_1_rdm_ind, extract_2_rdm_ind
    use guga_matrixElements, only: calc_guga_matrix_element, calcDiagExchangeGUGA_nI

    implicit none

    private
    public :: rdm2_t, init_rdm2, add_rdm_from_ij_pair_guga_exact, fill_spawn_rdm_diag_guga, &
              finalise_molcas_rdms, contract_molcas_1_rdm_index, contract_molcas_2_rdm_index, &
              last_rdm2_trace

    !> Dense spin-free 2-RDM accumulator: g(p,q,r,s) and the entries NECI's RDM list would hold.
    type :: rdm2_t
        real(dp), allocatable :: g(:, :, :, :)
        logical, allocatable :: used(:, :, :, :)
    end type rdm2_t

    !> Entries with |value| <= this are removed by NECI's annihilate_rdm_list.
    real(dp), parameter :: rdm_list_threshold = 1.0e-12_dp

    !> Trace sum_pr G(p,p,r,r) of the last 2-RDM before its normalisation to N(N-1) in
    !> finalise_molcas_rdms (N(N-1) for a normalised vector; for tests).
    real(dp) :: last_rdm2_trace = 0.0_dp

contains

    subroutine init_rdm2(rdm2, n)
        type(rdm2_t), intent(out) :: rdm2
        integer, intent(in) :: n
        allocate(rdm2%g(n, n, n, n), source=0.0_dp)
        allocate(rdm2%used(n, n, n, n), source=.false.)
    end subroutine init_rdm2

    !> g(p,q,r,s) += val (NECI: add_to_rdm_spawn_t with spin-free GUGA labels).
    pure subroutine add_to_rdm(rdm2, p, q, r, s, val)
        type(rdm2_t), intent(inout) :: rdm2
        integer, intent(in) :: p, q, r, s
        real(dp), intent(in) :: val
        rdm2%g(p, q, r, s) = rdm2%g(p, q, r, s) + val
        rdm2%used(p, q, r, s) = .true.
    end subroutine add_to_rdm

    !> 2-RDM contributions c_I c_J <I|e_pqrs|J> of an (ordered) pair of different CSFs.
    subroutine add_rdm_from_ij_pair_guga_exact(rdm2, ilutI, csf_i, ilutJ, csf_j, sign_i, sign_j)
        type(rdm2_t), intent(inout) :: rdm2
        integer(n_int), intent(in) :: ilutI(0:nifd), ilutJ(0:nifd)
        type(CSF_Info_t), intent(in) :: csf_i, csf_j
        real(dp), intent(in) :: sign_i, sign_j
        integer(int_rdm), allocatable :: rdm_ind(:)
        real(dp), allocatable :: rdm_mat(:)
        type(ExcitationInformation_t) :: excitInfo
        real(dp) :: mat_ele
        integer :: p, q, r, s, n
        real(dp) :: full_sign

        call calc_guga_matrix_element(ilutI, csf_i, ilutJ, csf_j, excitInfo, mat_ele, &
                                      t_hamil=.false., rdm_ind=rdm_ind, rdm_mat=rdm_mat)

        if (allocated(rdm_ind)) then
            do n = 1, size(rdm_ind)
                if (.not. near_zero(rdm_mat(n))) then
                    if (excitInfo%excitLvl == 1) then
                        call fill_sings_2rdm_guga(rdm2, csf_i, csf_j, sign_i, sign_j, &
                                                  rdm_mat(n), rdm_ind(n))
                    else if (excitInfo%excitLvl == 2) then
                        call extract_2_rdm_ind(rdm_ind(n), p, q, r, s)
                        full_sign = sign_i * sign_j * rdm_mat(n)
                        call add_to_rdm(rdm2, p, q, r, s, full_sign)
                        if (.not. &
                            (excitInfo%typ == excit_type%fullstart_stop_alike)) then
                            call add_to_rdm(rdm2, r, s, p, q, full_sign)
                        end if
                    end if
                end if
            end do
        end if

    end subroutine add_rdm_from_ij_pair_guga_exact

    !> Two-body contributions of a single excitation E_ia between I and J (NECI's
    !> fill_sings_2rdm_guga): mat_ele is the one-body coupling coefficient <I|E_ia|J>.
    subroutine fill_sings_2rdm_guga(rdm2, csf_i, csf_j, sign_i, sign_j, mat_ele, rdm_ind)
        type(rdm2_t), intent(inout) :: rdm2
        type(CSF_Info_t), intent(in) :: csf_i, csf_j
        real(dp), intent(in) :: sign_i, sign_j, mat_ele
        integer(int_rdm), intent(in) :: rdm_ind

        integer :: i, a, st, en, delta_b(nSpatOrbs), gen, d_i, d_j, delta
        real(dp) :: botCont, topCont, tempWeight, prod, StartCont, EndCont
        integer :: iO, jO, step

        call extract_1_rdm_ind(rdm_ind, i, a)

        st = min(i, a)
        en = max(i, a)

        delta_b = csf_i%b_int(:) - csf_j%b_int(:)

        ! calculate the bottom contribution depending on the excited stepvalue
        select case (csf_i%stepvector(st))
        case (0)
            ! this implicates a raising st:
            if (csf_j%stepvector(st) == 1) then
                call getDoubleMatrixElement(1, 0, 0, gen_type%L, gen_type%R, csf_i%b_real(st), &
                                            1.0_dp, x1_element=botCont)

            else
                call getDoubleMatrixElement(2, 0, 0, gen_type%L, gen_type%R, csf_i%b_real(st), &
                                            1.0_dp, x1_element=botCont)
            end if

            StartCont = 0.0_dp
            gen = gen_type%R

        case (3)
            ! implies lowering st
            if (csf_j%stepvector(st) == 1) then
                ! need tA(0,2)
                botCont = funA_0_2overR2(csf_i%b_real(st))

            else
                ! need -tA(2,0)
                botCont = minFunA_2_0_overR2(csf_i%b_real(st))
            end if

            StartCont = 1.0_dp
            gen = gen_type%L

        case (1)
            botCont = funA_m1_1_overR2(csf_i%b_real(st))
            ! check which generator
            if (csf_j%stepvector(st) == 0) then
                botCont = -botCont

                StartCont = 0.0_dp
                gen = gen_type%L
            else
                StartCont = 1.0_dp
                gen = gen_type%R
            end if

        case (2)
            botCont = funA_3_1_overR2(csf_i%b_real(st))
            if (csf_j%stepvector(st) == 3) then
                botCont = -botCont

                StartCont = 1.0_dp
                gen = gen_type%R
            else
                StartCont = 0.0_dp
                gen = gen_type%L
            end if

        end select

        ! do top contribution also already

        select case (csf_i%stepvector(en))
        case (0)
            if (csf_j%stepvector(en) == 1) then
                topCont = funA_2_0_overR2(csf_i%b_real(en))
            else
                topCont = minFunA_0_2_overR2(csf_i%b_real(en))
            end if

            EndCont = 0.0_dp

        case (3)
            if (csf_j%stepvector(en) == 1) then
                topCont = minFunA_2_0_overR2(csf_i%b_real(en))
            else
                topCont = funA_0_2overR2(csf_i%b_real(en))
            end if

            EndCont = 1.0_dp

        case (1)
            topCont = funA_2_0_overR2(csf_i%b_real(en))
            if (csf_j%stepvector(en) == 3) then
                topCont = -topCont

                EndCont = 1.0_dp
            else
                EndCont = 0.0_dp
            end if

        case (2)
            topCont = funA_0_2overR2(csf_i%b_real(en))
            if (csf_j%stepvector(en) == 0) then
                topCont = -topCont

                EndCont = 0.0_dp
            else
                EndCont = 1.0_dp
            end if

        end select

        ! loop over the orbitals below the excitation range
        do iO = 1, st - 1
            if (csf_i%stepvector(iO) == 0) cycle

            ! W + R/L contribution
            call add_to_rdm(rdm2, iO, iO, i, a, &
                            csf_i%occ_real(iO) * sign_i * sign_j * mat_ele)

            call add_to_rdm(rdm2, i, a, iO, iO, &
                            csf_i%occ_real(iO) * sign_i * sign_j * mat_ele)

            ! exchange contribution:
            if (csf_i%stepvector(iO) == 3 .or. ((csf_i%occ_int(iO) == 1) .and. csf_i%b_int(iO) == 0)) then
                call add_to_rdm(rdm2, i, iO, iO, a, &
                                -csf_i%occ_real(iO) / 2.0 * sign_i * sign_j * mat_ele)
                call add_to_rdm(rdm2, iO, a, i, iO, &
                                -csf_i%occ_real(iO) / 2.0 * sign_i * sign_j * mat_ele)

            else
                ! otherwise i have to recalc the x1 element

                step = csf_i%stepvector(iO)
                call getDoubleMatrixElement(step, step, -1, gen_type%L, gen_type%R, csf_i%b_real(iO), &
                                            1.0_dp, x1_element=prod)

                do jO = iO + 1, st - 1
                    step = csf_i%stepvector(jO)
                    call getDoubleMatrixElement(step, step, 0, gen_type%L, gen_type%R, &
                                                real(csf_i%b_int(jO), dp), 1.0_dp, x1_element=tempWeight)

                    prod = prod * tempWeight
                end do
                prod = prod * botCont

                call add_to_rdm(rdm2, i, iO, iO, a, &
                                (prod - csf_i%occ_real(iO) / 2.0) * sign_i * sign_j * mat_ele)
                call add_to_rdm(rdm2, iO, a, i, iO, &
                                (prod - csf_i%occ_real(iO) / 2.0) * sign_i * sign_j * mat_ele)
            end if
        end do

        ! start segment: only W + R/L
        call add_to_rdm(rdm2, st, st, i, a, &
                        StartCont * sign_i * sign_j * mat_ele)
        call add_to_rdm(rdm2, i, a, st, st, &
                        StartCont * sign_i * sign_j * mat_ele)

        ! loop over excitation range:
        do iO = st + 1, en - 1

            ! W + R/L
            call add_to_rdm(rdm2, iO, iO, i, a, &
                            csf_i%occ_real(iO) * sign_i * sign_j * mat_ele)
            call add_to_rdm(rdm2, i, a, iO, iO, &
                            csf_i%occ_real(iO) * sign_i * sign_j * mat_ele)

            ! exchange type:
            d_i = csf_i%stepvector(iO)
            d_j = csf_j%stepvector(iO)
            delta = delta_b(iO - 1)

            prod = getDoubleContribution(d_j, d_i, delta, gen, csf_i%b_real(iO))

            call add_to_rdm(rdm2, i, iO, iO, a, &
                            prod * sign_i * sign_j * mat_ele)
            call add_to_rdm(rdm2, iO, a, i, iO, &
                            prod * sign_i * sign_j * mat_ele)
        end do

        ! end contribution
        call add_to_rdm(rdm2, en, en, i, a, &
                        EndCont * sign_i * sign_j * mat_ele)
        call add_to_rdm(rdm2, i, a, en, en, &
                        EndCont * sign_i * sign_j * mat_ele)

        ! loop above:
        do iO = en + 1, nSpatOrbs

            if (csf_i%stepvector(iO) == 0) cycle

            ! W + R/L contribution
            call add_to_rdm(rdm2, iO, iO, i, a, &
                            csf_i%occ_real(iO) * sign_i * sign_j * mat_ele)
            call add_to_rdm(rdm2, i, a, iO, iO, &
                            csf_i%occ_real(iO) * sign_i * sign_j * mat_ele)

            ! exchange
            if (csf_i%stepvector(iO) == 3 .or. (csf_i%b_int(iO) == 1 .and. csf_i%stepvector(iO) == 1)) then
                ! only x0 contribution
                call add_to_rdm(rdm2, i, iO, iO, a, &
                                -csf_i%occ_real(iO) / 2.0 * sign_i * sign_j * mat_ele)
                call add_to_rdm(rdm2, iO, a, i, iO, &
                                -csf_i%occ_real(iO) / 2.0 * sign_i * sign_j * mat_ele)

            else

                prod = 1.0_dp

                do jO = en + 1, iO - 1

                    step = csf_i%stepvector(jO)

                    call getDoubleMatrixElement(step, step, 0, gen_type%L, gen_type%R, csf_i%b_real(jO), &
                                                1.0_dp, x1_element=tempWeight)

                    prod = prod * tempWeight

                end do

                step = csf_i%stepvector(iO)

                call getMixedFullStop(step, step, 0, csf_i%b_real(iO), &
                                      x1_element=tempWeight)

                prod = prod * tempWeight

                prod = prod * topCont

                call add_to_rdm(rdm2, i, iO, iO, a, &
                                (prod - csf_i%occ_real(iO) / 2.0) * sign_i * sign_j * mat_ele)
                call add_to_rdm(rdm2, iO, a, i, iO, &
                                (prod - csf_i%occ_real(iO) / 2.0) * sign_i * sign_j * mat_ele)
            end if
        end do

    end subroutine fill_sings_2rdm_guga

    !> Diagonal contributions c_I^2 <I|e_pqrs|I> of one CSF (NECI's fill_spawn_rdm_diag_guga).
    subroutine fill_spawn_rdm_diag_guga(rdm2, nI, full_sign)
        type(rdm2_t), intent(inout) :: rdm2
        integer, intent(in) :: nI(nel)
        real(dp), intent(in) :: full_sign

        integer :: i, s_orbs(nel), s, inc_i, j, inc_j, p

        real(dp) :: occ_i, occ_j, x0, x1

        i = 1
        s_orbs = (nI + 1) / 2

        do while (i <= nel)

            s = s_orbs(i)

            if (isDouble(nI, i)) then
                occ_i = 2.0_dp
                inc_i = 2

                call add_to_rdm(rdm2, s, s, s, s, occ_i * full_sign)

            else
                occ_i = 1.0_dp
                inc_i = 1
            end if

            j = i + inc_i

            do while (j <= nel)

                p = s_orbs(j)

                if (isDouble(nI, j)) then
                    occ_j = 2.0_dp
                    inc_j = 2
                else
                    occ_j = 1.0_dp
                    inc_j = 1
                end if

                call add_to_rdm(rdm2, s, s, p, p, occ_i * occ_j * full_sign)
                call add_to_rdm(rdm2, p, p, s, s, occ_i * occ_j * full_sign)

                x0 = -occ_i * occ_j / 2.0_dp

                if (inc_i == 1 .and. inc_j == 1) then
                    ! open shell to open shell: exchange with the x1 element
                    x1 = calcDiagExchangeGUGA_nI(i, j, nI) / 2.0_dp

                    call add_to_rdm(rdm2, s, p, p, s, (x0 - x1) * full_sign)
                    call add_to_rdm(rdm2, p, s, s, p, (x0 - x1) * full_sign)

                else
                    call add_to_rdm(rdm2, s, p, p, s, x0 * full_sign)
                    call add_to_rdm(rdm2, p, s, s, p, x0 * full_sign)
                end if

                j = j + inc_j
            end do
            i = i + inc_i
        end do

    end subroutine fill_spawn_rdm_diag_guga

    !> NECI's RDM finalisation on the dense 2-RDM: annihilate_rdm_list (drop small entries),
    !> make_hermitian_rdm (average of (pq,rs) and (rs,pq)), annihilate_rdm_list,
    !> normalisation to trace sum_pr G(p,p,r,r) = N(N-1) (calc_rdm_trace) and the packing into
    !> the OpenMolcas arrays (fill_molcas_rdms). rdm2 is overwritten.
    subroutine finalise_molcas_rdms(rdm2, dmat, psmat, pamat)
        type(rdm2_t), intent(inout) :: rdm2
        real(dp), allocatable, intent(out) :: dmat(:), psmat(:), pamat(:)
        type(rdm2_t) :: herm
        integer :: n, p, q, r, s
        real(dp) :: trace, norm

        n = nSpatOrbs
        call annihilate(rdm2)
        call init_rdm2(herm, n)
        do s = 1, n
            do r = 1, n
                do q = 1, n
                    do p = 1, n
                        if (rdm2%used(p, q, r, s) .or. rdm2%used(r, s, p, q)) then
                            herm%used(p, q, r, s) = .true.
                            herm%g(p, q, r, s) = rdm2%g(p, q, r, s) / 2.0_dp + rdm2%g(r, s, p, q) / 2.0_dp
                        end if
                    end do
                end do
            end do
        end do
        call annihilate(herm)
        ! trace over the sorted list: (p,p,r,r) with p the leading index
        trace = 0.0_dp
        do p = 1, n
            do r = 1, n
                if (herm%used(p, p, r, r)) trace = trace + herm%g(p, p, r, r)
            end do
        end do
        last_rdm2_trace = trace
        norm = trace / real(nEl * (nEl - 1), dp)
        call fill_molcas_rdms(herm, norm, psmat, pamat, dmat)
    end subroutine finalise_molcas_rdms

    !> NECI's annihilate_rdm_list on the dense 2-RDM: entries with |value| <= 1e-12 are removed,
    !> except the last entry of the list in index order (NECI's test of the last element always
    !> passes).
    subroutine annihilate(rdm2)
        type(rdm2_t), intent(inout) :: rdm2
        integer :: n, p, q, r, s, last(4)
        n = size(rdm2%g, 1)
        last = 0
        do p = n, 1, -1
            do q = n, 1, -1
                do r = n, 1, -1
                    do s = n, 1, -1
                        if (rdm2%used(p, q, r, s)) then
                            last = [p, q, r, s]
                            exit
                        end if
                    end do
                    if (last(1) > 0) exit
                end do
                if (last(1) > 0) exit
            end do
            if (last(1) > 0) exit
        end do
        where (rdm2%used .and. abs(rdm2%g) <= rdm_list_threshold)
            rdm2%used = .false.
            rdm2%g = 0.0_dp
        end where
        if (last(1) > 0) rdm2%used(last(1), last(2), last(3), last(4)) = .true.
    end subroutine annihilate

    pure function contract_molcas_1_rdm_index(i, j) result(ij)
        ! function which uses the molcas RDM index convention
        integer, intent(in) :: i, j
        integer :: ij

        integer :: p, q

        p = max(i, j)
        q = min(i, j)

        ij = q + p * (p - 1) / 2

    end function contract_molcas_1_rdm_index

    pure function contract_molcas_2_rdm_index(p, q, r, s) result(pqrs)
        ! function using the molcas rdm index convention
        integer, intent(in) :: p, q, r, s
        integer :: pqrs

        integer :: pq, rs, ij, kl

        pq = contract_molcas_1_rdm_index(p, q)
        rs = contract_molcas_1_rdm_index(r, s)

        ij = max(pq, rs)
        kl = min(pq, rs)

        pqrs = kl + ij * (ij - 1) / 2

    end function contract_molcas_2_rdm_index

    !> NECI's fill_molcas_rdms on the dense RDM: every list entry (p,q,r,s), in NECI's index
    !> order, contributes rdm/rdm_trace to the packed element of its index class.
    subroutine fill_molcas_rdms(rdm, rdm_trace, psmat, pamat, dmat)
        type(rdm2_t), intent(in) :: rdm
        real(dp), intent(in) :: rdm_trace
        real(dp), intent(out), allocatable :: psmat(:), pamat(:), dmat(:)

        integer :: n_one_rdm, n_two_rdm
        integer :: pqrs_m, pq_m, rs_m, p, q, r, s, p_m, q_m, r_m, s_m
        real(dp) :: rdm_sign_

        n_one_rdm = nSpatorbs * (nSpatorbs + 1) / 2
        n_two_rdm = n_one_rdm * (n_one_rdm + 1) / 2

        allocate(dmat(n_one_rdm), source=0.0_dp)
        allocate(psmat(n_two_rdm), source=0.0_dp)
        allocate(pamat(n_two_rdm), source=0.0_dp)

        do p = 1, nSpatOrbs
            do q = 1, nSpatOrbs
                do r = 1, nSpatOrbs
                    do s = 1, nSpatOrbs
                        if (.not. rdm%used(p, q, r, s)) cycle
                        pqrs_m = contract_molcas_2_rdm_index(p, q, r, s)
                        pq_m = contract_molcas_1_rdm_index(p, q)
                        rs_m = contract_molcas_1_rdm_index(r, s)
                        ! indices of the packed element: (p_m >= q_m) is the larger pair
                        if (pq_m >= rs_m) then
                            p_m = max(p, q); q_m = min(p, q); r_m = max(r, s); s_m = min(r, s)
                        else
                            p_m = max(r, s); q_m = min(r, s); r_m = max(p, q); s_m = min(p, q)
                            call swap_int(pq_m, rs_m)
                        end if

                        rdm_sign_ = rdm%g(p, q, r, s) / rdm_trace

                        if (pq_m == rs_m) then
                            if (p_m == q_m) then
                                psmat(pqrs_m) = psmat(pqrs_m) + rdm_sign_ / 2.0_dp
                            else
                                psmat(pqrs_m) = psmat(pqrs_m) + rdm_sign_ / 4.0_dp
                                pamat(pqrs_m) = pamat(pqrs_m) + &
                                                molcas_sign(p, q, r, s) * rdm_sign_ / 4.0_dp
                            end if
                        else
                            if (p_m == q_m) then
                                psmat(pqrs_m) = psmat(pqrs_m) + rdm_sign_ / 4.0_dp
                            else
                                psmat(pqrs_m) = psmat(pqrs_m) + rdm_sign_ / 8.0_dp
                                if (r_m /= s_m) then
                                    pamat(pqrs_m) = pamat(pqrs_m) + &
                                                    molcas_sign(p, q, r, s) * rdm_sign_ / 8.0_dp
                                end if
                            end if
                        end if

                        pq_m = contract_molcas_1_rdm_index(p, q)
                        rs_m = contract_molcas_1_rdm_index(r, s)
                        ! convert to 1-RDM
                        if (r == s .and. p == q) then
                            dmat(pq_m) = dmat(pq_m) + rdm_sign_
                            dmat(rs_m) = dmat(rs_m) + rdm_sign_
                        else
                            if (r == s) then
                                dmat(pq_m) = dmat(pq_m) + rdm_sign_ / 2.0_dp
                            else if (p == q) then
                                dmat(rs_m) = dmat(rs_m) + rdm_sign_ / 2.0_dp
                            end if
                        end if
                    end do
                end do
            end do
        end do

        dmat(:) = dmat(:) / (2.0_dp * real(nel - 1, dp))

    contains

        pure subroutine swap_int(a, b)
            integer, intent(inout) :: a, b
            integer :: t
            t = a
            a = b
            b = t
        end subroutine swap_int

    end subroutine fill_molcas_rdms

    !> Sign of an element in the antisymmetric OpenMolcas 2-RDM (p /= q and r /= s).
    elemental function molcas_sign(p, q, r, s) result(sgn)
        integer, intent(in) :: p, q, r, s
        real(dp) :: sgn
        sgn = merge(-1.0_dp, 1.0_dp, p < q .neqv. r < s)
    end function molcas_sign

end module guga_rdm
