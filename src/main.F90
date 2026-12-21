!> File backend of the GUGA subspace solver (schema guga_subspace_solver_v1).
!>
!> Copyright (c) 2026 Werner Dobrautz (modifications and new code), GNU GPL v3.
!> This file is part of guga-subspace-solver. It is adapted from NECI,
!> tools/guga_subspace_solver.F90 of the fork github.com/fkfest/NECI, branch
!> feature/guga-subspace-solver, commit 2e887f38f (GNU GPL v3; NECI: Copyright (c) 2013,
!> Ali Alavi and the NECI contributors). Changes: no MPI and no NECI modules; the input key
!> `neci_davidson` accepts only `no` (NECI's own Davidson is not part of this code).
!>
!> Usage: guga_subspace_solver INPUT
!>
!> INPUT:
!>     # format guga_subspace_solver_v1
!>     # fcidump <path>                 (active-space FCIDUMP: one-body operator, (pq|rs), core energy)
!>     # stot <int>                     (2S)
!>     # irrep <int>                    (0-based target irrep, -1: no filter; FCIDUMP ORBSYM labels)
!>     # n_roots <k>                    (lowest k states; per-state files DMAT.<j>, configuration_weights.<j>, ...)
!>     # solver auto|dense|davidson
!>     # davidson_tolerance <real>      (residual norm, default 1e-10)
!>     # davidson_max_iter <int>        (default 1000)
!>     # davidson_max_space <int>       (search vectors before a restart, default max(50, 4(k + buffer)))
!>     # neci_davidson no               (accepted for compatibility; `yes` (NECI's Davidson) is
!>                                       not available in the standalone code)
!>     # davidson_verbose yes|no        (print the residuals every Davidson iteration)
!>     # davidson_preconditioner configuration|diagonal  (default configuration blocks)
!>     # davidson_olsen yes|no          (Olsen correction, default yes)
!>     # davidson_buffer <int>          (extra Ritz pairs tracked, default n_roots)
!>     # prescreen yes|no               (default yes: skip configuration pairs whose integrals vanish
!>                                       and basis-function pairs outside the excitation range)
!>     # rdms yes|no                    (default yes; no: energies only)
!>     # basis csf|sd                   (default csf; sd: determinant basis, Slater-Condon rules)
!>     # write_vector yes|no            (sd only: file `vector`, `input_index coefficient`)
!>     # configuration_weights yes|no   (file `configuration_weights`: occupations and the
!>                                       weight sum |c|^2 of the configuration's CSFs/determinants)
!>     # output_dir <path>
!>     # configurations full|list       (full: all configurations of NELEC electrons in NORB orbitals)
!>     # section configurations         (only for `list`: one occupation vector 0/1/2 per line)
!>     2 2 1 1 0 0
!>     # section determinants           (only for `basis sd`: alpha then beta occupations, 0/1,
!>     1 1 0 0  1 0 1 0                  determinants of one configuration contiguous)
!>
!> OUTPUT (in output_dir):
!>     result: header (status, dimensions) and `# section energies` with total energies,
!>     DMAT.1, PSMAT.1, PAMAT.1: spin-free RDMs in the packed OpenMolcas format ((I6,G25.17)),
!>     unless `# rdms no` (CSF and determinant basis; in the determinant basis the RDMs of the
!>     eigenvector without any spin constraint).
!>     In the determinant basis the result file also holds the spin-orbital occupations
!>     <n_p alpha>, <n_p beta> of every root (for configuration recovery), in the sections
!>     `# section occupancies_root_<k>_alpha` and `..._beta` with lines `p value`, as in the
!>     result of tc_hubbard_projected_solver (branch tc-projection).
program guga_subspace_solver_main
    use gss_constants, only: dp, n_int, int64, stdout
    use gss_util, only: stop_all
    use guga_subspace_solver, only: guga_subspace_init, generate_csfs_from_configurations, &
                                    compute_subspace_molcas_rdms, &
                                    compute_det_subspace_molcas_rdms, &
                                    subspace_use_determinants, determinant_ilut, configuration_irrep, &
                                    use_prescreen, solve_subspace_states, &
                                    davidson_verbose, n_matvec, davidson_block_precond, davidson_olsen, &
                                    davidson_buffer, wall_time
    use gss_bits, only: niftot

    implicit none

    character(len=4096) :: input_path, fcidump_path, output_dir, line, key, value
    character(len=32) :: solver, conf_mode, basis
    integer :: stot, irrep, n_roots, unit_, ios, nconf, norb, nelec, dense_limit, max_iter, max_space
    integer, allocatable :: confs(:, :), orbsym(:), cur(:)
    real(dp), allocatable :: h1(:, :), eri(:, :, :, :)
    real(dp) :: ecore, tolerance
    logical :: in_conf_section, want_rdms, want_vector, want_weights, in_det_section
    integer, allocatable :: dets(:, :)
    integer :: ndet
    integer :: ms2, isym, iuhf, orbsym_nml(1000), occ(8), closed(8)
    namelist /FCI/ norb, nelec, ms2, orbsym_nml, isym, occ, closed, iuhf

    if (command_argument_count() /= 1) call stop_all('guga_subspace_solver', 'usage: guga_subspace_solver INPUT')
    call get_command_argument(1, input_path)

    ! ---- input ----------------------------------------------------------------------
    fcidump_path = ''; output_dir = '.'; solver = 'auto'; conf_mode = 'list'
    stot = -1; irrep = -1; n_roots = 1; tolerance = 1.0e-10_dp; max_iter = 1000; max_space = 0
    in_conf_section = .false.; want_rdms = .true.; basis = 'csf'; want_vector = .false.; want_weights = .false.
    in_det_section = .false.
    open(newunit=unit_, file=trim(input_path), status='old', action='read')
    do
        read(unit_, '(a)', iostat=ios) line
        if (ios /= 0) exit
        line = adjustl(line)
        if (len_trim(line) == 0) cycle
        if (line(1:1) == '#') then
            read(line(2:), *, iostat=ios) key
            value = adjustl(line(2 + index(line(2:), trim(key)) + len_trim(key):))
            select case (trim(key))
            case ('format')
                if (trim(value) /= 'guga_subspace_solver_v1') call stop_all('input', 'unsupported format '//trim(value))
            case ('fcidump'); fcidump_path = value
            case ('stot'); read(value, *) stot
            case ('irrep'); read(value, *) irrep
            case ('n_roots'); read(value, *) n_roots
            case ('solver'); solver = value
            case ('davidson_tolerance'); read(value, *) tolerance
            case ('davidson_max_iter'); read(value, *) max_iter
            case ('davidson_max_space'); read(value, *) max_space
            case ('neci_davidson')
                if (yes_no(value)) call stop_all('input', "neci_davidson yes: NECI's Davidson is not available &
                                                 &in the standalone guga_subspace_solver")
            case ('davidson_verbose'); davidson_verbose = yes_no(value)
            case ('davidson_preconditioner'); davidson_block_precond = (trim(value) /= 'diagonal')
            case ('davidson_olsen'); davidson_olsen = yes_no(value)
            case ('davidson_buffer'); read(value, *) davidson_buffer
            case ('output_dir'); output_dir = value
            case ('configurations'); conf_mode = value
            case ('rdms')
                want_rdms = yes_no(value)
            case ('basis')
                if (trim(value) /= 'csf' .and. trim(value) /= 'sd') call stop_all('input', 'basis must be csf or sd')
                basis = value
            case ('write_vector'); want_vector = yes_no(value)
            case ('prescreen'); use_prescreen = yes_no(value)
            case ('configuration_weights'); want_weights = yes_no(value)
            case ('section')
                select case (trim(value))
                case ('configurations'); in_conf_section = .true.
                case ('determinants'); in_det_section = .true.
                case default; call stop_all('input', 'unknown section '//trim(value))
                end select
                exit
            case default
                call stop_all('input', 'unknown key '//trim(key))
            end select
        end if
    end do
    if (len_trim(fcidump_path) == 0) call stop_all('input', 'fcidump is required')
    if (trim(basis) == 'csf' .and. stot < 0) call stop_all('input', 'stot is required for the CSF basis')
    if (trim(basis) == 'sd') then
        if (stot < 0) stot = 0
        if (.not. in_det_section) call stop_all('input', 'basis sd needs # section determinants')
    end if
    if (n_roots < 1) call stop_all('input', 'n_roots must be >= 1')

    call read_fcidump(trim(fcidump_path))

    if (trim(basis) == 'sd') then
        call read_determinants()
    else if (trim(conf_mode) == 'full') then
        allocate(confs(norb, 3**min(norb, 13)), cur(norb))   ! full lists are for validation sizes
        nconf = 0
        call enumerate(1, 0)
        confs = confs(:, 1:nconf)
    else
        if (.not. in_conf_section) call stop_all('input', 'missing # section configurations')
        call read_configurations()
    end if
    close(unit_)

    call validate_configurations()

    ! ---- solve ----------------------------------------------------------------------
    call guga_subspace_init(norb, nelec, stot, h1, eri, ecore)
    if (trim(basis) == 'sd') call subspace_use_determinants()
    select case (trim(solver))
    case ('dense'); dense_limit = huge(dense_limit)
    case ('davidson'); dense_limit = 0
    case default; dense_limit = 200
    end select
    call solve_and_write()

contains

    subroutine solve_and_write()
        integer(n_int), allocatable :: iluts(:, :)
        integer, allocatable :: conf_of_csf(:), input_index(:)
        real(dp), allocatable :: vecs(:, :), energies(:), dmat(:), psmat(:), pamat(:), occ(:, :)
        integer :: u, root, iters, i, p
        character(len=32) :: status, sfx
        real(dp) :: t0, t_csfs, t_build, t_solve, t_rdms
        integer(int64) :: nnz

        t0 = wall_time()
        t_build = 0.0_dp; t_solve = 0.0_dp; t_rdms = 0.0_dp; nnz = 0
        if (trim(basis) == 'sd') then
            call determinant_basis(iluts, conf_of_csf, input_index)
        else if (irrep >= 0) then
            call generate_csfs_from_configurations(confs, stot, iluts, conf_of_csf, orbsym, irrep)
        else
            call generate_csfs_from_configurations(confs, stot, iluts, conf_of_csf)
        end if
        t_csfs = wall_time() - t0
        status = 'ok'
        iters = 0
        if (size(iluts, 2) < n_roots) then
            status = 'empty_space'
        else
            call solve_subspace_states(iluts, conf_of_csf, confs, n_roots, energies, vecs, dense_limit=dense_limit, &
                                       tolerance=tolerance, max_iter=max_iter, max_space=max_space, n_iter=iters, &
                                       n_nonzero=nnz, t_build=t_build, t_solve=t_solve)
            allocate(occ(2 * norb, n_roots), source=0.0_dp)
            do root = 1, n_roots
                vecs(:, root) = vecs(:, root) / norm2(vecs(:, root))
                if (trim(basis) == 'sd') then
                    do i = 1, size(vecs, 1)
                        occ(:, root) = occ(:, root) + vecs(i, root)**2 * dets(:, input_index(i))
                    end do
                end if
                write(sfx, '(a, i0)') '.', root
                if (want_weights) then
                    call write_weights(trim(output_dir)//'/configuration_weights'//trim(sfx), vecs(:, root), conf_of_csf)
                    if (root == 1) call write_weights(trim(output_dir)//'/configuration_weights', vecs(:, root), conf_of_csf)
                end if
                if (want_vector .and. trim(basis) == 'sd') then
                    call write_vector(trim(output_dir)//'/vector'//trim(sfx), vecs(:, root), input_index)
                    if (root == 1) call write_vector(trim(output_dir)//'/vector', vecs(:, root), input_index)
                end if
                if (want_rdms) then
                    t0 = wall_time()
                    if (trim(basis) == 'sd') then
                        call compute_det_subspace_molcas_rdms(iluts, conf_of_csf, confs, vecs(:, root), dmat, psmat, pamat)
                    else
                        call compute_subspace_molcas_rdms(iluts, conf_of_csf, confs, vecs(:, root), dmat, psmat, pamat)
                    end if
                    call write_packed(trim(output_dir)//'/DMAT'//trim(sfx), dmat)
                    call write_packed(trim(output_dir)//'/PSMAT'//trim(sfx), psmat)
                    call write_packed(trim(output_dir)//'/PAMAT'//trim(sfx), pamat)
                    t_rdms = t_rdms + wall_time() - t0
                end if
            end do
        end if

        open(newunit=u, file=trim(output_dir)//'/result', status='replace')
        write(u, '(a)') '# format guga_subspace_solver_result_v1'
        write(u, '(a, a)') '# status ', trim(status)
        write(u, '(a, i0)') '# n_configurations ', size(confs, 2)
        write(u, '(a, a)') '# basis ', trim(basis)
        write(u, '(a, i0)') '# n_csfs ', size(iluts, 2)
        write(u, '(a, i0)') '# stot ', stot
        write(u, '(a, i0)') '# irrep ', irrep
        write(u, '(a, i0)') '# n_roots ', n_roots
        write(u, '(a, i0)') '# davidson_iterations ', iters
        write(u, '(a, i0)') '# davidson_matvecs ', n_matvec
        write(u, '(a, i0)') '# n_nonzero ', nnz
        write(u, '(a, f0.3)') '# time_csf_generation ', t_csfs
        write(u, '(a, f0.3)') '# time_hamiltonian ', t_build
        write(u, '(a, f0.3)') '# time_davidson ', t_solve
        write(u, '(a, f0.3)') '# time_rdms ', t_rdms
        if (trim(status) == 'ok') then
            write(u, '(a)') '# section energies'
            do root = 1, n_roots
                write(u, '(i0, 1x, es24.16)') root, energies(root)
            end do
            if (trim(basis) == 'sd') then
                do root = 1, n_roots
                    write(u, '(a, i0, a)') '# section occupancies_root_', root, '_alpha'
                    do p = 1, norb
                        write(u, '(i0, 1x, es24.16)') p, occ(p, root)
                    end do
                    write(u, '(a, i0, a)') '# section occupancies_root_', root, '_beta'
                    do p = 1, norb
                        write(u, '(i0, 1x, es24.16)') p, occ(norb + p, root)
                    end do
                end do
            end if
        end if
        close(u)
    end subroutine solve_and_write

    !> Sum |c|^2 over the basis functions of each configuration.
    subroutine write_weights(path, vec, conf_of)
        character(*), intent(in) :: path
        real(dp), intent(in) :: vec(:)
        integer, intent(in) :: conf_of(:)
        integer :: u, a
        open(newunit=u, file=path, status='replace')
        do a = 1, size(confs, 2)
            if (.not. any(conf_of == a)) cycle
            write(u, '(*(i0, 1x))', advance='no') confs(:, a)
            write(u, '(es24.16)') sum(vec**2, mask=conf_of == a)
        end do
        close(u)
    end subroutine write_weights

    !> Coefficients by input line (determinant mode).
    subroutine write_vector(path, vec, input_index)
        character(*), intent(in) :: path
        real(dp), intent(in) :: vec(:)
        integer, intent(in) :: input_index(:)
        integer :: u, i
        open(newunit=u, file=path, status='replace')
        do i = 1, size(vec)
            write(u, '(i0, 1x, es24.16)') input_index(i), vec(i)
        end do
        close(u)
    end subroutine write_vector

    logical function yes_no(v)
        character(*), intent(in) :: v
        if (trim(v) /= 'yes' .and. trim(v) /= 'no') call stop_all('input', 'expected yes or no, got '//trim(v))
        yes_no = trim(v) == 'yes'
    end function yes_no

    !> Determinants (alpha then beta occupations per line); the configurations are taken from
    !> consecutive groups with the same spatial occupation.
    subroutine read_determinants()
        integer :: n_alloc, i
        integer, allocatable :: tmp(:, :)
        n_alloc = 1024
        allocate(dets(2 * norb, n_alloc))
        ndet = 0
        do
            read(unit_, '(a)', iostat=ios) line
            if (ios /= 0) exit
            if (len_trim(line) == 0) cycle
            if (ndet == n_alloc) then
                allocate(tmp(2 * norb, 2 * n_alloc))
                tmp(:, 1:n_alloc) = dets
                call move_alloc(tmp, dets)
                n_alloc = 2 * n_alloc
            end if
            ndet = ndet + 1
            read(line, *) dets(:, ndet)
        end do
        allocate(confs(norb, ndet))
        nconf = 0
        do i = 1, ndet
            if (any(dets(:, i) < 0 .or. dets(:, i) > 1) .or. sum(dets(:, i)) /= nelec) then
                write(stdout, '(a, i0, a)') 'ERROR: determinant ', i, ' is not a 0/1 string with NELEC electrons'
                flush(stdout)
                call stop_all('guga_subspace_solver', 'invalid determinant in input')
            end if
            if (nconf > 0) then
                if (all(confs(:, nconf) == dets(1:norb, i) + dets(norb + 1:, i))) cycle
            end if
            nconf = nconf + 1
            confs(:, nconf) = dets(1:norb, i) + dets(norb + 1:, i)
        end do
        confs = confs(:, 1:nconf)
    end subroutine read_determinants

    !> Bit strings of the input determinants of the target irrep, with their configuration
    !> index and input position.
    subroutine determinant_basis(iluts, conf_of_det, input_index)
        integer(n_int), allocatable, intent(out) :: iluts(:, :)
        integer, allocatable, intent(out) :: conf_of_det(:), input_index(:)
        integer :: i, a, n
        allocate(iluts(0:niftot, ndet), conf_of_det(ndet), input_index(ndet))
        n = 0
        a = 0
        do i = 1, ndet
            if (a == 0) then
                a = 1
            else if (any(confs(:, a) /= dets(1:norb, i) + dets(norb + 1:, i))) then
                a = a + 1
            end if
            if (irrep >= 0) then
                if (configuration_irrep(confs(:, a), orbsym) /= irrep) cycle
            end if
            n = n + 1
            call determinant_ilut(dets(1:norb, i), dets(norb + 1:, i), iluts(:, n))
            conf_of_det(n) = a
            input_index(n) = i
        end do
        iluts = iluts(:, 1:n)
        conf_of_det = conf_of_det(1:n)
        input_index = input_index(1:n)
    end subroutine determinant_basis

    subroutine write_packed(path, arr)
        character(*), intent(in) :: path
        real(dp), intent(in) :: arr(:)
        integer :: u, k
        if (size(arr) >= 1000000) call stop_all('write_packed', 'I6 index format limits the active space to 52 orbitals')
        open(newunit=u, file=path, status='replace')
        do k = 1, size(arr)
            if (abs(arr(k)) > 1.0e-14_dp) write(u, '(I6,G25.17)') k, arr(k)
        end do
        close(u)
    end subroutine write_packed

    subroutine read_fcidump(path)
        character(*), intent(in) :: path
        integer :: u, p, q, r, s
        real(dp) :: val
        character(len=:), allocatable :: header

        orbsym_nml = 1
        open(newunit=u, file=path, status='old', action='read')
        header = read_header(u)
        read(header, nml=FCI)
        allocate(h1(norb, norb), eri(norb, norb, norb, norb), source=0.0_dp)
        ecore = 0.0_dp
        do
            read(u, *, iostat=ios) val, p, q, r, s
            if (ios /= 0) exit
            if (r > 0) then
                eri(p, q, r, s) = val; eri(q, p, r, s) = val; eri(p, q, s, r) = val; eri(q, p, s, r) = val
                eri(r, s, p, q) = val; eri(s, r, p, q) = val; eri(r, s, q, p) = val; eri(s, r, q, p) = val
            else if (q > 0) then
                h1(p, q) = val; h1(q, p) = val
            else if (p == 0) then
                ecore = val
            end if
        end do
        close(u)
        orbsym = orbsym_nml(1:norb)
    end subroutine read_fcidump

    !> The FCIDUMP header as one string, with ORBSYM renamed to the namelist variable orbsym_nml.
    function read_header(u) result(header)
        integer, intent(in) :: u
        character(len=:), allocatable :: header
        character(len=4096) :: l
        integer :: v
        header = ''
        do
            read(u, '(a)') l
            header = header//' '//trim(l)
            if (index(l, '&END') > 0 .or. index(l, '&end') > 0 .or. trim(adjustl(l)) == '/') exit
        end do
        v = index(header, 'ORBSYM')
        if (v > 0) header = header(:v - 1)//'ORBSYM_NML'//header(v + 6:)
    end function read_header

    subroutine read_configurations()
        integer :: n_alloc
        integer, allocatable :: tmp(:, :)
        n_alloc = 1024
        allocate(confs(norb, n_alloc))
        nconf = 0
        do
            read(unit_, '(a)', iostat=ios) line
            if (ios /= 0) exit
            if (len_trim(line) == 0) cycle
            if (nconf == n_alloc) then
                allocate(tmp(norb, 2 * n_alloc))
                tmp(:, 1:n_alloc) = confs
                call move_alloc(tmp, confs)
                n_alloc = 2 * n_alloc
            end if
            nconf = nconf + 1
            read(line, *) confs(:, nconf)
        end do
        confs = confs(:, 1:nconf)
    end subroutine read_configurations

    !> Report invalid input clearly before the library aborts on it.
    subroutine validate_configurations()
        integer :: i
        do i = 1, size(confs, 2)
            if (any(confs(:, i) < 0 .or. confs(:, i) > 2) .or. sum(confs(:, i)) /= nelec) then
                write(stdout, '(a, i0, a, i0, a, *(1x, i0))') 'ERROR: configuration ', i, ' does not hold ', nelec, &
                    ' electrons with occupations 0..2:', confs(:, i)
                flush(stdout)
                call stop_all('guga_subspace_solver', 'invalid configuration in input')
            end if
        end do
    end subroutine validate_configurations

    recursive subroutine enumerate(p_, n_)
        integer, intent(in) :: p_, n_
        integer :: k
        if (p_ > norb) then
            if (n_ == nelec) then
                if (nconf == size(confs, 2)) call stop_all('enumerate', 'too many configurations for `full`')
                nconf = nconf + 1
                confs(:, nconf) = cur
            end if
            return
        end if
        do k = 0, 2
            if (n_ + k > nelec) exit
            cur(p_) = k
            call enumerate(p_ + 1, n_ + k)
        end do
    end subroutine enumerate

end program guga_subspace_solver_main
