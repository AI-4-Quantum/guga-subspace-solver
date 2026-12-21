# guga-subspace-solver

A standalone spin-adapted (GUGA) configuration-interaction solver for a subspace of
configurations. Given an active-space Hamiltonian (FCIDUMP) and a list of spatial
configurations (for example from sample-based quantum diagonalisation), it diagonalises the
Hamiltonian in the space of all configuration state functions (CSFs) of total spin S on these
configurations, optionally restricted to one irrep, and writes the energies, the exact spin-free
1- and 2-RDMs of the states in the packed OpenMolcas format, and the weights of the
configurations. A determinant mode solves the same problem in the span of a given list of Slater
determinants.

The program is derived from the GUGA code of [NECI](https://github.com/ghb24/NECI_STABLE)
(see [Origin](#origin-in-neci)) and is a drop-in replacement for the NECI-based executable
`guga_subspace_solver` (same input and output formats). It does not need NECI, MPI or HDF5.

## Build

Requirements: a Fortran 2008 compiler (tested with gfortran 12.2), CMake >= 3.20, BLAS/LAPACK
(OpenBLAS by default), Python 3 (standard library only) for the tests.

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j 8
ctest --test-dir build -j 8
```

The executable is `build/bin/guga_subspace_solver`. Options:

| CMake option | default | meaning |
| --- | --- | --- |
| `CMAKE_BUILD_TYPE` | `Release` | `Release`: `-O3 -funroll-loops`; `Debug`: `-O0 -g -fcheck=all -ffpe-trap=...` |
| `GSS_NATIVE` | `ON` | add `-march=native -mtune=native` (the NECI-based build uses the same flags) |
| `GSS_ASSERTS` | `OFF` | enable the internal `ASSERT` checks of the GUGA code (`-DDEBUG_`) |
| `BLA_VENDOR` | `OpenBLAS` | BLAS/LAPACK vendor for CMake's `FindLAPACK` |

The program is serial. Set `OPENBLAS_NUM_THREADS=1` when running many instances at once.

## Run

```bash
guga_subspace_solver INPUT
```

With the Python package [`omq`](https://github.com/AI-4-Quantum/omq), point the environment
variable `OMQ_NECI_GUGA` to the executable.

### Input (`guga_subspace_solver_v1`)

A text file of `# key value` lines, optionally followed by a data section. Unknown keys are
errors.

```
# format guga_subspace_solver_v1
# fcidump <path>                 active-space FCIDUMP: h_pq, (pq|rs), core energy, ORBSYM
# stot <int>                     2S (required in the CSF basis; default 0 in the determinant basis)
# irrep <int>                    0-based target irrep, -1: no filter (default -1); ORBSYM labels are
                                 1-based, the irrep of a configuration is the XOR of (ORBSYM-1)
                                 over its singly occupied orbitals
# n_roots <k>                    lowest k states (default 1)
# solver auto|dense|davidson     auto (default): dense diagonalisation up to 200 basis functions
# davidson_tolerance <real>      residual norm (default 1e-10)
# davidson_max_iter <int>        default 1000
# davidson_max_space <int>       search vectors before a restart (default max(50, 4(k + buffer)))
# davidson_verbose yes|no        print the residuals every Davidson iteration
# davidson_preconditioner configuration|diagonal   default: configuration blocks
# davidson_olsen yes|no          Olsen correction (default yes)
# davidson_buffer <int>          extra Ritz pairs tracked (default n_roots)
# neci_davidson no               accepted for compatibility; `yes` is an error (see below)
# prescreen yes|no               default yes: skip configuration pairs whose integrals vanish and
                                 basis-function pairs outside the excitation range
# rdms yes|no                    default yes; no: energies only
# basis csf|sd                   default csf; sd: determinant basis, Slater-Condon rules
# write_vector yes|no            sd only: file `vector` with lines `input_index coefficient`
# configuration_weights yes|no   file `configuration_weights`: occupations and the weight
                                 sum |c|^2 of the CSFs/determinants of each configuration
# output_dir <path>              default .
# configurations full|list       full: all configurations of NELEC electrons in NORB orbitals
# section configurations         (list only) one occupation vector 0/1/2 per line, e.g.
2 2 1 1 0 0
# section determinants           (basis sd only) alpha then beta occupations (0/1) per line;
1 1 0 0  1 0 1 0                 the determinants of one configuration must be contiguous
```

Relative paths are relative to the working directory. Everything after a `# section` line is data.

### Output (in `output_dir`)

* `result`:
  ```
  # format guga_subspace_solver_result_v1
  # status ok | empty_space        (empty_space: fewer basis functions than n_roots)
  # n_configurations <int>         number of configurations read
  # basis csf|sd
  # n_csfs <int>                   basis functions after the irrep filter (CSFs or determinants)
  # stot, # irrep, # n_roots
  # davidson_iterations <int>      0 for the dense solver
  # davidson_matvecs <int>
  # n_nonzero <int>                stored Hamiltonian elements (both triangles; n^2 if dense)
  # time_csf_generation, # time_hamiltonian, # time_davidson, # time_rdms   wall times (s)
  # section energies
  1  -1.0918223309822709E+02       root, total energy (core energy included)
  ```
  In the determinant basis, also `# section occupancies_root_<k>_alpha` and `..._beta` with
  lines `p <n_p,sigma>` (spin-orbital occupations of root k).
* `DMAT.<k>`, `PSMAT.<k>`, `PAMAT.<k>` (unless `# rdms no`): spin-free 1-RDM and symmetric and
  antisymmetric 2-RDM of root k in the packed OpenMolcas format, lines `(I6,G25.17)` with
  `index value` for |value| > 1e-14. With t >= u, v >= x, tu >= vx (triangular indices
  tu = t(t-1)/2 + u) and k = tu(tu-1)/2 + vx:
  `DMAT(tu) = D_tu`, `PSMAT(k) = (G_tuvx + G_tuxv)/2` (`G_tuvv/2` if v = x),
  `PAMAT(k) = (G_tuvx - G_tuxv)/2` (t /= u, v /= x), where
  `D_pq = <E_pq>` and `G_pqrs = <E_pq E_rs> - delta_qr <E_ps>` (trace N(N-1)).
  The I6 index format limits the active space to 52 orbitals.
* `configuration_weights` (root 1) and `configuration_weights.<k>`: per configuration with
  at least one basis function, the occupation vector and the weight.
* `vector`, `vector.<k>` (determinant basis with `# write_vector yes`): input line index of each
  kept determinant and its coefficient. Phase convention: a determinant is the product of its
  creators in ascending spin-orbital order (spatial orbital p: 2p-1 beta, 2p alpha).

## Method

* **CSFs**: for every configuration (of the target irrep) all step vectors with intermediate
  spin b_k >= 0 and final b = 2S, in lexical order of the open-shell couplings; the CSFs of one
  configuration are contiguous.
* **Hamiltonian**: CSF matrix elements with NECI's GUGA routines (`calc_guga_matrix_element`,
  Shavitt graphical rules), only for configuration pairs that differ by at most a double
  excitation. The pre-screen skips configuration pairs whose integrals all vanish and, for
  double excitations, CSF pairs that differ outside the range of the changed orbitals. The
  matrix is stored in CSR format (both triangles).
* **Eigensolver**: dense LAPACK `dsyev` for small spaces, otherwise a restarted block Davidson
  on H minus its lowest diagonal element. Start vectors: the lowest eigenvectors of H on the
  max(200, 4(k + buffer)) basis functions with the lowest diagonal elements plus a small fixed
  pseudo-random part; preconditioner: exact inverse of (H - theta) on the basis functions of each
  configuration (blocks up to 400, else diagonal) with the Olsen correction.
* **RDMs**: exact CSF-space RDMs with NECI's GUGA coupling coefficients over all ordered pairs of
  connected CSFs plus the diagonal terms, accumulated in a dense 2-RDM, hermitised, normalised to
  trace N(N-1); DMAT is its partial trace / (N-1). In the determinant basis the RDMs are computed
  from the operator strings directly (no spin constraint).
* **Determinant mode** (`basis sd`): Slater-Condon rules with NECI's parity convention, the same
  sparse builder, Davidson and RDM layout.

## Tests

`ctest` runs 47 tests (labels `unit` and `regression`; `ctest -L unit`, `ctest -L regression`;
about 90 s with `-j 8` on a loaded 64-core machine, the longest test about 65 s on one core):

* `unit_test_csf_space`: number of CSFs per configuration equals
  f(n_o, S) = (2S+1)/(n_o+1) binom(n_o+1, n_o/2 - S) and a brute-force count (n_o <= 14, all S);
  all step vectors valid (b_k >= 0, final 2S, occupations of the configuration) and distinct;
  full spaces give the Weyl-Paldus dimension, the irrep filter partitions them.
* `unit_test_rdm_identities`: random Hamiltonians, full and truncated lists, several spins and
  roots, CSF and determinant basis: tr D = N, sum_r G_pqrr = (N-1) D_pq, energy from the RDMs
  equals the eigenvalue, and in the CSF basis the 2-RDM trace before normalisation is N(N-1).
* `unit_fci_<system>_2S<k>_irrep<g>` (22 tests, one per line of `tests/data/fci_energies.txt`):
  full-space energies (lowest 1 to 3 roots of the given S and irrep, or no irrep filter) equal
  PySCF full CI to 1e-9, for all test Hamiltonians and 2S = 0 to 8.
* `regression_<case>` (23 cases in `tests/regression`): energies, occupations, DMAT/PSMAT/PAMAT,
  configuration weights (to 1e-10) and determinant-basis vectors (to 1e-9, up to a global sign)
  against reference outputs of the NECI-based binary; dimensions and `n_nonzero` must be equal.
  The cases cover random Hamiltonians and N2 CAS(10,10) (D2h), O2 (6o, 8e), Fe2S2 CAS(10,10)
  (natural and localised orbitals); full and truncated configuration lists; 2S = 0 to 4;
  irrep filter on and off; 1 to 3 roots; dense and Davidson solvers, both preconditioners,
  pre-screen off, energies only, an empty space; and the determinant basis.

Test data (`tests/data`) and how they were made (`tests/tools`):

* `rand_*.FciDmp`: `make_random_fcidumps.py` (random, positive semidefinite two-electron
  integrals with point-group structure, fixed seeds).
* `fci_energies.txt`: `make_fci_references.py` (needs PySCF).
* `tests/regression/*/ref`: `make_references.py NECI_BINARY`, run with the NECI-based
  `guga_subspace_solver` (NECI development fork fkfest/NECI, not public, branch
  feature/guga-subspace-solver, commit 2e887f38f).
  Inputs use the placeholders `@DATA@` and `@OUT@`, filled in by `run_regression.py`.

## Performance

Wall times on a shared 64-core machine (load about 70), both binaries started at the
same time on copies of the same input, one core each, `nice -n 10`, `OPENBLAS_NUM_THREADS=1`;
NECI-based binary built with `-O3 -march=native -mtune=native -funroll-loops`, this code with the
default Release flags. Inputs from the SQD benchmark sets: Fe2S2 with 22 electrons in 16 orbitals,
natural (`fe_no`, irrep 0 of 4) and split-occupation (`fe_split`, C1) orbitals, and N2 with 10
electrons in 18 orbitals (irrep 0); singlet, 1 root, RDMs on. Times in s
(Hamiltonian build / Davidson / RDMs / total wall), peak memory in MB:

| input | CSFs | nonzeros | NECI-based | this code | wall ratio | memory NECI / this |
| --- | ---: | ---: | --- | --- | ---: | --- |
| n2_18_sampled_1e6 | 7768 | 1.6e6 | 1.2 / 0.2 / 4.2 / 6.9 | 0.9 / 0.1 / 2.0 / 3.1 | 0.45 | 154 / 46 |
| n2_18_sampled_1e7 | 26741 | 9.7e6 | 8.7 / 2.6 / 23.8 / 36.4 | 5.8 / 1.5 / 14.1 / 21.6 | 0.59 | 334 / 221 |
| fe_no_sampled_1e4 | 7951 | 2.0e6 | 1.5 / 1.0 / 5.6 / 9.3 | 1.2 / 0.6 / 2.6 / 4.4 | 0.47 | 158 / 51 |
| fe_no_sampled_1e5 | 27553 | 1.3e7 | 9.9 / 11.7 / 30.9 / 53.8 | 8.6 / 4.6 / 16.7 / 30.0 | 0.56 | 401 / 288 |
| fe_no_sampled_1e6 | 78852 | 7.0e7 | 53.6 / 34.0 / 161.5 / 250.7 | 43.1 / 31.4 / 89.1 / 163.7 | 0.65 | 1544 / 1412 |
| fe_split_sampled_1e4 | 16289 | 1.8e7 | 14.5 / 2.4 / 49.2 / 67.2 | 10.4 / 1.8 / 21.1 / 33.3 | 0.50 | 471 / 361 |
| fe_split_sampled_1e5 | 53132 | 1.1e8 | 95.3 / 27.1 / 326.1 / 450.4 | 70.2 / 9.8 / 142.7 / 222.7 | 0.49 | 2343 / 2221 |

Energies were identical to all printed digits, RDM elements agreed to 1.1e-16, and the Davidson
iteration counts were the same. The largest gain is in the RDM step (dense accumulation instead
of NECI's hash lists).

## Differences from the NECI-based tool

* `# neci_davidson yes` (NECI's unrestarted one-root Davidson) is not available and is rejected
  with an error; `# neci_davidson no` is accepted.
* Errors end the program with `error stop` (exit status 1) and a message on stderr.
* The results agree with the NECI-based binary to rounding (regression tests); timings differ.

## Origin in NECI

The GUGA kernels and the solver are adapted from NECI. The GUGA routines are part of the public
NECI; the subspace solver and its driver were written in the NECI development fork
`fkfest/NECI` (not public), branch `feature/guga-subspace-solver`, commit `2e887f38f`, from which
all files were taken:

| here | NECI |
| --- | --- |
| `src/guga_data.F90` | `src/GUGA/guga_data.F90` (excitation types, segment-value functions) |
| `src/guga_bitRepOps.F90` | `src/GUGA/guga_bitRepOps.F90` (CSF information, `identify_excitation`, RDM indices) |
| `src/guga_matrixElements.F90` | `src/GUGA/guga_matrixElements.F90` (`calc_guga_matrix_element` and the exact routines it calls) |
| `src/guga_rdm.F90` | `src/GUGA/guga_rdm.F90` (`add_rdm_from_ij_pair_guga_exact`, `fill_sings_2rdm_guga`, `fill_spawn_rdm_diag_guga`, `fill_molcas_rdms`), with the finalisation of `src/rdm_finalising.F90` and `src/rdm_data_utils.F90` |
| `src/guga_subspace_solver.F90` | `src/GUGA/guga_subspace_solver.F90` |
| `src/main.F90` | `tools/guga_subspace_solver.F90` |
| `src/slater_condon.F90` | follows `src/sltcnd.fpp` and `GetBitExcitation` in `src/DetBitOps.F90` |

NECI's infrastructure is replaced by small modules: `gss_constants` (kinds), `gss_util`
(`near_zero`, `isclose`, `EnumBase_t`, `stop_all`), `gss_system` (system data and integrals as
dense arrays h1(p,q) and <ij|kl>), `gss_bits` (bit strings `ilut(0:nifd)`, two bits per spatial
orbital), a CSR sparse matrix and a dense 2-RDM instead of NECI's `sparse_ham` and the
distributed `rdm_spawn_t` hash lists. Removed: MPI, HDF5, the FCIQMC global state, the
excitation generators and probability weights, lattice models, and NECI's Davidson. Each adapted
file names its origin and its changes in the header; see `NOTICE`.

## How to cite

If you use this program, please cite the paper and the software release:

* H. Brunander, E. Ricci, and W. Dobrautz, "Spin-adapted quantum-selected configuration
  interaction in complete active space self-consistent field calculations" (submitted).
* W. Dobrautz, guga-subspace-solver, version 1.0.0, archived on Zenodo (the DOI
  is listed with the GitHub release; see `CITATION.cff`).

The GUGA implementation in NECI is described in W. Dobrautz, S. D. Smart, and A. Alavi,
J. Chem. Phys. 151, 094104 (2019), doi:10.1063/1.5108908.

## Licence

GNU General Public License, version 3 (`LICENSE`), as NECI. NECI: Copyright (c) 2013, Ali Alavi
and the NECI contributors; modifications and new code: Copyright (c) 2026 Werner Dobrautz (see
`NOTICE`).
