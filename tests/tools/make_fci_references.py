#!/usr/bin/env python3
"""Full-CI reference energies with PySCF for tests/data/fci_energies.txt.

Not needed to run the tests (the file is committed). Needs PySCF and NumPy, e.g.
    /path/to/venv/bin/python -I tests/tools/make_fci_references.py tests/data

For every target (FCIDUMP, 2S, irrep or -1, number of roots) the lowest states of total spin S
are computed in the M_s = S determinant space (point-group symmetry-adapted FCI if an irrep is
given). For S = 0 the singlet-adapted solver direct_spin0 (c_ab = c_ba: even S only) is used,
for S > 0 the M_s = S space with a spin penalty (fix_spin_) that moves the other spins up.
For S = 0 extra roots (3, else 12, else 24) are computed and the states with S > 0 dropped. Every state kept
is checked to have <S^2> = S(S+1) and to be an eigenstate of the penalty-free Hamiltonian.

Output lines: `fcidump stot irrep n_roots E_1 ... E_n` (total energies, core energy included).
"""

import sys
from pathlib import Path

import numpy as np
from pyscf import fci
from pyscf.tools import fcidump

TARGETS = [
    ("rand_6o6e.FciDmp", 0, 0, 3),
    ("rand_6o6e.FciDmp", 2, -1, 3),
    ("rand_6o6e.FciDmp", 4, 2, 1),
    ("rand_6o6e.FciDmp", 6, -1, 1),
    ("rand_7o5e.FciDmp", 1, 0, 2),
    ("rand_7o5e.FciDmp", 3, 1, 2),
    ("rand_7o5e.FciDmp", 5, -1, 1),
    ("rand_8o8e.FciDmp", 0, -1, 3),
    ("rand_8o8e.FciDmp", 2, -1, 2),
    ("rand_8o8e.FciDmp", 4, -1, 2),
    ("rand_9o6e.FciDmp", 0, 3, 2),
    ("rand_9o6e.FciDmp", 2, 0, 1),
    ("o2_qsv.FciDmp", 2, 3, 3),
    ("o2_qsv.FciDmp", 0, 0, 2),
    ("o2_qsv.FciDmp", 4, -1, 1),
    ("n2_cas10_d2h.FciDmp", 0, 0, 2),
    ("n2_cas10_d2h.FciDmp", 2, 5, 1),
    ("n2_cas10_d2h.FciDmp", 4, -1, 1),
    ("fe2s2_no.FciDmp", 0, -1, 1),
    ("fe2s2_no.FciDmp", 2, -1, 1),
    ("fe2s2_loc.FciDmp", 4, -1, 1),
    ("fe2s2_loc.FciDmp", 8, -1, 1),
]


def solve(path, stot, irrep, nroots):
    # singlets: more roots if the even-S space of direct_spin0 has S = 2, 4, ... states low down
    for extra in ([3, 12, 24] if stot == 0 else [0]):
        e = solve_roots(path, stot, irrep, nroots, extra)
        if len(e) >= nroots:
            return e[:nroots]
    raise RuntimeError(f"not enough states of spin {stot}/2: {path} irrep {irrep}")


def solve_roots(path, stot, irrep, nroots, extra):
    d = fcidump.read(str(path))
    norb, nelec = d["NORB"], d["NELEC"]
    h1, eri, ecore = d["H1"], d["H2"], d["ECORE"]
    nelec_ab = ((nelec + stot) // 2, (nelec - stot) // 2)
    s = stot / 2
    if irrep >= 0:
        orbsym = np.asarray(d["ORBSYM"]) - 1
        cis = (fci.direct_spin0_symm if stot == 0 else fci.direct_spin1_symm).FCI()
        cis.orbsym = orbsym
        cis.wfnsym = irrep
    else:
        cis = (fci.direct_spin0 if stot == 0 else fci.direct_spin1).FCI()
    if stot > 0:
        cis = fci.addons.fix_spin_(cis, shift=2.0, ss=s * (s + 1))
    cis.conv_tol = 1e-13
    cis.max_cycle = 2000
    cis.max_space = max(30, 4 * (nroots + extra))
    nsolve = nroots + extra
    cis.nroots = nsolve
    cis.spin = stot
    e, c = cis.kernel(h1, eri, norb, nelec_ab, ecore=ecore, nroots=nsolve)
    e = np.atleast_1d(e)
    c = c if nsolve > 1 else [c]
    h2e = fci.direct_spin1.absorb_h1e(h1, eri, norb, nelec_ab, 0.5)
    keep = []
    for k in range(nsolve):
        ss, _ = fci.spin_op.spin_square0(c[k], norb, nelec_ab)
        if abs(ss - s * (s + 1)) > 1e-8:
            assert stot == 0 and abs(ss - s * (s + 1)) > 1.0, (path, stot, irrep, k, ss)
            continue
        hc = fci.direct_spin1.contract_2e(h2e, c[k], norb, nelec_ab) + ecore * c[k]
        resid = np.linalg.norm(hc - e[k] * c[k])
        assert resid < 1e-6, (path, stot, irrep, k, resid)
        keep.append(e[k])
    return keep


def main():
    data = Path(sys.argv[1])
    partial = data / "fci_energies.txt.partial"  # finished targets, reused after an interruption
    done = {}
    if partial.exists():
        for line in partial.read_text().splitlines():
            done[tuple(line.split()[:4])] = line
    lines = []
    for name, stot, irrep, nroots in TARGETS:
        key = (name, str(stot), str(irrep), str(nroots))
        if key not in done:
            e = solve(data / name, stot, irrep, nroots)
            done[key] = f"{name} {stot} {irrep} {nroots} " + " ".join(f"{x:.15f}" for x in e)
            with partial.open("a") as f:
                f.write(done[key] + "\n")
        lines.append(done[key])
        print(lines[-1], flush=True)
    (data / "fci_energies.txt").write_text(
        "# fcidump stot irrep n_roots energies (PySCF FCI, tests/tools/make_fci_references.py)\n"
        + "\n".join(lines) + "\n")
    partial.unlink()


if __name__ == "__main__":
    main()
