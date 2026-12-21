#!/usr/bin/env python3
"""Write the random test Hamiltonians tests/data/rand_*.FciDmp (Python standard library only).

The integrals are random but physically shaped: h1 has increasing diagonal orbital energies and
small couplings, the two-electron integrals are positive semidefinite, (pq|rs) = sum_L B^L_pq B^L_rs
with symmetric B^L, and they respect the point-group labels ORBSYM (1-based, product = XOR of the
0-based labels): h1(p,q) = 0 unless sym(p) = sym(q), (pq|rs) = 0 unless
sym(p) ^ sym(q) ^ sym(r) ^ sym(s) = 0. Fixed seeds make the files reproducible.

Usage: make_random_fcidumps.py OUTPUT_DIR
"""

import random
import sys
from pathlib import Path

SYSTEMS = [
    # name, norb, nelec, ms2, orbsym (1-based), isym (0-based), seed
    ("rand_6o6e", 6, 6, 0, [1, 2, 1, 3, 4, 1], 0, 11),
    ("rand_7o5e", 7, 5, 1, [1, 1, 2, 1, 3, 2, 4], 0, 12),
    ("rand_8o8e", 8, 8, 0, [1, 1, 1, 1, 1, 1, 1, 1], 0, 13),
    ("rand_9o6e", 9, 6, 0, [1, 2, 3, 4, 1, 2, 3, 4, 1], 0, 14),
]


def make(norb, orbsym, seed):
    rng = random.Random(seed)
    sym = [s - 1 for s in orbsym]
    h1 = [[0.0] * norb for _ in range(norb)]
    for p in range(norb):
        h1[p][p] = -2.0 + 0.45 * p + 0.1 * rng.uniform(-1, 1)
        for q in range(p):
            if sym[p] == sym[q]:
                h1[p][q] = h1[q][p] = 0.15 * rng.uniform(-1, 1)
    nvec = norb * (norb + 1) // 2
    vecs = []
    for _ in range(nvec):
        g = rng.randrange(8)  # irrep of the auxiliary function
        b = [[0.0] * norb for _ in range(norb)]
        for p in range(norb):
            for q in range(p + 1):
                if sym[p] ^ sym[q] == g:
                    scale = 0.35 if p == q else 0.12
                    b[p][q] = b[q][p] = scale * rng.uniform(-1, 1) / (1.0 + 0.15 * abs(p - q))
        vecs.append(b)
    eri = {}
    for p in range(norb):
        for q in range(p + 1):
            pq = p * (p + 1) // 2 + q
            for r in range(norb):
                for s in range(r + 1):
                    rs = r * (r + 1) // 2 + s
                    if rs > pq or sym[p] ^ sym[q] ^ sym[r] ^ sym[s]:
                        continue
                    eri[(p, q, r, s)] = sum(b[p][q] * b[r][s] for b in vecs)
    return h1, eri


def write(path, norb, nelec, ms2, orbsym, isym, h1, eri, ecore):
    lines = [f" &FCI NORB={norb:3d},NELEC={nelec:3d},MS2={ms2:3d},",
             "  ORBSYM=" + ",".join(str(s) for s in orbsym) + ",",
             f"  ISYM={isym},", " &END"]
    for (p, q, r, s), v in eri.items():
        if abs(v) > 1e-15:
            lines.append(f"{v:24.16e} {p + 1:4d} {q + 1:4d} {r + 1:4d} {s + 1:4d}")
    for p in range(norb):
        for q in range(p + 1):
            if abs(h1[p][q]) > 1e-15:
                lines.append(f"{h1[p][q]:24.16e} {p + 1:4d} {q + 1:4d}    0    0")
    lines.append(f"{ecore:24.16e}    0    0    0    0")
    Path(path).write_text("\n".join(lines) + "\n")


def main():
    out = Path(sys.argv[1])
    out.mkdir(parents=True, exist_ok=True)
    for name, norb, nelec, ms2, orbsym, isym, seed in SYSTEMS:
        h1, eri = make(norb, orbsym, seed)
        write(out / f"{name}.FciDmp", norb, nelec, ms2, orbsym, isym, h1, eri, 1.25)


if __name__ == "__main__":
    main()
