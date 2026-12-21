#!/usr/bin/env python3
"""Full-space energies against full CI (stdlib only).

Usage: check_fci.py BINARY DATA_DIR WORK_DIR [--tol 1e-9] [--only FCIDUMP STOT IRREP]

For every line `fcidump stot irrep n_roots E_1 ... E_n` of DATA_DIR/fci_energies.txt (PySCF FCI,
see make_fci_references.py) the solver is run on all configurations (`configurations full`,
CSF basis, no RDMs) and its lowest n_roots energies must equal the FCI energies to `tol`.
With --only, just that target (ctest runs one test per target).
"""

import argparse
import os
import subprocess
import sys
from pathlib import Path


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("binary")
    ap.add_argument("data")
    ap.add_argument("work")
    ap.add_argument("--tol", type=float, default=1e-9)
    ap.add_argument("--only", nargs=3, metavar=("FCIDUMP", "STOT", "IRREP"))
    a = ap.parse_args()
    data, work = Path(a.data).resolve(), Path(a.work)
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    failed, worst, checked = 0, 0.0, 0
    for line in (data / "fci_energies.txt").read_text().splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        t = line.split()
        name, stot, irrep, nroots = t[0], int(t[1]), int(t[2]), int(t[3])
        if a.only and t[:3] != a.only:
            continue
        ref = [float(x) for x in t[4:]]
        checked += 1
        out = work / f"{Path(name).stem}_s{stot}_i{irrep}"
        out.mkdir(parents=True, exist_ok=True)
        (out / "input").write_text("\n".join([
            "# format guga_subspace_solver_v1", f"# fcidump {data / name}", f"# stot {stot}",
            f"# irrep {irrep}", f"# n_roots {nroots}", "# rdms no", "# davidson_tolerance 1e-10",
            f"# output_dir {out.resolve()}", "# configurations full"]) + "\n")
        run = subprocess.run([a.binary, "input"], cwd=out, capture_output=True, text=True, env=env)
        energies = []
        if run.returncode == 0:
            sec = False
            for l in (out / "result").read_text().splitlines():
                if l.startswith("# section"):
                    sec = l.split()[2] == "energies"
                elif sec and l.strip():
                    energies.append(float(l.split()[1]))
        ok = len(energies) == nroots
        dev = max(abs(x - y) for x, y in zip(energies, ref)) if ok else float("inf")
        ok = ok and dev <= a.tol
        worst = max(worst, dev)
        failed += not ok
        print(f"{'PASS' if ok else 'FAIL'} {name} 2S={stot} irrep={irrep} roots={nroots} max|E-E_FCI|={dev:.2e}")
    print(f"MAXDEV fci energy={worst:.3e}")
    if checked == 0:
        print("FAIL no matching target")
    sys.exit(1 if failed or checked == 0 else 0)


if __name__ == "__main__":
    main()
