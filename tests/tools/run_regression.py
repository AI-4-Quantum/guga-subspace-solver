#!/usr/bin/env python3
"""Run one regression case and compare all outputs with the stored reference (stdlib only).

Usage: run_regression.py BINARY CASE_DIR DATA_DIR WORK_DIR [--tol 1e-10] [--vec-tol 1e-9]

CASE_DIR/input is a guga_subspace_solver_v1 input with the placeholders @DATA@ and @OUT@;
CASE_DIR/ref holds the reference outputs (from the NECI-based binary). Compared:
  * result: status, dimensions and n_nonzero exactly; energies and (determinant basis)
    occupancies to `tol`; Davidson iteration counts and timings are not compared,
  * DMAT.k, PSMAT.k, PAMAT.k (missing elements count as zero), configuration_weights*: to `tol`,
  * vector*: same determinant indices, coefficients to `vec_tol` up to one global sign.
The set of output files must equal the set of reference files.
Prints one line `MAXDEV <case> energy=.. rdm=.. weights=.. occupancies=.. vector=..`.
"""

import argparse
import os
import subprocess
import sys
from pathlib import Path

EXACT_KEYS = ["format", "status", "n_configurations", "basis", "n_csfs", "stot", "irrep", "n_roots", "n_nonzero"]


def fnum(s):
    return float(s.replace("D", "E").replace("d", "e"))


def parse_result(path):
    header, sections, current = {}, {}, None
    for line in Path(path).read_text().splitlines():
        if not line.strip():
            continue
        if line.startswith("# section"):
            current = line.split()[2]
            sections[current] = {}
        elif line.startswith("#"):
            parts = line[1:].split(None, 1)
            header[parts[0]] = parts[1].strip() if len(parts) > 1 else ""
        elif current is not None:
            k, v = line.split()
            sections[current][int(k)] = fnum(v)
    return header, sections


def parse_packed(path):
    out = {}
    for line in Path(path).read_text().splitlines():
        t = line.split()
        if t:
            out[int(t[0])] = fnum(t[1])
    return out


def parse_rows(path):
    return [line.split() for line in Path(path).read_text().splitlines() if line.strip()]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("binary")
    ap.add_argument("case")
    ap.add_argument("data")
    ap.add_argument("work")
    ap.add_argument("--tol", type=float, default=1e-10)
    ap.add_argument("--vec-tol", type=float, default=1e-9)
    a = ap.parse_args()
    case, work = Path(a.case), Path(a.work)
    work.mkdir(parents=True, exist_ok=True)
    for f in work.iterdir():
        if f.is_file():
            f.unlink()
    text = (case / "input").read_text().replace("@DATA@", str(Path(a.data).resolve())).replace("@OUT@", str(work.resolve()))
    (work / "input").write_text(text)
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    run = subprocess.run([a.binary, "input"], cwd=work, capture_output=True, text=True, env=env)
    if run.returncode != 0:
        print(run.stdout[-3000:], run.stderr[-3000:])
        sys.exit(f"FAIL {case.name}: exit status {run.returncode}")

    fails = []
    dev = {"energy": 0.0, "rdm": 0.0, "weights": 0.0, "occupancies": 0.0, "vector": 0.0}
    ref_files = {f.name for f in (case / "ref").iterdir()}
    out_files = {f.name for f in work.iterdir()} - {"input"}
    if ref_files != out_files:
        fails.append(f"output files differ: missing {sorted(ref_files - out_files)}, extra {sorted(out_files - ref_files)}")

    for name in sorted(ref_files & out_files):
        ref, new = case / "ref" / name, work / name
        stem = name.split(".")[0]
        if name == "result":
            hr, sr = parse_result(ref)
            hn, sn = parse_result(new)
            for k in EXACT_KEYS:
                if hr.get(k) != hn.get(k):
                    fails.append(f"result: {k} {hn.get(k)} (reference {hr.get(k)})")
            if set(sr) != set(sn):
                fails.append(f"result: sections {sorted(sn)} (reference {sorted(sr)})")
            for sec in set(sr) & set(sn):
                kind = "energy" if sec == "energies" else "occupancies"
                if set(sr[sec]) != set(sn[sec]):
                    fails.append(f"result: section {sec} has different indices")
                    continue
                d = max([abs(sr[sec][k] - sn[sec][k]) for k in sr[sec]] or [0.0])
                dev[kind] = max(dev[kind], d)
        elif stem in ("DMAT", "PSMAT", "PAMAT"):
            r, n = parse_packed(ref), parse_packed(new)
            d = max([abs(r.get(k, 0.0) - n.get(k, 0.0)) for k in set(r) | set(n)] or [0.0])
            dev["rdm"] = max(dev["rdm"], d)
        elif stem == "configuration_weights":
            r, n = parse_rows(ref), parse_rows(new)
            if len(r) != len(n) or any(x[:-1] != y[:-1] for x, y in zip(r, n)):
                fails.append(f"{name}: different configurations")
                continue
            d = max([abs(fnum(x[-1]) - fnum(y[-1])) for x, y in zip(r, n)] or [0.0])
            dev["weights"] = max(dev["weights"], d)
        elif stem == "vector":
            r, n = parse_rows(ref), parse_rows(new)
            if [x[0] for x in r] != [y[0] for y in n]:
                fails.append(f"{name}: different determinant indices")
                continue
            rv, nv = [fnum(x[1]) for x in r], [fnum(y[1]) for y in n]
            big = max(range(len(rv)), key=lambda i: abs(rv[i]))
            sgn = 1.0 if rv[big] * nv[big] >= 0 else -1.0
            d = max(abs(x - sgn * y) for x, y in zip(rv, nv))
            dev["vector"] = max(dev["vector"], d)
        else:
            fails.append(f"{name}: unexpected output file")

    for kind, d in dev.items():
        tol = a.vec_tol if kind == "vector" else a.tol
        if d > tol:
            fails.append(f"max deviation of {kind} {d:.3e} > {tol:.1e}")
    print(f"MAXDEV {case.name} " + " ".join(f"{k}={v:.3e}" for k, v in dev.items()))
    if fails:
        for f in fails:
            print("FAIL", f)
        sys.exit(1)
    print(f"PASS {case.name}")


if __name__ == "__main__":
    main()
