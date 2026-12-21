#!/usr/bin/env python3
"""Create the regression cases tests/regression/<case>/ and their reference outputs.

The references were produced with the NECI-based guga_subspace_solver (fkfest/NECI, branch
feature/guga-subspace-solver, commit 2e887f38f); this script is only needed to regenerate them
and is not run by the tests. Python standard library only.

Usage: make_references.py NECI_BINARY [CASE ...]

Each case directory holds `input`, a guga_subspace_solver_v1 input with the placeholders
@DATA@ (directory of the FCIDUMPs, tests/data) and @OUT@ (output directory), and `ref/` with
every file the NECI-based binary wrote (result, DMAT.k, PSMAT.k, PAMAT.k, configuration
weights, vectors). Configuration and determinant lists are drawn with fixed seeds.
"""

import itertools
import os
import random
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
TESTS = HERE.parent
DATA = TESTS / "data"
REGRESSION = TESTS / "regression"


def read_header(path):
    text = Path(path).read_text().upper()
    head = text.split("&END")[0]

    def value(key):
        part = head.split(key + "=")[1]
        return part
    norb = int(value("NORB").split(",")[0])
    nelec = int(value("NELEC").split(",")[0])
    orbsym = [int(x) for x in value("ORBSYM").replace("\n", " ").split("ISYM")[0].replace(",", " ").split()]
    return norb, nelec, orbsym[:norb]


def all_configurations(norb, nelec):
    return [c for c in itertools.product((0, 1, 2), repeat=norb) if sum(c) == nelec]


def configuration_irrep(conf, orbsym):
    g = 0
    for n, s in zip(conf, orbsym):
        if n == 1:
            g ^= s - 1
    return g


def strings(norb, n):
    return [tuple(1 if p in occ else 0 for p in range(norb)) for occ in itertools.combinations(range(norb), n)]


def pick_configurations(fcidump, count, seed, max_open=None, irrep=None):
    norb, nelec, orbsym = read_header(DATA / fcidump)
    confs = all_configurations(norb, nelec)
    if max_open is not None:
        confs = [c for c in confs if c.count(1) <= max_open]
    if irrep is not None:
        confs = [c for c in confs if configuration_irrep(c, orbsym) == irrep]
    rng = random.Random(seed)
    return sorted(rng.sample(confs, min(count, len(confs))))


def pick_determinants(fcidump, ms2, count, seed):
    """Random determinants with M_s = ms2/2 (all of them if count is None), sorted so that the
    determinants of one configuration are contiguous (as omq does)."""
    norb, nelec, _ = read_header(DATA / fcidump)
    na, nb = (nelec + ms2) // 2, (nelec - ms2) // 2
    dets = [(a, b) for a in strings(norb, na) for b in strings(norb, nb)]
    if count is not None:
        rng = random.Random(seed)
        dets = rng.sample(dets, min(count, len(dets)))
    dets.sort(key=lambda d: (tuple(x + y for x, y in zip(*d)), d))
    return dets


# name: (fcidump, keys, configurations)   configurations: "full", list of tuples or ("sd", dets)
def cases():
    c = {}
    c["rand6_s0_full_irrep"] = ("rand_6o6e.FciDmp", dict(stot=0, irrep=0, n_roots=3, solver="davidson",
                                configuration_weights="yes"), "full")
    c["rand6_s2_full_c1_dense"] = ("rand_6o6e.FciDmp", dict(stot=2, irrep=-1, n_roots=3), "full")
    c["rand6_s0_list"] = ("rand_6o6e.FciDmp", dict(stot=0, irrep=-1, n_roots=2, solver="davidson",
                          configuration_weights="yes"), pick_configurations("rand_6o6e.FciDmp", 40, 1))
    c["rand6_s4_empty_space"] = ("rand_6o6e.FciDmp", dict(stot=4, irrep=-1, n_roots=1),
                                 pick_configurations("rand_6o6e.FciDmp", 10, 2, max_open=2))
    c["rand7_s1_full_irrep_diagprecond"] = ("rand_7o5e.FciDmp", dict(stot=1, irrep=0, n_roots=2, solver="davidson",
                                            davidson_preconditioner="diagonal", davidson_olsen="no"), "full")
    c["rand7_s3_list_dense"] = ("rand_7o5e.FciDmp", dict(stot=3, irrep=1, n_roots=1, solver="dense"),
                                pick_configurations("rand_7o5e.FciDmp", 60, 3))
    c["rand8_s0_full"] = ("rand_8o8e.FciDmp", dict(stot=0, irrep=-1, n_roots=3, solver="davidson",
                          configuration_weights="yes"), "full")
    c["rand8_s4_list_noprescreen"] = ("rand_8o8e.FciDmp", dict(stot=4, irrep=-1, n_roots=2, prescreen="no"),
                                      pick_configurations("rand_8o8e.FciDmp", 300, 4))
    c["rand8_s2_list_nordms"] = ("rand_8o8e.FciDmp", dict(stot=2, irrep=-1, n_roots=2, rdms="no",
                                 configuration_weights="yes"), pick_configurations("rand_8o8e.FciDmp", 200, 5))
    c["rand9_s0_list_irrep"] = ("rand_9o6e.FciDmp", dict(stot=0, irrep=3, n_roots=2),
                                pick_configurations("rand_9o6e.FciDmp", 400, 6))
    c["o2_s2_full_irrep"] = ("o2_qsv.FciDmp", dict(stot=2, irrep=3, n_roots=3, configuration_weights="yes"), "full")
    c["o2_s0_list"] = ("o2_qsv.FciDmp", dict(stot=0, irrep=0, n_roots=2, solver="davidson"),
                       pick_configurations("o2_qsv.FciDmp", 30, 7))
    c["n2_s0_full_irrep"] = ("n2_cas10_d2h.FciDmp", dict(stot=0, irrep=0, n_roots=2), "full")
    c["n2_s2_list_irrep"] = ("n2_cas10_d2h.FciDmp", dict(stot=2, irrep=5, n_roots=1, configuration_weights="yes"),
                             pick_configurations("n2_cas10_d2h.FciDmp", 1500, 8))
    c["n2_s4_list"] = ("n2_cas10_d2h.FciDmp", dict(stot=4, irrep=-1, n_roots=2),
                       pick_configurations("n2_cas10_d2h.FciDmp", 800, 9))
    c["fe2s2no_s0_list"] = ("fe2s2_no.FciDmp", dict(stot=0, irrep=-1, n_roots=2, configuration_weights="yes"),
                            pick_configurations("fe2s2_no.FciDmp", 1500, 10))
    c["fe2s2loc_s2_list"] = ("fe2s2_loc.FciDmp", dict(stot=2, irrep=-1, n_roots=1),
                             pick_configurations("fe2s2_loc.FciDmp", 1000, 11))
    c["fe2s2loc_s4_full"] = ("fe2s2_loc.FciDmp", dict(stot=4, irrep=-1, n_roots=1), "full")
    c["sd_rand6_ms0"] = ("rand_6o6e.FciDmp", dict(irrep=-1, n_roots=2, solver="davidson", basis="sd",
                         write_vector="yes", configuration_weights="yes"),
                         ("sd", pick_determinants("rand_6o6e.FciDmp", 0, 60, 12)))
    c["sd_rand7_ms1_irrep"] = ("rand_7o5e.FciDmp", dict(irrep=0, n_roots=1, basis="sd", write_vector="yes"),
                               ("sd", pick_determinants("rand_7o5e.FciDmp", 1, 100, 13)))
    c["sd_o2_ms2_full_irrep"] = ("o2_qsv.FciDmp", dict(stot=2, irrep=3, n_roots=2, basis="sd", write_vector="yes"),
                                 ("sd", pick_determinants("o2_qsv.FciDmp", 2, None, 14)))
    c["sd_n2_ms0_irrep"] = ("n2_cas10_d2h.FciDmp", dict(irrep=0, n_roots=1, basis="sd", write_vector="yes"),
                            ("sd", pick_determinants("n2_cas10_d2h.FciDmp", 0, 2000, 15)))
    c["sd_fe2s2no_ms0"] = ("fe2s2_no.FciDmp", dict(irrep=-1, n_roots=2, solver="davidson", basis="sd",
                           configuration_weights="yes"),
                           ("sd", pick_determinants("fe2s2_no.FciDmp", 0, 3000, 16)))
    return c


def write_input(path, fcidump, keys, confs, data, out):
    lines = ["# format guga_subspace_solver_v1", f"# fcidump {data}/{fcidump}"]
    for k, v in keys.items():
        lines.append(f"# {k} {v}")
    lines.append(f"# output_dir {out}")
    if isinstance(confs, tuple):
        lines.append("# section determinants")
        lines += [" ".join(map(str, a + b)) for a, b in confs[1]]
    elif confs == "full":
        lines.append("# configurations full")
    else:
        lines += ["# configurations list", "# section configurations"]
        lines += [" ".join(map(str, c)) for c in confs]
    Path(path).write_text("\n".join(lines) + "\n")


def main():
    neci = Path(sys.argv[1]).resolve()
    wanted = sys.argv[2:]
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    for name, (fcidump, keys, confs) in cases().items():
        if wanted and name not in wanted:
            continue
        case = REGRESSION / name
        if case.exists():
            shutil.rmtree(case)
        (case / "ref").mkdir(parents=True)
        write_input(case / "input", fcidump, keys, confs, "@DATA@", "@OUT@")
        with tempfile.TemporaryDirectory() as tmp:
            write_input(Path(tmp) / "input", fcidump, keys, confs, DATA, tmp)
            run = subprocess.run([str(neci), "input"], cwd=tmp, capture_output=True, text=True, env=env)
            if run.returncode != 0:
                sys.exit(f"{name}: NECI binary failed:\n{run.stdout[-2000:]}\n{run.stderr[-2000:]}")
            for f in sorted(Path(tmp).iterdir()):
                if f.name != "input":
                    shutil.copy(f, case / "ref" / f.name)
        status = [l for l in (case / "ref" / "result").read_text().splitlines() if l.startswith("# n_csfs")]
        print(name, status[0] if status else "", flush=True)


if __name__ == "__main__":
    main()
