#!/usr/bin/env python3
"""Compare an earlier EnKF_MS executable and a library-based executable.

Both must use the same compiler/options, BLAS, FFTW and sampling library.
Each case is run in an isolated directory with the same stored random seed.
Normal text outputs are compared byte-for-byte. If high-precision snapshots
from snapshot_main.py are available, compare every model member/time/grid
value and every accepted IES cost as binary64, with explicit tolerances.
"""
import argparse
from array import array
from dataclasses import dataclass, replace
import itertools
from fnmatch import fnmatch
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile


@dataclass(frozen=True)
class Case:
    name: str
    old: str = "F"
    method: str = "MDA"
    steps: int = 1
    mode: int = 10
    cov: str = "diagonal"
    local: int = 0
    sim: str = "F"
    members: int = 12
    times: int = 6
    window: int = 2
    spin: int = 1
    ocean_obs: int = 5
    atmos_obs: int = 3
    step: float = 0.5
    exact: str = "T"
    inflate: str = "0 1.0"
    covlength: float = 0.05
    globals: str = "T"
    obs_interval: int = 1


def cases(extended):
    # Both analysis modes, Gaussian and diagonal errors, ES/ES-MDA/IES,
    # regression or final resimulation; short, partial final window.
    for (method, steps), mode, cov, sim in itertools.product(
            [("MDA", 1), ("MDA", 3), ("IES", 5)], [10, 13],
            ["diagonal", "gaussian"], ["F", "T"]):
        name = f"{method}{steps}-{mode}-{cov[:3]}-{sim}"
        yield Case(name, method=method, steps=steps, mode=mode, cov=cov, sim=sim)
    # All legacy inversion modes plus the application-specific localization,
    # sample vs known R, and inflation paths.
    for mode in [10, 11, 12, 13, 21, 22, 23]:
        yield Case(f"old-global-{mode}", old="T", mode=mode, cov="gaussian")
    yield Case("old-distance-21", old="T", mode=21, cov="gaussian", local=1)
    yield Case("old-adaptive-23", old="T", mode=23, local=2, exact="F")
    yield Case("old-sample-13", old="T", mode=13, exact="F", inflate="1 1.01")
    if extended:
        # Longer, paper-like windows and observation counts; ensemble sizes
        # are reduced so that this comparison can be run on a workstation.
        base = Case("long", members=32, times=100, window=5, spin=50,
                    ocean_obs=40, atmos_obs=10, obs_interval=2, covlength=4.0,
                    steps=4, step=1.0, globals="T")
        for (method, mode), sim in itertools.product(
                [("MDA", 10), ("MDA", 13), ("IES", 10), ("IES", 13)], ["F", "T"]):
            yield replace(base, name=f"long-{method}-{mode}-{sim}",
                          method=method, mode=mode, sim=sim)


def input_text(case):
    c = case
    return f"""#1.1 comparison
result
{c.members}
{c.times}
{c.window}
{c.spin} {c.spin}
{c.globals}
#1
10.0
10.0
0
#2
F
1.0
1.0
0.0
0.0
0.3
0.3
#3
{c.ocean_obs}
{c.atmos_obs}
{max(1, c.spin)}
{max(1, c.spin)}
{c.obs_interval}
{c.obs_interval}
#4
{c.old}
{c.method}
{c.steps}
{c.step}
{c.mode}
F
{c.sim}
0.99
{c.cov}
{c.covlength}
{c.exact}
F
{c.inflate}
#5
{c.local}
20.0
0.5
T
2.0
#6
32.0
-1.0
-0.5
0.003
0.0
1.0
256.0
-1.0
-1.0
0.003
0.0
1.0
1.0
"""


def run(exe, directory, case, seed, threads, wisdom=None):
    directory.mkdir()
    (directory / "infile.in").write_text(input_text(case))
    shutil.copyfile(seed, directory / "seed.dat")
    if wisdom is not None:
        shutil.copyfile(wisdom, directory / "compare_fftw.wisdom")
    env = dict(os.environ, OMP_NUM_THREADS=str(threads),
               OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", BLIS_NUM_THREADS="1")
    with (directory / "run.log").open("w") as log:
        proc = subprocess.run([str(exe)], cwd=directory, env=env,
                              stdout=log, stderr=subprocess.STDOUT)
    if proc.returncode:
        raise RuntimeError(f"{case.name}: {exe} failed:\n"
                           + (directory / "run.log").read_text()[-3000:])
    return directory / "result"


def compare_binary(first, second, atol, rtol):
    # Native-endian double precision stream files produced by the same
    # toolchain. Process chunks to keep memory independent of ensemble size.
    if first.stat().st_size != second.stat().st_size or first.stat().st_size % 8:
        raise RuntimeError(f"snapshot size mismatch: {first.name}")
    maxabs = maxscaled = 0.0
    different = count = 0
    remaining = first.stat().st_size // 8
    try:
        import numpy as np
    except ImportError:
        np = None
    with first.open("rb") as fa, second.open("rb") as fb:
        while remaining:
            n = min(remaining, 262144)
            if np is not None:
                a = np.fromfile(fa, dtype=np.float64, count=n)
                b = np.fromfile(fb, dtype=np.float64, count=n)
                if not (np.isfinite(a).all() and np.isfinite(b).all()):
                    raise RuntimeError(f"nonfinite snapshot values: {first.name}")
                diff = np.abs(a-b)
                limit = atol + rtol*np.maximum(np.abs(a), np.abs(b))
                maxabs = max(maxabs, float(diff.max()))
                maxscaled = max(maxscaled, float((diff/limit).max()))
                different += int(np.count_nonzero(a != b))
            else:
                a, b = array("d"), array("d")
                a.fromfile(fa, n)
                b.fromfile(fb, n)
                for x, y in zip(a, b):
                    if not (math.isfinite(x) and math.isfinite(y)):
                        raise RuntimeError(f"nonfinite snapshot values: {first.name}")
                    delta = abs(x-y)
                    maxabs = max(maxabs, delta)
                    maxscaled = max(maxscaled, delta/(atol+rtol*max(abs(x), abs(y))))
                    different += (x != y)
            count += n
            remaining -= n
    return maxabs, maxscaled, different, count


def rejection_pattern(log):
    # Compare the accept/reject sequence, not the printed cost precision.
    result = []
    rejected = False
    for line in log.read_text().splitlines():
        if "IES: trial rejected;" in line:
            rejected = True
        if re.match(r"IES: trial\s+\d+, accepted cost=", line):
            result.append(rejected)
            rejected = False
    return result


def compare_case(case, exe1, exe2, seed, args):
    with tempfile.TemporaryDirectory(prefix=f"enkf-{case.name}-") as tmp:
        root = Path(tmp)
        a = run(exe1, root/"before", case, seed, args.threads)
        wisdom = a.parent/"compare_fftw.wisdom" if args.full_state else None
        if wisdom is not None and not wisdom.is_file():
            raise RuntimeError("baseline did not provide FFTW wisdom; use snapshot_main.py")
        b = run(exe2, root/"after", case, seed, args.threads, wisdom=wisdom)
        files_a = {p.name for p in a.glob("*.dat")}
        files_b = {p.name for p in b.glob("*.dat")}
        if files_a != files_b or not {"rmse.dat", "rmset.dat"} <= files_a:
            raise RuntimeError(f"{case.name}: output file sets differ")
        if case.method == "IES" and "costf.dat" not in files_a:
            raise RuntimeError(f"{case.name}: missing IES costs")
        mismatches = [f for f in sorted(files_a) if (a/f).read_bytes() != (b/f).read_bytes()]
        for f in files_a:
            for where in (a, b):
                if re.search(rb"(?i)(?:nan|infinity|\*{4,})", (where/f).read_bytes()):
                    raise RuntimeError(f"{case.name}: nonfinite output {f}")
        if rejection_pattern(a.parent/"run.log") != rejection_pattern(b.parent/"run.log"):
            raise RuntimeError(f"{case.name}: IES trial rejection pattern changed")
        snapshot = ""
        bad = False
        maxabs = maxscaled = 0.0
        if args.full_state:
            for filename in ("compare_state.bin", "compare_cost.bin"):
                x, y = a/filename, b/filename
                if not (x.is_file() and y.is_file()):
                    raise RuntimeError("missing full-precision snapshots; use snapshot_main.py")
                absolute, scaled, ndiff, count = compare_binary(x, y, args.atol, args.rtol)
                maxabs, maxscaled = max(maxabs, absolute), max(maxscaled, scaled)
                snapshot += f" {filename}: max_abs={absolute:.3e}, different={ndiff}/{count};"
                bad |= scaled > 1.0
        if mismatches or bad:
            raise RuntimeError(f"{case.name}: mismatch: {mismatches};{snapshot}"
                               f" scaled error={maxscaled:.3e}")
        print(f"{case.name}: identical {len(files_a)} text outputs;{snapshot}", flush=True)
        return maxabs, maxscaled, sum(rejection_pattern(a.parent/"run.log"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("--seed-file", type=Path,
                        default=Path(__file__).resolve().parents[2]/"Example/seed.dat")
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--extended", action="store_true")
    parser.add_argument("--case", action="append", default=[],
                        help="only run cases matching this shell glob (repeatable)")
    parser.add_argument("--full-state", action="store_true",
                        help="require binary64 snapshots from both executables")
    parser.add_argument("--atol", type=float, default=1.e-12)
    parser.add_argument("--rtol", type=float, default=1.e-12)
    args = parser.parse_args()
    if args.threads < 1 or not (math.isfinite(args.atol) and args.atol > 0
                                and math.isfinite(args.rtol) and args.rtol >= 0):
        parser.error("invalid threads or tolerances")
    a, b, seed = args.baseline.resolve(), args.candidate.resolve(), args.seed_file.resolve()
    if not (a.is_file() and b.is_file() and seed.is_file()):
        parser.error("baseline, candidate and seed file must exist")
    total = rejects = 0
    maxabs = maxscaled = 0.0
    selected = [case for case in cases(args.extended)
                if not args.case or any(fnmatch(case.name, pattern) for pattern in args.case)]
    if not selected:
        parser.error("no matching comparison cases")
    for case in selected:
        delta, scaled, r = compare_case(case, a, b, seed, args)
        maxabs, maxscaled = max(maxabs, delta), max(maxscaled, scaled)
        total += 1
        rejects += r
    print(f"PASS: {total} matched experiments; {rejects} rejected IES trials")
    if args.full_state:
        print(f"Largest binary64 absolute difference: {maxabs:.3e};"
              f" largest fraction of tolerance: {maxscaled:.3e}")


if __name__ == "__main__":
    main()
