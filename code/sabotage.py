#!/usr/bin/env python3
"""Paired fault-injection controls for proca_cert.c.

Usage: python3 sabotage.py <existing build directory>

Each row injects one fault (-DSABOTAGE=k) and names the gate that must reject it.
The same slabs are also run with SABOTAGE=0, and that control must end in ALL PASS.
A row counts only if the control passes, the faulty run ends in a nonzero exit
status, and the message of the named gate appears in the faulty run and not in
the control. Two processes run at a time.
"""
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
FLAGS = ("-std=c99 -fno-fast-math -ffp-contract=off -frounding-math -mno-fma "
         "-fno-builtin -O2").split()

# (fault, first slab, end slab, message of the named gate, what is changed)
CASES = [
    (1, 5, 6, "matching FAIL", "centre of the branch polynomial shifted by 2^-20"),
    (2, 3, 5, "glue FAIL", "branch jump of 2^-20 between neighbouring slabs"),
    (3, 5, 6, "GATE binding FAIL", "sign of the binding function reversed"),
    (4, 16, 17, "GATE vprime FAIL", "sign of V' reversed on the critical slab"),
    (5, 16, 17, "bracket FAIL", "left end of the critical bracket moved to s = 1/2"),
    (6, 15, 19, "order FAIL", "sign of V reversed on slab 18, after the critical slab"),
    (7, 5, 6, "GATE profile FAIL", "sign of y reversed"),
    (8, 5, 6, "GATE jacobian FAIL", "sign of the J enclosure on the first interval reversed"),
    (9, 5, 6, "GATE jtail FAIL", "tail seed of the mass variation enlarged 10^7 times"),
    (10, 5, 6, "GATE index FAIL", "zero count of J changed by one"),
    (11, 16, 17, "GATE onecrit FAIL", "a second critical slab counted"),
    (12, 5, 6, "integrate FAIL", "error radius 1 put into the solution for x > 4"),
]


def run(exe, a, b):
    p = subprocess.run([exe, str(a), str(b)], capture_output=True, text=True)
    return p.returncode, p.stdout


def build(d, k):
    exe = os.path.join(d, "sab_%d" % k)
    subprocess.run(["gcc", *FLAGS, "-DSABOTAGE=%d" % k, "-o", exe,
                    os.path.join(HERE, "proca_cert.c")], check=True)
    return exe


def main():
    d = sys.argv[1]
    ranges = sorted({(a, b) for _, a, b, _, _ in CASES})
    with ThreadPoolExecutor(2) as ex:
        exes = list(ex.map(lambda k: build(d, k), range(len(CASES) + 1)))
        jobs = {("c", r): ex.submit(run, exes[0], *r) for r in ranges}
        jobs.update({k: ex.submit(run, exes[k], a, b) for k, a, b, _, _ in CASES})
        res = {k: f.result() for k, f in jobs.items()}
    good = 0
    for k, a, b, gate, what in CASES:
        rc0, out0 = res["c", (a, b)]
        rc1, out1 = res[k]
        control = rc0 == 0 and "ALL PASS" in out0 and gate not in out0
        fault = rc1 != 0 and "ALL FAIL" in out1 and gate in out1
        good += control and fault
        print("%2d slabs %2d..%2d  control %s  fault %s at [%s]  %s" % (
            k, a, b - 1, "PASS" if control else "BAD",
            "REJECTED" if fault else "NOT REJECTED", gate, what))
        assert rc0 == 0 and control
        assert rc1 != 0 and fault
    print("paired controls: %d/%d" % (good, len(CASES)))
    return 0 if good == len(CASES) else 1


if __name__ == "__main__":
    sys.exit(main())
