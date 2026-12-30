"""Check the tetrahedral calibration on one payee of an archived returned flight."""

from fractions import Fraction
import gzip
from itertools import permutations
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PARTICLES = next(p for p in HERE.parents if p.name == "particle_identification")
FLIGHT = PARTICLES / "photon/static_response/mass_support/one_grant/three_clocks/time_choice/joint_readout"
CHECK = run_path(str(FLIGHT / "read.py"))["check_run"]
ID = tuple(range(4))


def even(p):
    inversions = sum(p[i] > p[j] for i in ID for j in ID if i < j)
    return inversions % 2 == 0


def run():
    group = [p for p in permutations(ID) if even(p)]
    assert len(group) == 12
    # Index the vertices by A, B, C, D. All have norm sqrt(3).
    vertices = ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))
    difference = [a + b - c - d for a, b, c, d in zip(*vertices, strict=True)]
    assert sum(x*x for x in difference) == 16
    for level in (1, 202):
        panel = json.loads(gzip.decompress((FLIGHT / f"level{level}.json.gz").read_bytes()))
        for mode in ("full", "park", "dark", "two", "four"):
            response = []
            for mark in (1, 2, 4, 8):
                row = panel["cases"][f"0/0/{mark}/{mode}"]
                _, answers = CHECK(panel, row, 0, 0, mark, mode)
                # The same first payee, the same AB reference, one positive outcome.
                response.append(int(answers[0, 1, 2][0] == 1))
            if mode != "full":
                assert response == [1, 1, 1, 1]
                continue
            assert response == [1, 1, 0, 0]
            for h in group:
                words = [response[g[h[g.index(0)]]] for g in group]
                p = Fraction(sum(words), len(words))
                fixed = sum(h[i] == i for i in ID)
                assert p == {4: 1, 0: Fraction(1, 3), 1: Fraction(1, 2)}[fixed]
            assert sum(response[g[0]] == int(g[0] in (0, 1)) for g in group) == 12
    print("One returned-flight payee: means 1, 1/3, 1/2; all 12 named settings correct.")
    print("Stopped return, dark and both early withdrawals: the same payee always answers yes.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    run()
