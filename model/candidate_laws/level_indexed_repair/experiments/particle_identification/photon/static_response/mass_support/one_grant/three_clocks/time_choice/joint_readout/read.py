"""Verify local words and score three actual answers from each returned grant."""

from collections import Counter
from fractions import Fraction
from itertools import product
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PHOTON = next(p for p in HERE.parents if p.name == "photon")
AXIS = run_path(
    str(PHOTON / "polarization/flight_analyser/complementary/passive/late_axes/read.py")
)
ROOTS = run_path(str(HERE.parents[2] / "read.py"))["roots"]()
INK = AXIS["MASKS"]
PAIRS = AXIS["PAIRS"][::2]
SITES = (1, 3, 5)
CUBE = tuple(product((1, -1), repeat=3))


def check_run(panel, row, j, k, signal, mode):
    chart = panel["chart"]

    def unpack(seq):
        assert len(seq) == len(chart)
        return [bytes.fromhex(panel["words"][i]) for i in seq]

    before = unpack(row["before"])
    after = unpack(row["after"])
    motor = 12
    active = mode != "dark"
    tickets = [byte for byte in before[6] if byte % 8 >= 3]
    assert len(tickets) == 14 + active
    assert all(chart[6][1][x % 8 - 3] == motor and x < 8 for x in tickets[:14])
    if active:
        assert chart[6][1][tickets[-1] % 8 - 3] == 0
        assert tickets[-1] >> 3 == signal

    # Rebuild each contact on the local door and check both endpoints.
    def pay(pages, u, v, marks):
        pages[u].append(8 * marks + chart[u][0].index(v))
        pages[v].append(8 * marks + 3 + chart[v][1].index(u))

    initial = [bytearray() for _ in chart]
    for door in range(42):
        turn = (chart[motor][0].index(6) + door) % 3
        pay(initial, motor, chart[motor][0][turn], 0)
    ready = list(ROOTS[row["opening"]])
    if j == k:
        assert row["opening"] == 232

    def step(pages, s):
        v = ((s - 1) % 6, (s + 1) % 6, s + 6)[ready[s]]
        ready[s] = (ready[s] + 1) % 3
        pay(pages, s, v, signal)
        return v

    u = j
    outgoing = []
    if active:
        while u < 6:
            outgoing.append(u)
            u = step(initial, u)
        assert u == 6 and len(outgoing) == (3 if j == 0 < k else j + 1)
    assert initial == before and row["outbound"] == outgoing
    if active:
        assert ready == [0] + [1] * k + [0] * (5 - k)
    back = []
    if mode in ("full", "four", "two"):
        pay(initial, 6, 0, signal)
        u = 0
        while u < 6 and not ((mode == "four" and u == 4) or (mode == "two" and u == 2)):
            back.append(u)
            u = step(initial, u)
        if mode == "full":
            assert u == 6 + k and len(back) == 13 - k
            assert ready == [0 if v == k else 2 for v in range(6)]
            assert set(back) == set(range(6))
    assert row["back"] == back and initial == after
    assert len(row["branches"]) == 27
    answers = {}
    for axes in product(range(3), repeat=3):
        books = unpack(row["branches"]["".join(map(str, axes))])
        signed = []
        pages = [bytearray(p) for p in after]
        for site, tree, axis in zip(SITES, panel["trees"], axes, strict=True):
            path = tree[axis]
            assert path[-2:] == [6 + site, site] and len(path) == 5
            for a, b in zip(path, path[1:]):
                # When the terminal outlet is this probe's own feeder,
                # it already holds the signal and joins it one bond earlier.
                held = signal if mode == "full" and a == 6 + k else 0
                pay(pages, a, b, PAIRS[axis] | held)
            # Read only the new receipt at the payee of this test.
            v = ((site - 1) % 6, (site + 1) % 6, site + 6)[ready[site]]
            word = books[v][len(pages[v])]
            assert word % 8 >= 3 and chart[v][1][word % 8 - 3] == site
            signed.append(AXIS["local_answer"](word))
            reached = (
                mode == "full"
                or (mode == "four" and site == 5)
                or (mode == "two" and site in (3, 5))
            )
            pay(pages, site, v, PAIRS[axis] | (signal if reached else 0))
        assert books == pages
        answers[axes] = tuple(signed)
    return bytes(before[6]), answers


def tables(panel):
    assert len(panel["cases"]) == 200
    groups = []
    for tree in panel["trees"]:
        assert len({p[0] for p in tree}) == 3
        groups.append({u for p in tree for u in p[:-1]})
    assert all(min(t) >= 7 and 12 not in t for t in groups)
    assert sum(map(len, groups)) == len(set.union(*groups))
    reference = {}
    catches = {}
    for k in range(6):
        for j in range(k + 1):
            for s in INK:
                modes = (
                    ("full", "park", "four", "two", "dark")
                    if j == k == 0
                    else ("full",)
                )
                for m in modes:
                    row = panel["cases"][f"{j}/{k}/{s}/{m}"]
                    catch, answers = check_run(panel, row, j, k, s, m)
                    ref = answers[0, 1, 2]
                    if m == "full":
                        assert catches.setdefault(s, catch) == catch
                        assert reference.setdefault(s, ref) == ref
                    for axes, signs in answers.items():
                        predicted = tuple(reference[s][a] for a in axes)
                        keep = {"full": 3, "park": 0, "dark": 0, "four": 1, "two": 2}[m]
                        assert signs == (1,) * (3 - keep) + predicted[3 - keep :]
    assert len(set(reference.values())) == 8
    return reference


def quantum_table(joint):
    # Each cube word labels which of the two poles on each axis enrolls S.
    code = {s: tuple(1 if AXIS["majority"](s, p) else -1 for p in PAIRS) for s in INK}
    assert set(code.values()) == set(CUBE)
    decoded = {joint[s]: code[s] for s in INK}
    assert len(decoded) == 8
    cells = {}
    for i, sign in product(range(3), (1, -1)):
        sample = [joint[s] for s in INK if code[s][i] == sign]
        cells[i, sign] = [sum(decoded[r] == x for r in sample) for x in CUBE]
        for a in range(3):
            assert Counter(r[a] for r in sample) == (
                Counter({sign: 2, 0: 2}) if i == a else Counter({1: 1, -1: 1, 0: 2})
            )
        for x, n in zip(CUBE, cells[i, sign], strict=True):
            assert n == int(x[i] == sign)
            assert Fraction(n, 4) == Fraction((1 + sign * x[i]) ** 2, 16)
    # Frame sum for the four-dimensional realization.
    for i, j in product(range(4), repeat=2):
        assert sum((1, *x)[i] * (1, *x)[j] for x in CUBE) == 8 * (i == j)
    cols = [CUBE.index(x) for x in ((1, 1, 1), (-1, 1, 1), (-1, -1, 1), (-1, -1, -1))]
    for i, row in enumerate(((0, 1), (1, 1), (2, 1), (0, -1))):
        assert cells[row][cols[i]] and not any(cells[row][j] for j in cols[i + 1 :])


if __name__ == "__main__":
    assert __debug__
    common = None
    for level in (1, 202):
        panel = json.loads(
            gzip.decompress((HERE / f"level{level}.json.gz").read_bytes())
        )
        observations = tables(panel)
        quantum_table(observations)
        assert common is None or common == observations
        common = observations
        print(level, "5400 exposures, joint responses", observations)
