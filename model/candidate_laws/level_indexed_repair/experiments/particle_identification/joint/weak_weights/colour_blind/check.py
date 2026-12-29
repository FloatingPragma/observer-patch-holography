"""Identify the remaining native output scores and test a chiral colour-octet rival."""

from collections import Counter
from fractions import Fraction as F
import gzip
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LATE = run_path(str(HERE.parent / "late_choice/read.py"))


def load(file):
    with gzip.open(file, "rt") as stream:
        return json.load(stream)


def counts(panel):
    outputs = LATE["OUTPUTS"]
    rates = {}
    for arm in panel["crosses"]:
        for k, setting in enumerate(arm["settings"]):
            total = Counter()
            for event in setting["issues"]:
                if event["status"] == 0:
                    destinations = [u for u in outputs if str(u) in event["words"]]
                    assert len(destinations) == 1
                    total[destinations[0]] += 1
            rates[arm["release"], arm["pilot"], k] = [total[u] for u in outputs]
    return rates


def native():
    references = {
        p["priority"]: p
        for p in load(LATE["PRIOR"] / "books.json.gz")["panels"]
        if not p["gap"]
    }
    rows = load(HERE.parent / "late_choice/books.json.gz")
    panels = {}
    for panel in rows:
        LATE["check"](panel, references[panel["priority"]])
        key = panel["priority"], panel["marked"], panel["source"]
        assert key not in panels
        panels[key] = panel
    assert len(panels) == 8
    for priority, marked in product((0, 1), (False, True)):
        a, b = [panels[priority, marked, s] for s in (LATE["PLUS"], LATE["ZERO"])]
        assert a["prefix"] != b["prefix"] and a["crosses"] == b["crosses"]
        rates = counts(a)
        equations = []
        for k in range(3):
            # Compare the source's marginal signal with vs without a pilot.
            delta = [
                both - pilot - signal + blank
                for both, pilot, signal, blank in zip(
                    *(rates[s, p, k] for s, p in ((1, 1), (0, 1), (1, 0), (0, 0))),
                    strict=True,
                )
            ]
            equations.append(delta)
        assert equations == [[-1, 1, 0], [0, -1, 1], [1, 0, -1]]
        # With the first two settings setting the three scores equal, the
        # third is held. No constant gain or source selection can alter it.
        assert [sum(col) for col in zip(*equations, strict=True)] == [0, 0, 0]


def spectrum(octet):
    # All fields are left Weyl. q=6Y. T3 is twice the colour Dynkin index,
    # A3 the cubic index, and tau the colour centre exponent.
    quarks = [(3, 2, 1, 1, 1, 1), (3, 1, -4, 1, -1, -1), (3, 1, 2, 1, -1, -1)]
    ordinary = [(1, 2, -3, 0, 0, 0), (1, 1, 6, 0, 0, 0)]
    exotic = [
        (8, 2, -3, 6, 0, 0),
        (8, 1, 6, 6, 0, 0),
        (1, 2, 15, 0, 0, 0),
        (1, 1, -18, 0, 0, 0),
        (1, 1, -12, 0, 0, 0),
    ]
    fields = 3 * quarks + (exotic if octet else 3 * ordinary)
    anomalies = Counter()
    colour_index = 0
    doublets = 0
    for colour, weak, q, t3, a3, tau in fields:
        assert (2 * tau + 3 * (weak == 2) + q) % 6 == 0
        anomalies["colour2 U1"] += t3 * weak * q
        anomalies["weak2 U1"] += colour * (weak == 2) * q
        anomalies["grav U1"] += colour * weak * q
        anomalies["U1^3"] += colour * weak * q**3
        anomalies["colour^3"] += weak * a3
        doublets += colour * (weak == 2)
        colour_index += t3 * weak
    assert not any(anomalies.values()) and not doublets % 2
    charges = {f[2] for f in fields}
    assert not charges.intersection({-q for q in charges})
    # One complex colourless scalar doublet and all listed Weyl modes active.
    b2 = F(22, 3) - F(doublets, 3) - F(1, 6)
    b3 = 11 - F(colour_index, 3)
    assert (doublets, b2, b3) == ((18, F(7, 6), 1) if octet else (12, F(19, 6), 7))
    # Per enrolled target on a common neutral beam; lower-doublet singlet
    # partners of electric charge -1 and -1/3. Colour is acted on identically.
    assert (8 if octet else 1, 2, -3) in {f[:3] for f in fields}
    assert (8 if octet else 1, 1, 6) in {f[:3] for f in fields}

    def rates(a):
        out = []
        for yr in (F(-1), F(-1, 3)):
            left = yr + F(1, 2) - a / 2
            out.append((left**2, yr**2))
        return out

    assert rates(F(1)) == [(1, 1), (F(1, 9), F(1, 9))]
    assert rates(F(-3)) == [(1, 1), (F(25, 9), F(1, 9))]


def filter_readings():
    # Weyl basis X^a Z^b of complex 3x3 matrices. A three-arm bright port
    # for an order-three unitary has amplitude (I+U+U²)/3. On a character
    # omega^s this is 1 for s=0, zero otherwise (1+omega+omega²=0).
    def numerator(s):
        terms = Counter((s * t) % 3 for t in range(3))
        return terms[0] - terms[2], terms[1] - terms[2]

    def passed(s):
        value = numerator(s)
        assert value in ((3, 0), (0, 0))
        return int(value == (3, 0))

    surviving = [
        (a, b) for a, b in product(range(3), repeat=2) if passed(-b) * passed(a)
    ]
    assert surviving == [(0, 0)]  # identity singlet; eight traceless matrices lost
    # In Sym^3(3), a nontrivial decuplet, sum_i |iii> survives on both ports.
    cats = {(i, i, i) for i in range(3)}
    assert {tuple((j + 1) % 3 for j in triple) for triple in cats} == cats
    assert all(sum(ket) % 3 == 0 for ket in cats)


def four_rotations():
    # Axes within each adjacent 2x2 block span its two root matrices
    # after complexification. The following four brackets complete sl3.
    def unit(i, j):
        return tuple(tuple(int((a, b) == (i, j)) for b in range(3)) for a in range(3))

    def comm(a, b):
        return tuple(
            tuple(
                sum(a[i][k] * b[k][j] - b[i][k] * a[k][j] for k in range(3))
                for j in range(3)
            )
            for i in range(3)
        )

    x, y, z, w = (unit(i, j) for i, j in ((0, 1), (1, 0), (1, 2), (2, 1)))
    assert comm(x, z) == unit(0, 2) and comm(w, y) == unit(2, 0)
    assert comm(x, y) == ((1, 0, 0), (0, -1, 0), (0, 0, 0))
    assert comm(z, w) == ((0, 0, 0), (0, 1, 0), (0, 0, -1))
    assert F(3, 5) ** 2 + F(4, 5) ** 2 == 1 and (2 * F(3, 5)).denominator != 1


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    native()
    for octet in (False, True):
        spectrum(octet)
    filter_readings()
    four_rotations()
    print(
        "All 48 paired downstream records match for the two sources. Only equal outlet weights transfer across pilot settings."
    )
    print(
        "Two chiral anomaly-free spectra share the four neutral rates. The nine coherent colour paths pass the singlet and reject all eight octet basis modes."
    )
