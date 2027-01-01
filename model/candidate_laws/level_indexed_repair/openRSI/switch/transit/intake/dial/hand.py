"""Read 110's next payees and test a fixed modular rate in units of gap D."""

from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import cos, tau
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "pulse" / "rigidity.py"))
READ, TEST = R["READ"], R["TEST"]
THIRD = F(1, 3)
DOORS = (79, 147, 83)
CASES = {"A": 39, "0": 27, "5": 28, "14": 31, "B": 36}


def measure(key, panel):
    words, row = panel
    pred, _, rc, edges = TEST["register"](panel)
    links, width = R["classify"](key, words, pred, edges)
    at = {n: rc[110, n] for n in range(15, 32)}
    assert all(width[p] == 1 for p in at.values())
    _, known, basis, _ = R["train"](at[15], links, at[19])
    assert len(known) - len(basis) == 3
    paths, used, joins = R["paths"](at[15], links, allowed=known)
    assert used == known
    R["test"](paths, joins, basis, at, CASES[key])

    # Match the first issue after each single-receipt intake to a paid door.
    book = words[110]
    start = row["start"]["110"][0]
    credits = [j for j, (inc, _) in enumerate(book) if inc]
    assert start == 11 and len(credits) == 20
    for n, payer in ((15, 79), (21, 147), (30, 83), (28, 79)):
        phase = n % 3
        j, k = credits[n - start - 1 : n - start + 1]
        assert (110, j) == at[n] and (110, k) == at[n + 1]
        assert k == j + 2
        assert book[j : k + 2] == (
            (1, payer),
            (0, DOORS[phase]),
            (1, DOORS[phase]),
            (0, DOORS[(phase + 1) % 3]),
        )


def records():
    samples = list(TEST["R"]["H"]["panels"]())
    old = {"A": samples[2], "B": samples[3]}
    old.update({str(k): p for k, p in TEST["extra"](old["A"])})
    data = READ["archive"](
        "marks", "d73dbb50af4aaab50411071d5dc321ef5cb6943ebb35a9089dc849e9f781186b"
    )
    assert set(data) == {"0", "1"} and old.keys() == CASES.keys()
    for mode, cases in data.items():
        assert cases.keys() == CASES.keys()
        for key, entry in cases.items():
            measure(key, READ["panel"](entry, old[key], mode == "1", key))
        print("Priority", mode, "matched all four hand changes on all five purchases.")


def distance(turns):
    offset = turns - THIRD
    return abs(offset - round(offset))


def optimum(lengths):
    # Below 1/3 turn, a minimum needs active errors of opposite slopes.
    candidates = {
        (k + 2 * THIRD) / (m + n)
        for m, n in combinations_with_replacement(lengths, 2)
        for k in range(m + n)
    }
    best = min((max(distance(n * x) for n in lengths), x) for x in candidates)
    assert best[0] < F(1, 4)  # even the worst success exceeds 1/9
    return best


def bounds():
    short = (1, 2, 3)
    base = F(1, 6), F(1, 6)
    assert optimum(short) == base
    assert (1 + 2 * F(1, 2)) ** 2 / 9 == F(4, 9)
    expected = {
        "5": (F(5, 29), F(14, 87)),
        "B": (F(7, 39), F(20, 117)),
        "shared": (F(20, 87), F(10, 87)),
    }
    for key, n in list(CASES.items()) + [("shared", None)]:
        lengths = short + (tuple(CASES.values()) if n is None else (n,))
        radius, theta = optimum(lengths)
        assert (radius, theta) == expected.get(key, base)
        success = (1 + 2 * cos(tau * float(radius))) ** 2 / 9
        print(key, "radius", radius, "turns per D", theta, "success", f"{success:.6f}")


def controls():
    # One D advances the basis index by one. Each test starts afresh.
    four = [79, 147, 147, 147]
    assert [four[i % 4] for i in range(5)] == [79, 147, 147, 147, 79]
    # A single longer cycle fits G too, with a fixed launch for each symbol.
    eleven = four + [83] * 7
    assert all(eleven[(1 + n) % 11] == 83 for n in CASES.values())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    records()
    bounds()
    controls()
