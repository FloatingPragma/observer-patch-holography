"""Predict B's unsplit frequency from four exterior settings under a uniform prior."""

from collections import Counter
from fractions import Fraction as F
from math import prod
from pathlib import Path
from runpy import run_path

REPLAY = run_path(str(Path(__file__).resolve().with_name("receiver.py")))
RELEASE = REPLAY["RELEASE"]
PANEL = run_path(str(RELEASE / "interface/check.py"))
TWO = run_path(str(PANEL["HERE"] / "check_two.py"))
C, R, Q = PANEL["C"], PANEL["R"], PANEL["Q"]
read = REPLAY["read"]
BASE = Counter(2 * list(Q["enroll"](1)) + list(Q["enroll"](0)))


def exposures(original):
    width = original["mount"][0]
    name = "full4" if width == 4 else f"choices{width}"
    dose, date, digest = PANEL["CASES"][name]
    lab = read(PANEL["HERE"] / f"{name}.json.gz", digest)
    assert lab["mount"] == original["mount"] and lab["dose"] == dose
    full = read(RELEASE / f"opening{width}.json.gz", REPLAY["OPEN"]["HASHES"][width])
    assert (lab["source"], lab["receiver"]) == (full["source"], full["receiver"])
    vb = original["cells"][1]["v"]
    seen, same = {}, {}
    for v in range(8):
        for x in range(8):
            tag = f"{v}{x}0"
            trace = full["rows"][tag]["51" if width == 4 else "33"]
            word = bytes.fromhex(trace["words"][str(vb)])
            first, second = C["indices"](word)[:2]
            same[v, x] = C["sign"](word[first]) == C["sign"](word[second])
            assert same[v, x] == (v & 2 == 0)
            for q in range(4):
                row = lab["rows"][tag + str(q)]
                doors = PANEL["payees"](original["cells"], q)
                words = [bytes.fromhex(row["words"][str(h)]) for _, h in doors]
                signs = PANEL["detect"](words, row["front"], date)
                assert all(
                    s == 1 - 2 * b
                    for s, b in zip(
                        signs,
                        (*Q["bits"](x ^ (v & q)), ((x ^ v) >> 2) & 1),
                        strict=True,
                    )
                )
                seen[v, x, q] = signs
    return vb, seen, same


def compare(original, seen, same, shot):
    mark = TWO["receive"](original, shot, 1)
    # Linear identity on all 64 preparations. Test from the measured
    # four-setting answer, not the hidden split index.
    for k, agree in same.items():
        v, x = k
        c = int(seen[*k, 0][2] == seen[*k, 0][3])
        signed2 = (
            F(
                sum(
                    a * b * u * (-1) ** (q >> 1)
                    for q in range(4)
                    for a, b, u, _ in [seen[*k, q]]
                ),
                4,
            )
            * c
        )
        prediction = 2 * (c - signed2) + (1 - c) - int(mark[k] == 1)
        assert prediction - agree == 2 * (v == 3) + 4 * (
            v == 2 and x.bit_count() % 2 == 1
        )
    selected = sum(n for k, n in BASE.items() if mark[k] == 1)
    assert selected == 64
    assert 2 * (32 - 12) + 64 - selected == sum(n * same[k] for k, n in BASE.items())
    b0 = 2 * (32 - 12) + 64 - selected
    s0, sb = (
        sum(n * prod(seen[v, x, q][:3]) for (v, x), n in BASE.items()) for q in (0, 2)
    )
    assert F(b0, 2) + F(s0 + sb, 4) == 8
    print(
        original["mount"],
        "additional B clock",
        selected,
        "matches. Predicted B count",
        b0,
        "and positive joint count 8.",
    )


def verify(original, shot):
    vb, seen, same = exposures(original)
    compare(original, seen, same, shot)
    # Recover signed masses for each split by inversion within each C status.
    gaps = Counter()
    for v in range(8):
        for (a, x), n in BASE.items():
            for q in range(4):
                i, j, u, w = seen[a, x, q]
                if (u != w) == bool(v & 4):
                    gaps[v] += F(n * i * j * u * (-1) ** (v & q).bit_count(), 4)
    assert tuple(gaps[v] for v in range(8)) == (0, -12, 12, 0, 0, -12, 12, 0)
    assert (
        sum(n for (v, x), n in BASE.items() if seen[v, x, 0][2] == seen[v, x, 0][3])
        == 32
    )

    # Each of the four original orientations has the same weight per cell.
    for tag, n in BASE.items():
        v, x = tag
        assert all(BASE[v, x ^ mask] == n for mask in (0, 3, 5, 6))

    def hist(pool, q):
        out = Counter()
        for (v, x), n in pool.items():
            out[seen[v, x, q]] += n
        return out

    observed = sum(n * same[k] for k, n in BASE.items())
    assert observed == 40
    for t, target in ((F(1), F(40)), (F(2), F(48)), (F(25, 13), F(616, 13))):
        pool = {
            (v, x): n + (t - 1) * ((v == 5) - (v == 7)) for (v, x), n in BASE.items()
        }
        assert min(pool.values()) > 0 and sum(pool.values()) == 96
        assert all(hist(pool, q) == hist(BASE, q) for q in range(4))
        assert sum(n * same[k] for k, n in pool.items()) == target
        assert ((5 - t) ** 2 == t * (t + 3)) == (t == F(25, 13))
    assert (target - observed) / 96 == F(1, 13)
    print(
        original["mount"],
        "V_B",
        vb,
        "equality at receipt 2: observed 5/12, exterior maximum entropy 77/156",
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    shots = read(PANEL["HERE"] / "two.json.gz", TWO["DIGEST"])
    for archive, shot in zip(
        read(C["QDIR"] / "books.json.gz", R["DIGEST"]), shots[::2], strict=True
    ):
        verify(archive, shot)
