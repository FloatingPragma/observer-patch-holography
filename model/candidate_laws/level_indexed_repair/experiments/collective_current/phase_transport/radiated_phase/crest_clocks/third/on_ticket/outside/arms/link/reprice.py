"""Recompute the cost of the same four payments in the joined apparatus."""

from fractions import Fraction as Q
import json
import lzma
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "mean.py"))
METER = run_path(str(HERE.parent / "conversion.py"))["M"]
F, R, B = 62737, 62742, 62832
BUYERS = (F, R, B)
MAP = LAB["LAB"]["MAP"]


def contact_counts(trials):
    # Read the extra issues, then verify every one against the payee's book.
    count = {}
    for buyer in BUYERS:
        words = trials[str(buyer)]["books"]
        counts = {}
        for u in BUYERS:
            word = bytes.fromhex(words[str(u)])
            counts[u] = sum(t % 8 < 3 for t in word)
            for door, v in enumerate(MAP["peers"](u)):
                slot = MAP["inputs"](v, False).index(u) + 3
                out = [t // 8 for t in word if t % 8 == door]
                inc = [t // 8 for t in bytes.fromhex(words[str(v)]) if t % 8 == slot]
                assert out == inc
        count[buyer] = counts
    return tuple(count[F][F]+count[v][v]-count[v][F]-count[F][v] for v in (R, B))


def bounds(costs):
    dt, (lo, hi) = METER["anchors"]()
    a, b = [METER["root"](Q(c, 288)) for c in costs]
    return 2*dt*(a[0]+b[0])/hi, 2*dt*(a[1]+b[1])/lo


def check():
    small = json.loads(lzma.decompress((HERE / "work.json.xz").read_bytes()))
    empty = json.loads(lzma.decompress((HERE / "empty.json.xz").read_bytes()))
    assert set(small) == {f"{w}/{t}/{d}" for w in (2, 3) for t in (1603, 189) for d in (0, 24, 30)}
    assert set(empty) == {f"{w}/{t}/0" for w in (12, 13) for t in (1603, 189)}
    prices = {
        (2, 0): ((190, 189), (191, 191)),
        (3, 0): ((190, 192), (190, 191)),
        (12, 0): ((190, 192), (191, 191)),
        (2, 24): ((192, 192), (191, 192)),
        (2, 30): ((191, 192), (191, 191)),
    }
    for key, row in (small | empty).items():
        width, _, extra = map(int, key.split("/"))
        cut = width <= 3 and not extra
        if not cut:
            assert row == (empty["12/1603/0"] if not extra else small[f"2/1603/{extra}"])
        pair = prices[width if cut else (2 if extra else 12), extra]
        for phase, expected in zip(("before", "after"), pair, strict=True):
            assert all((part["cut"] > 0) == cut for part in row[phase].values())
            assert contact_counts(row[phase]) == expected
    # Compare floors against the phase-only upper bound, before allowing drift.
    phase_only = LAB["upper"](512, 1024, 0)
    for costs, millionths in zip(prices[12, 0], (11, 18), strict=True):
        low, high = bounds(costs)
        assert 2 + Q(millionths, 10**6) < low <= high < 2 + Q(millionths+1, 10**6) < phase_only
    assert phase_only < bounds((191, 192))[0] < bounds((192, 192))[0]
    assert bounds((192, 192))[1] < LAB["upper"](512, 1024, 3) < bounds((193, 192))[0]
    print("Both uncut sparse purchases change the old prices. Neither excludes the measured mean.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
