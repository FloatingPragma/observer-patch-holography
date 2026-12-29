"""Verify every paid contact and evaluate signed modal uptake on the catcher's motor receipts."""

from collections import Counter
from fractions import Fraction as F
from pathlib import Path
import gzip
import json

HERE = Path(__file__).resolve().parent


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def inspect(level):
    data = load(HERE / f"level{level}.json.gz")
    ref = load(HERE.parent / "paid_modes/books.json.gz")
    hist = {}
    pure = {}
    for label, pages in data["cases"].items():
        schedule, arm = label.split("/", 1)
        live = schedule != "off"
        doubled = arm.startswith("double/")
        name = arm.removeprefix("double/")
        run = ref["runs"][str(int(schedule == "reverse"))][name]
        received, debit, grants = data["admissions"][label]
        assert grants == [(1 + int(doubled)) * v for v in run["grants"]]
        assert received == int(live)
        assert (0 < debit <= 3) if live else (debit == 0)
        sent, got = Counter(), Counter()
        ring_pages = {}
        ticks = 0
        dates = Counter()
        output = Counter()
        for station, raw in pages.items():
            u = int(station)
            near, priority = data["chart"][station]
            kept = []
            for w in bytes.fromhex(raw):
                assert w < 6
                if w < 3:
                    v = near[w]
                    sent[u, v] += 1
                    assert u in (*range(6), 12)
                    if u < 6:
                        kept.append(("pay", v))
                else:
                    v = priority[w - 3]
                    got[v, u] += 1
                    if u == 6:
                        if v == 12:
                            ticks += 1
                        else:
                            assert v == 0
                            dates[ticks] += 1
                    if u < 12 and v != 12:
                        kept.append(("receive", v))
                        if u >= 6:
                            output[u] += 1
            if kept:
                ring_pages[u] = tuple(kept)
        assert sent == got
        assert ticks == (data["clockCount"] if live else 0)
        assert got[12, 6] == ticks
        assert all(sent[12, j] == ticks for j in data["chart"]["12"][0])
        assert sum(output.values()) == sum(grants)
        if live:
            assert not dates[0] and not dates[ticks]
        pure[label] = ring_pages
        hist[label] = dates
        if name == "blank":
            assert not dates and not ring_pages
        if level == 202 and not doubled:
            # Compare every ordered science book to the previously acquired continuing apparatus.
            names = data["names"]
            old = {}
            for physical, raw in run["books"].items():
                u = names.index(int(physical))
                out, inc = ref["chart"][physical]
                old[u] = tuple(
                    ("pay", names.index(out[w]))
                    if w < 3
                    else ("receive", names.index(inc[w - 3]))
                    for w in bytes.fromhex(raw)
                )
            assert old == ring_pages
    for tag, a in data["atTwelve"].items():
        name = tag.split("/", 1)[1]
        assert all(
            data["cases"][tag].get(str(u), "").startswith(p) for u, p in enumerate(a)
        )
        assert max(sum(w < 3 for w in bytes.fromhex(p)) for p in a) <= 33
        if name != "blank" and not name.startswith("double/"):
            assert a == data["atTwelve"]["first/double/" + name]
    assert len(hist) == 89
    return hist, pure


def main():
    h, p = inspect(202)
    lh, lp = inspect(1)
    assert h == lh and p == lp

    def raw(sch, r, m, gate, double=False):
        stem = f"{sch}/" + ("double/" if double else "") + f"{r}/{m}/"
        return tuple(
            sum(v for t, v in h[stem + str(sign)].items() if t < gate)
            for sign in (1, -1)
        )

    def C(sch, r, m, gate, double=False):
        plus, minus = raw(sch, r, m, gate, double)
        return plus - minus

    for sch in ("first", "last", "reverse", "divided"):
        for r, target in ((0, (40, 20, 16)), (1, (20, -10, -16))):
            assert tuple(C(sch, r, m, 160) for m in (1, 2, 3)) == target
        gate = 44 if sch == "first" else 16 if sch == "divided" else 43
        x = 1 - F(C(sch, 0, 1, gate), 40)
        y = 1 - F(C(sch, 0, 2, gate), 20)
        assert x == (F(1, 8) if sch == "divided" else F(7, 40)) and y == 0 and y < x**2
        held = 29 if sch == "first" else 11 if sch == "divided" else 28
        assert C(sch, 1, 1, held) == 15 and C(sch, 1, 2, held) == -15
        assert 1 - F(C(sch, 1, 2, held), -10) == F(-1, 2)
    assert [raw("first", 0, m, 44) for m in (1, 2, 3)] == [(42, 9), (40, 20), (42, 27)]
    assert [raw("first", 1, m, 29) for m in (1, 2, 3)] == [(25, 10), (12, 27), (17, 27)]
    increments = [C("first", 1, 2, k + 1) - C("first", 1, 2, k) for k in range(160)]
    assert (
        sum(v for v in increments if v > 0) == 5
        and sum(abs(v) for v in increments) == 20
    )
    for double, factor in ((False, 1), (True, 2)):
        assert tuple(C("first", 0, m, 12, double) for m in (1, 2, 3)) == (8, 4, 4)
        assert tuple(C("first", 0, m, 160, double) for m in (1, 2, 3)) == tuple(
            factor * c for c in (40, 20, 16)
        )
    print(
        "All 89 arms at each level pair bilaterally. Clocked and baseline science books match."
    )
    print("Motor gate 44: R2=7/40, R4=0. Held rotation at gate 29: R2=1/4, R4=-1/2.")
    print(
        "Original and doubled sources have identical ring histories at gate 12 but doubled final contrasts."
    )


if __name__ == "__main__":
    assert __debug__
    main()
