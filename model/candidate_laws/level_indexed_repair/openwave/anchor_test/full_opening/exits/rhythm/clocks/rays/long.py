"""Long blank runs. Check the signed pages and the marks at the ends of intakes."""

from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
D = R["D"]
T = run_path(str(HERE / "transfer.py"))
RUNS = {(0, 1): 5, (3, 16): 5, (2, 5): 357}
LONG = {"dose": 6300, "stop": 2000}


def digest(pages):
    return sha256(
        json.dumps(pages, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()


def selected(group):
    return [(k, m, p) for pair, k, m, (_, p) in group if not pair and (k, m) in RUNS]


def acquire():
    A = run_path(str(HERE / "acquire.py"))
    M = run_path(str(HERE / "marks.py"))
    lab = A["LAB"]
    rows = []
    for flip, cold, group in R["archive"]():
        slots, _, _ = R["X"]["initial"](1744, flip, cold)
        bank = lab["Settlement"](
            lab["prepare"](0, placement=1, seed=1744, stock=4, reverse_priority=flip)
        ).advance()
        assert A["A"]["since"](bank, [0] * 38) == cold
        for k, m, prefix in selected(group):
            setup, pages = A["trial"](bank, slots, False, k, m, False, **LONG)
            assert setup == []
            assert A["trial"](bank, slots, False, k, m, True, **LONG) == [setup, pages]
            assert all(pages[v].startswith(word) for v, word in prefix.items())
            held = M["marks"](bank, False, k, m, [], pages, False, **LONG)
            assert held == M["marks"](bank, False, k, m, [], pages, True, **LONG)
            rows.append([flip, k, m, digest(pages), *held])
    return json.dumps(rows, separators=(",", ":")).encode() + b"\n"


def copies(word, known, marker, period, repeat):
    # Local positions of matched originals, including the agreement at the last cut.
    ticks = [j for j, x in enumerate(word) if x == marker]
    cuts = [ticks[99 + i * period] for i in range(repeat + 1)]
    first = None
    for a, b in zip(cuts, cuts[1:]):
        assert a > 0
        x0, y0 = known[a - 1]
        interval = (word[a:b], [(x - x0, y - y0) for x, y in known[a:b]])
        if first is None:
            first = interval
        assert interval == first
    return first[0]


def remotes(slots, pages, marks, period, count, k, m):
    g = T["C"]["Books"](slots, pages)
    starts = [g.sent[1][2][99 + i * period] for i in range(count + 1)]
    extra = period * k // m
    for route, size in zip(T["PATHS"], T["table"](period, extra), strict=True):
        u = route[-1]
        cuts = [g.via(i, route) - 1 for i in starts]
        first = None
        for a, b in zip(cuts, cuts[1:]):
            word = g.rows[u][a:b]
            x0, y0 = marks[u][a - 1]
            assert min(x0, y0) > 0
            changes = [(x - x0, y - y0) for x, y in marks[u][a:b]]
            assert T["source"](changes[-1]) == (period, extra)
            if first is None:
                first = word, changes
            assert (word, changes) == first
            assert all(word.count(code) == 2 * size for code in range(248, 251))
            assert len(word) == 12 * size
            assert all(word.count(code) == 3 * size for code in range(251, 253))


def check():
    raw = (HERE / "long.json").read_bytes()
    assert (
        sha256(raw).hexdigest()
        == "98bbe1d11791ba14894e1d5ac350fd986974f5f89a130f215724d420e0c2327f"
    )
    rows = json.loads(raw)
    index = 0
    for flip, cold, group in R["archive"]():
        slots, h, lane = R["X"]["initial"](1744, flip, cold)
        at_one = {}
        for k, m, prefix in selected(group):
            row = rows[index]
            index += 1
            assert row[:3] == [flip, k, m]
            marks = [[] for u in range(38)]
            pages = {}
            R["replay"](
                slots, h, lane, k, m, prefix, marks, row[4:], complete=pages, **LONG
            )
            assert digest(pages) == row[3]
            period = R["T"][k, m]
            count = RUNS[k, m]
            remotes(slots, pages, marks, period, count, k, m)
            lengths = []
            for u, marker in [(1, 248 + D[1].index(2)), (2, 251 + slots[2].index(1))]:
                word = bytes.fromhex(pages[str(u)])
                block = copies(word, marks[u], marker, period, count)
                assert block.count(marker) == period
                if u == 1:
                    assert all(block.count(code) == period for code in range(248, 254))
                    at_one[k, m] = block
                lengths.append(len(block))
            print(
                "Priority",
                flip,
                "grants",
                k,
                m,
                "period",
                period,
                "copies",
                count,
                "lengths",
                lengths,
            )
        # Compare only concatenations of the complete measured periods.
        # This equality concerns signed symbols alone, not embedded marks.
        assert 5 * at_one[0, 1] == 357 * at_one[2, 5]
        assert 5 * at_one[3, 16] == 336 * at_one[2, 5]
    assert index == len(rows) == 6


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--native"], ["--record"]):
        raise SystemExit(
            "Use assertions. --native verifies acquisition. --record creates an absent archive."
        )
    if sys.argv[1:]:
        raw = acquire()
        path = HERE / "long.json"
        if sys.argv[1:] == ["--record"]:
            with path.open("xb") as f:
                f.write(raw)
        assert path.read_bytes() == raw
        print("Long native runs match in both traversals.", sha256(raw).hexdigest())
    else:
        check()
