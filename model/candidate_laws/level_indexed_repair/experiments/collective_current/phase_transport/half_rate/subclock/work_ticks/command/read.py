"""Certify the clock-gap and transit polytope from the paid two-shot records."""

from fractions import Fraction as F
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
EXPERIMENTS = next(p for p in HERE.parents if p.name == "experiments")
SOURCE = EXPERIMENTS / (
    "particle_identification/joint/pair_line/return_scan/speed/radar/"
    "coast_gate/marked_clock/range/dwell/continuous"
)
REFERENCE = run_path(str(SOURCE / "read.py"))
RECORD = REFERENCE["M"]
W, V, H, S = (REFERENCE[k] for k in ("W", "V", "H", "S"))
UNIT = RECORD["UNIT"]
ROOT = RECORD["ROOT"]


def landmarks(row):
    books, local, pairs, _, _ = RECORD["extract"](row)
    paid = {x: y for matching in pairs.values() for x, y in matching}
    turns = REFERENCE["clocks"](books)
    s_ticks, r_ticks, h_ticks = turns
    position = lambda node: len(node[1])
    commands = []
    for home, start, funding, reason in row["grants"]:
        if reason != "command":
            continue
        assert (home, funding) == (W, 3)
        w = next(n for p, q, _, n in books[W][start:] if (p, q) == (W, V))
        v = paid[w]
        i = sum(position(x) < position(w) for x in s_ticks)
        assert 1 <= i < min(map(len, turns))
        assert position(r_ticks[i - 2]) < position(v) < position(r_ticks[i - 1])
        assert position(r_ticks[i - 1]) == position(v) + 1
        first = position(s_ticks[i - 1])
        assert [x[:2] for x in books[W][first:first + 3]] == [
            (W, S), (W, H), (W, V)
        ]
        assert first + 3 == position(w)
        mark = 1 << (2 * len(commands))
        ack = next(n for p, q, tag, n in books[V] if (p, q) == (V, W) and tag & mark)
        assert position(r_ticks[i - 1]) < position(ack)
        assert position(paid[ack]) == position(w) + 1
        assert position(h_ticks[i]) == position(paid[ack]) + 1
        assert position(s_ticks[i]) == position(h_ticks[i]) + 1
        commands.append((w, v))
    assert len(commands) == 2
    return local | set(paid.items()), turns, commands


def chart(base, turns, commands, r, h, transits, strict=False):
    edges = {(x, y, int(strict)) for x, y in base}

    def fix(x, y, interval):
        scaled = interval * UNIT
        assert int(scaled) == scaled
        edges.update(((x, y, int(scaled)), (y, x, -int(scaled))))

    for clock, offset in zip(turns, (0, r, -h), strict=True):
        for i, node in enumerate(clock, 1):
            fix(ROOT, node, i + offset)
    for (x, y), interval in zip(commands, transits, strict=True):
        fix(x, y, interval)
    dates = RECORD["dates"](edges)
    assert tuple(dates[y] - dates[x] for x, y in commands) == transits


def main():
    books = RECORD["load"](SOURCE / "books.json.gz")
    assert len(books) == 10
    replay = json.loads((HERE / "replay.json").read_text())
    assert replay["rows"] == ["OW-03"]
    for code in ("DD", "DM", "MD", "MM"):
        row = books[f"1/{code}"]
        assert row == books[f"-1/{code}"]
        setup = landmarks(row)
        # All six vertices of the necessary closed inequalities.
        for r, h in ((0, 0), (0, 1), (1, 0)):
            for pair in {(a, b) for a in (0, r) for b in (0, r)}:
                chart(*setup, r, h, pair)
        # Both alternatives are strict, at exactly the same three clock epochs.
        for pair in ((F(1, 8), F(3, 8)), (F(3, 8), F(1, 8))):
            chart(*setup, F(1, 2), F(1, 4), pair, strict=True)
        print(code, "both senses, six limiting vertices and both strict timing charts")
    assert books["1/D-"] == books["-1/D-"]
    print("Four paired programs: |change| < r < 1-h, sharp under either calibration.")


if __name__ == "__main__":
    assert __debug__
    main()
