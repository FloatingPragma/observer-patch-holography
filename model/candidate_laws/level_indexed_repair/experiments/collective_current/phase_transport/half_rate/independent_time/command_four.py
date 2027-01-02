"""Four J/G commands with the unchanged mounted controllers and the V,C clock pair."""

from collections import Counter
from copy import deepcopy
from fractions import Fraction as Q
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
HOME = HERE.parents[4] / "openRSI/commands"
FILE = HERE / "command_four.json.gz"
M = run_path(str(HOME / "marks.py"))
WORDS = tuple(map("".join, product("JG", repeat=4)))
PANEL = "202/0/0"
DIGEST = "f7c6bc64158bca2c077f2a185e2bfd6432312215b96b38db61bf13ba1568874e"
DATABOOK = M["load"]("orders.json.gz", M["BASE"]["DIGEST"])[PANEL]


def acquire():
    setup = run_path(str(HOME / "mark_native.py"))
    lab, mix = setup["LAB"], setup["MIX"]
    level, rev, flip = map(int, PANEL.split("/"))
    starts = lab["openings"]()
    base, nodes, units, shifts, _ = lab["prepare"](level, bool(rev))
    labels, _ = DATABOOK
    assert not flip and tuple(labels[:7]) == tuple(units)
    result = {}
    for idx in (54, 3, 14, 1):
        amounts, doors = starts[idx]
        local = [(v + s) % 3 for v, s in zip(doors, shifts, strict=True)]
        parent = lab["FULL"]["launch"](base, nodes, units, amounts, local)
        opening, at = setup["mount"](parent.a, nodes, labels, base.a.priority)
        source = type(parent)(opening)
        u = at[labels[0]]
        result[str(idx)] = rows = {}
        for word in WORDS:
            measured = []

            def capture(bank):
                # First keep the standard reading at the original stop.
                n = int(bank.credit[opening.bea])
                measured.append(bank.front[1, :n].tolist())
                # On a copy, add two passive half-services to close U's S6 intake.
                tail = deepcopy(bank)
                tail.advance(limit=2, reverse=bool(rev))
                measured.append(tail.words(u).tobytes().hex())

            try:
                record, outside = mix["trial"](
                    lab["LAB"], source, at, labels, bool(rev), word, capture
                )
                rows[word] = [record, outside, *measured]
            except Exception as err:
                rows[word] = {"failure": type(err).__name__, "detail": str(err)}
                print("Failed", idx, word, rows[word], flush=True)
        print("Recorded", PANEL, idx, len(rows), flush=True)
    return json.dumps(result, sort_keys=True, separators=(",", ":")).encode()


def measured(chart, at, labels, row):
    """Measure first, using no command or opening label."""
    (_, records, _), _, clocks, tail = row
    book = M["decode"](chart, labels, records)["C"]
    assert len(clocks) == sum(map(str.isupper, book))
    assert clocks == sorted(clocks)
    path = tuple(M["forecast"](book, clocks, k) for k in range(2, 7))
    assert book.count("B") == 6
    # The usual stop covers P6. The extended passive copy also covers S6.
    assert tail.startswith(records[0])
    for page, size in ((records[0], 1), (tail, 2)):
        answer = M["BASE"]["analyze"](
            bytes.fromhex(page), chart[labels[0]][1], labels[1], at[2045], at[1941], 6
        )
        assert answer == tuple(1 - v for v in path[-1][:size])
    return path


def controls(chart, labels, refs, word, row, path):
    mix = M["OLD"]
    slots, extra, _, quotes = mix["split"](row[0], 4)
    blank = refs[path[0]]["RR"][0]
    assert slots[:4] == blank[:4]
    assert all(x[7:] == y[7:] for x, y in zip(slots, blank, strict=True))
    for j, op in enumerate(word):
        before, after = path[j : j + 2]
        assert after == mix["image"](before, op)
        # G shares its capped blocks with the disarmed K control.
        old, pulse, _, _ = refs[before]["K" if op == "G" else "J"]
        block = slots[4 + 4 * j : 8 + 4 * j]
        assert mix["inside"](block) == mix["inside"](old[4:8])
        if op == "G":
            x, y = before
            assert tuple(len(s[2]) for s in block) == (y, 2 + x, 2, 1 - x)
            assert tuple(len(s[6]) for s in block) == (2 - x, 2 - y, 1, 1 + y)
            assert extra[j] == mix["immediate"](chart, labels, *after)
        else:
            assert extra[j] == pulse[0]
    end = refs[path[-1]]["RR"]
    assert quotes == end[3]
    assert mix["inside"](slots[-3:]) == mix["inside"](end[0][-3:])


def products(paths):
    assert len(paths) == 64
    assert Counter(paths) == Counter(w[::-1] for w in paths)
    assert Counter(w[:-1] for w in paths) == Counter(w[1:] for w in paths)

    def moments(power):
        def score(pair):
            x, y = pair
            return ((1 - 2 * x) * y) ** power

        return tuple(
            Q(sum(score(w[0]) * score(w[j]) for w in paths), len(paths))
            for j in range(5)
        )

    signed, square = moments(1), moments(2)
    assert square[-1] == Q(11, 32)
    assert square == (Q(1, 2), Q(1, 4), Q(3, 8), Q(5, 16), Q(11, 32))
    assert signed == tuple(Q(1, 2**k) for k in range(1, 6))
    # Keeping only every second reading gives a positive transfer. Verify the
    # complete three-point distribution, including the inactive opening.
    active = {(0, 1), (1, 0), (1, 1)}
    expected = Counter({((0, 0),) * 3: 16})
    for a, b, c in product(active, repeat=3):
        expected[a, b, c] = (1 + (a == b)) * (1 + (b == c))
    assert Counter(w[::2] for w in paths) == expected
    assert square[0] * square[4] - square[2] ** 2 == Q(1, 32)
    print("64 complete paths. Lag 4:", signed[-1], "signed,", square[-1], "squared.")


def check(results):
    labels, old = DATABOOK
    chart, at = M["LAB"]["layout"](202, False)
    starts = M["BASE"]["OPENING"]
    refs = {
        starts[int(i)]: {
            k: M["OLD"]["split"](arms[k], len(k)) for k in ("J", "K", "RR")
        }
        for i, (_, arms) in old.items()
    }
    assert set(results) == set(old)
    failures = [
        (i, w, r)
        for i, rows in results.items()
        for w, r in rows.items()
        if isinstance(r, dict)
    ]
    assert not failures, failures
    paths = []
    for idx, rows in results.items():
        assert set(rows) == set(WORDS)
        assert len({r[1] for r in rows.values()}) == 1
        for word, row in rows.items():
            path = measured(chart, at, labels, row)
            assert path[0] == starts[int(idx)]
            controls(chart, labels, refs, word, row, path)
            paths.append(path)
    products(paths)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data = decompress(FILE.read_bytes())
    assert sha256(data).hexdigest() == DIGEST
    check(json.loads(data))
    if "--native" in sys.argv:
        assert data == acquire()
        print("All native records reproduced.")
