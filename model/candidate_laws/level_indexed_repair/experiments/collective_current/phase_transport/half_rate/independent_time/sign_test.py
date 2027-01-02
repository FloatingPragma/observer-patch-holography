"""Test the signed rotation at U on a new continuation of seven commands."""

from collections import Counter
from copy import deepcopy
from gzip import decompress
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
PREV = run_path(str(HERE / "command_four.py"))
M, HOME = PREV["M"], PREV["HOME"]
MIX = M["OLD"]
DATA = M["load"]("orders.json.gz", M["BASE"]["DIGEST"])
FILE = HERE / "sign_test.json.gz"
WORDS = ("GGGG", "TJTJ", "TJGG", "GGTJ", "GGGT", "TJGT", "GTTJ")
DIGEST = "6aff6b09db28cd83dc5934d44e68016b488ef06061f62538658e5086f798d01c"


def trial(setup, source, at, labels, reverse, word):
    outputs = []

    def stop(bank):
        n = int(bank.credit[bank.a.bea])
        outputs.append(bank.front[1, :n].tolist())
        fork = deepcopy(bank)
        fork.advance(limit=2, reverse=reverse)
        outputs.append(fork.words(at[labels[0]]).tobytes().hex())

    try:
        books, exterior = setup["MIX"]["trial"](
            setup["LAB"]["LAB"], source, at, labels, reverse, word, stop
        )
        return [books, exterior, *outputs]
    except Exception as err:
        return dict(failure=type(err).__name__, detail=str(err))


def acquire():
    setup = run_path(str(HOME / "mark_native.py"))
    lab = setup["LAB"]
    starts = lab["openings"]()
    results = {}
    for level, reverse in setup["OLD"]["PANELS"]:
        base, nodes, units, shifts, _ = lab["prepare"](level, reverse)
        for flip in (0, 1):
            key = f"{level}/{int(reverse)}/{flip}"
            labels, _ = DATA[key]
            assert tuple(labels[:7]) == tuple(units)
            pri = base.a.priority[:, ::-1].copy() if flip else base.a.priority
            batch = results[key] = {}
            for idx in setup["OLD"]["ENROLLED"]:
                amounts, doors = starts[idx]
                local = [(a + d) % 3 for a, d in zip(shifts, doors, strict=True)]
                parent = lab["FULL"]["launch"](base, nodes, units, amounts, local)
                initial, at = setup["mount"](parent.a, nodes, labels, pri)
                source = type(parent)(initial)
                batch[str(idx)] = {
                    w: trial(setup, source, at, labels, reverse, w) for w in WORDS
                }
            print("Acquired", key, flush=True)
    return json.dumps(results, sort_keys=True, separators=(",", ":")).encode()


def forecast(x, y, word):
    """Frozen before the run, from U's first two retained bits."""
    a, b = 1 - x, 1 - y
    return {
        "GGGG": (a, b),
        "TJTJ": (a, b),
        "TJGG": (a, y),
        "GGTJ": (a, y),
        "GGGT": (x ^ y, a),
        "TJGT": (1 - (x ^ y), a),
        "GTTJ": (x ^ y, x),
    }[word]


def prefix(row):
    """Fourteen books and delivered C marks through two commands."""
    (cuts, pages, _), _, clocks, _ = row
    head = tuple(
        bytes.fromhex(page)[:n] for page, n in zip(pages, cuts[13], strict=True)
    )
    n = sum(b >= 3 for b in head[1])
    return tuple(map(tuple, cuts[:14])), head, tuple(clocks[:n])


def clock_check(chart, at, labels, record, path):
    """Retrospective comparison, from C and V. No operation or opening name."""
    book = M["decode"](chart, labels, record[0][1])["C"]
    inc = chart[labels[0]][1]
    c, p, s = labels[1], at[2045], at[1941]
    pre_p, pre_s = inc.index(p) < inc.index(c), inc.index(c) < inc.index(s)
    delta = max(path[0])
    received = [inc[b - 3] for b in bytes.fromhex(record[3]) if b >= 3]
    misses = 0
    for k, (x, y) in enumerate(path, 2):
        a = 3 * k - 2 + delta - pre_p * (1 - x)
        baseline = 3 * k - 1 + delta
        if k < 6:
            end = M["mark"](book, "u", k + delta)
            assert book[end - 2] in "wW"
            early = int(book[end - 2] == "w")
        else:
            early = 1 - y
        b = baseline + pre_s * early
        dates = tuple(M["mark"](received, v, k) for v in (p, s))
        assert dates == (a, b) and a < b
        misses += b != baseline + pre_s * (1 - y)
    return dates, misses


def earlier_dates():
    """Transport the same comparison to the earlier 64 J/G books."""
    raw = decompress(PREV["FILE"].read_bytes())
    assert sha256(raw).hexdigest() == PREV["DIGEST"]
    chart, at = M["LAB"]["layout"](202, 0)
    labels, _ = DATA["202/0/0"]
    cases = misses = 0
    for arms in json.loads(raw).values():
        for row in arms.values():
            path = PREV["measured"](chart, at, labels, row)
            _, err = clock_check(chart, at, labels, row, path)
            cases += 1
            misses += err
    assert cases == 64
    print("Earlier 640 dates. Passive extrapolation misses:", misses)


def test_arm(chart, at, labels, refs, start, word, record):
    path = PREV["measured"](chart, at, labels, record)
    assert path[0] == start
    slots, extra, _, bids = MIX["split"](record[0], 4)
    assert len(bids) == 7 and bids == refs[path[-1]]["RR"][3]
    blank = refs[start]["RR"][0]
    assert slots[:4] == blank[:4]
    assert all(a[7:] == b[7:] for a, b in zip(slots, blank, strict=True))
    for j, k in enumerate(word):
        begin, end = path[j : j + 2]
        assert end == MIX["image"](begin, k)
        blocks = slots[4 + 4 * j : 8 + 4 * j]
        prev, pulse, _, _ = refs[begin]["K" if k == "G" else k]
        assert MIX["inside"](blocks) == MIX["inside"](prev[4:8])
        if k == "G":
            x, y = begin
            assert tuple(len(blocks[t][i]) for i in (2, 6) for t in (0, 3)) == (
                y,
                1 - x,
                2 - x,
                1 + y,
            )
            assert extra[j] == MIX["immediate"](chart, labels, *end)
        else:
            assert extra[j] == pulse[0]
    assert MIX["inside"](slots[-3:]) == MIX["inside"](refs[path[-1]]["RR"][0][-3:])
    book = bytes.fromhex(record[3])
    inc = chart[labels[0]][1]
    answer = M["BASE"]["analyze"](book, inc, labels[1], at[2045], at[1941], 6)
    assert answer == forecast(*start, word)
    dates, misses = clock_check(chart, at, labels, record, path)
    count = sum(op < 3 for part in slots[4:20] + extra for bs in part[:7] for op in bs)
    assert count == 84 + 2 * (path[-1][0] - start[0] - path[-1][1] + start[1])
    return answer, count, dates, misses


def sign(bits):
    x, y = (1 - 2 * b for b in bits)
    return (x, y, x * y)


def rotate(state, word):
    for a, b in zip(word[::2], word[1::2], strict=True):
        x, y, z = state
        state = {"GG": (x, y, z), "TJ": (x, -y, -z), "GT": (-z, x, -y)}[a + b]
    return state


def predicted_twice(pair, word):
    """Two copies, one per preparation member. Use only integer arithmetic."""
    a, b = map(sign, pair)
    state = tuple((x - y) // 2 for x, y in zip(a, b, strict=True))
    assert sum(x * x for x in state) == 2
    vec = rotate(state, word)
    result = Counter()
    for ij in MIX["POINTS"]:
        inner = sum(x * y for x, y in zip(sign(ij), vec, strict=True))
        assert inner in (0, -2, 2)
        result[tuple(1 - i for i in ij)] = inner**2 // 4
    return result


def check(batch):
    assert set(batch) == set(DATA)
    openings = M["BASE"]["OPENING"]
    failures = [
        (key, i, w, row)
        for key, group in batch.items()
        for i, arms in group.items()
        for w, row in arms.items()
        if isinstance(row, dict)
    ]
    assert not failures, failures
    dates = set()
    errors = 0
    for key, group in batch.items():
        level, _, flip = map(int, key.split("/"))
        chart, at = M["LAB"]["layout"](level, flip)
        labels, old = DATA[key]
        assert set(group) == set(old)
        refs = {
            openings[int(i)]: {
                w: MIX["split"](rows[w], len(w)) for w in ("K", "J", "T", "RR")
            }
            for i, (_, rows) in old.items()
        }
        cases = {}
        for i, arms in group.items():
            start = openings[int(i)]
            assert set(arms) == set(WORDS)
            assert len({r[1] for r in arms.values()}) == 1
            for head in ("GG", "TJ"):
                assert len({prefix(arms[head + w]) for w in ("GG", "TJ", "GT")}) == 1
            cases[start] = {}
            for w, row in arms.items():
                answer, cost, t, missed = test_arm(
                    chart, at, labels, refs, start, w, row
                )
                errors += missed
                dates.add(t)
                cases[start][w] = answer, cost, t
                if key == "202/0/0" and w == "GGGG":
                    assert (
                        row == json.loads(decompress(PREV["FILE"].read_bytes()))[i][w]
                    )
        for pair in combinations(MIX["POINTS"], 2):
            for w in WORDS:
                counts = Counter(cases[xy][w][0] for xy in pair)
                assert counts == predicted_twice(pair, w)
        for w, total in zip(WORDS, (168, 168, 168, 168, 170, 166, 170), strict=True):
            assert sum(cases[t][w][1] for t in [(0, 0), (1, 1)]) == total
        for xy in ((0, 0), (1, 1)):
            if key == "5/0/1":
                assert {row[2] for row in cases[xy].values()} == {
                    (16 + xy[0], 17 + xy[0])
                }
            if key == "202/0/0":
                assert cases[xy]["GGGG"][2] == (16 + xy[0], 18)
                assert cases[xy]["TJGG"][2] == (16 + xy[0], 17 + 2 * xy[0])
    assert errors == 114
    print("1680 receipt dates. Passive extrapolation misses:", errors)
    print(
        "168 paths, 336 answers, 1176 bids, 252 paired distributions. U dates:",
        sorted(dates),
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--native"]):
        raise SystemExit("Use --native only for reacquisition.")
    data = decompress(FILE.read_bytes())
    assert sha256(data).hexdigest() == DIGEST
    check(json.loads(data))
    earlier_dates()
    if sys.argv[1:]:
        assert data == acquire()
        print("All native books match.")
