"""An extra receipt and a lower bound on the memory used to date an interval."""
from collections import Counter
from pathlib import Path
from runpy import run_path

PACE = run_path(str(Path(__file__).with_name("read.py")))
MOVES = (95, 111, 127, 135)


def inserted(lab, q, before, after):
    """What does the buyer learn at the first difference between the two releases?"""
    p, _, d, _, _, f, y = lab["sites"]
    first = y == 662980
    u = p if first else d
    assert before["marks"] == after["marks"]
    a, b = before["words"], after["words"]
    assert a.keys() == b.keys()
    assert {int(k) for k in a if a[k] != b[k]} == {f, u}
    early, late = (bytes.fromhex(w[str(u)]) for w in (a, b))
    diff = [i for i, (x, z) in enumerate(zip(early, late, strict=True)) if x != z]
    i, j = diff[0], diff[-1]
    incoming = lab["chart"][str(u)][1]
    code = 3 + incoming.index(f)
    assert early[:i].count(0) == early[:i].count(2) == q
    assert early[i - 4 : i] == bytes((0, 1, 2, 4 if first else 3))
    assert early[i] == late[j] == code
    assert early[i + 1 : j + 1] == late[i:j]
    assert late[i] == (5 if not first and q in (111, 135) else 0)
    if late[i] == 5:
        assert incoming[2] == 1727679
        assert a[str(incoming[2])] == b[str(incoming[2])]
    return code, late[i]


def contexts(w):
    """Count gaps indexed by their previous two codes and the newly read code."""
    return Counter(w[i - 2 : i + 1] for i in range(2, len(w)))


def bound(w):
    # In 45...45 compare the two receipts coded 5, not the two coded 4.
    start = [i for i, x in enumerate(w) if x == 4][28:157]
    assert len(start) == 129 and all(w[i + 1] == 5 for i in start)
    spans = {w[a : b + 2] for a, b in zip(start, start[1:])}
    for span in spans:
        issues = sum(x < 3 for x in span)
        assert issues in (2, 3)
        # Unit gaps except for a missing 3 between the burst and receipt 4.
        elapsed = sum(1 + (a < 3 and b == 4) for a, b in zip(span[1:], span[2:]))
        assert elapsed == 3 + issues
    excess = Counter()
    for i in range(3):
        triple = bytes((i, (i + 1) % 3, (i + 2) % 3))
        short, long = (bytes((4, 5)) + s + bytes((4, 5)) for s in (triple[:2], triple))
        assert short in spans and long in spans
        excess.update(contexts(long))
        excess.subtract(contexts(short))
    return {tuple(k): n for k, n in excess.items() if n}


def matched(sites, chart, books, sent, pairs):
    """Cancel unknown launch intervals, retaining the preceding code at both ends."""
    f = sites[5]
    excess = Counter()
    for u, i, j, expected, first, second in pairs:
        door = chart[u][0].index(f)
        launches = [k for k, c in enumerate(books[u], 1) if c == door]
        for k, receiver, add in ((i, first, excess.update), (j, second, excess.subtract)):
            a, b = launches[k - 1 : k + 1]
            assert books[u][a - 2 : b] == bytes(map(int, expected))
            left, right = sent[u, a], sent[u, b]
            assert left[0] == right[0] == f
            word = books[f][left[1] - 2 : right[1]]
            assert word == bytes(map(int, receiver))
            add(contexts(word))
    assert {tuple(k): n for k, n in excess.items() if n} == {
        (0, 1, 2): 1, (1, 2, 0): 1, (2, 0, 1): 1
    }


def travel_limit(sites, chart, books, sent, receipts, sample):
    """Two placements of the Y issue give both upper bounds on the clock gap."""
    p, _, d, _, _, f, y = sites
    matched(sites, chart, books, sent, [
        (p, 99, 29, "50123450", "3451204", "145204"),
        (p, 31, 97, "501240", "2450134", "245014"),
        (d, 96, 31, "01234501", "4501245", "4501345"),
        (d, 32, 38, "0124501", "4520145", "451245"),
    ])
    assert chart[f] == [[y, d, p], [y, p, d]]
    launches = [i for i, x in enumerate(books[p], 1) if x == 0]
    for k, j, span in ((95, 72, "4501234"), (99, 76, "451204")):
        start = sent[p, launches[k - 1]][1]
        stop = sent[p, launches[k]][1]
        assert books[f][start - 1 : stop] == bytes(map(int, span))
        assert sample[j][1] == k
        assert sent[f, start + span.index("0")] == (y, receipts[y][j - 1])
        if k == 95:
            buyer, reply = sent[f, start + span.index("2")]
            assert buyer == p and launches[k - 1] < reply < launches[k]


def check():
    controls = PACE["archive"]("books")
    deliveries = dated = 0
    cases = Counter()
    for lab, ref in zip(PACE["archive"]("extra"), controls, strict=True):
        assert lab["sites"] == ref["sites"] and lab["chart"] == ref["chart"]
        h = str(lab["sites"][1])
        table = PACE["scale"](bytes.fromhex(ref["runs"]["FS112"]["words"][h]))
        assert set(lab["runs"]) == {f"{q}{s}" for q in MOVES for s in ("early", "late")}
        for q in MOVES:
            runs = {"FS" + s: lab["runs"][f"{q}{s}"] for s in ("early", "late")}
            cases[inserted(lab, q, runs["FSearly"], runs["FSlate"])] += 1
            for key in runs:
                _, records = PACE["score"](dict(lab, runs=runs), key, table, q, double=False)
                sites, chart, books, _, _, sample = records
                if key == "FSearly" and q == 95 and sites[-1] == 662980:
                    travel_limit(*records)
                deliveries += PACE["flights"](*records, floor=True)
                dated += len(sample)
                p, _, d, _, _, f, y = sites
                if key == "FSearly":
                    assert bound(books[f]) == {
                        (0, 1, 2): 1, (1, 2, 0): 1, (2, 0, 1): 1
                    }
                # Verify the predicted payments at F, independently of the buyer's word.
                a, b = [i for i, x in enumerate(books[f]) if x == 4][q - 1 : q + 1]
                orders = [chart[f][0][x] for x in books[f][a:b] if x < 3]
                expected = [y, d, p] if y == 662980 else [y, p, d]
                assert orders == (expected if key == "FSearly" else expected[:2])
    assert cases == {(5, 0): 4, (4, 0): 2, (4, 5): 2}
    return dated, deliveries


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
