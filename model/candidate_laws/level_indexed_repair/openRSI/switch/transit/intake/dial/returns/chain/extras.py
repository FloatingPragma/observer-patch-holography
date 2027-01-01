"""Compare the two handoff counts under further funding and a separate launch."""

from gzip import decompress
from hashlib import sha256
from itertools import pairwise
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CHAIN = run_path(str(HERE / "check.py"))
FORK = run_path(str(HERE.parents[1] / "fork" / "check.py"))

# For H, selected arrows with price other than one, differing closes and gaps.
CASES = {
    "plain": (0, 0, 0),
    "pair": (0, 0, 0),
    "three": (0, 0, 0),
    "other9": (4, 90, 50),
    "other10": (6, 78, 59),
    **{f"home{i}": (0, 0, 0) for i in range(1, 5)},
    "home5": (0, 6, 8),
    "home6": (1, 15, 16),
    "home7": (1, 25, 21),
    "home8": (2, 28, 23),
    "home9": (2, 30, 25),
    "home10": (2, 47, 38),
    "home11": (3, 43, 39),
    "home12": (4, 48, 36),
    "long": (6, 47, 45),
    "survey": (7, 48, 47),
}
# Follow-up payments, arrows, closes, gaps, then D failures without a restart
# (arrows, shifted closes, altered gaps, backwards steps).
WAVES = {
    ("A", 1): (25420, 25109, 18450, 17949, 486, 1875, 794, 258),
    ("A", 2): (28713, 28365, 20606, 20077, 477, 1523, 669, 271),
    ("B", 1): (25385, 25074, 18453, 17952, 492, 1883, 787, 261),
    ("B", 2): (28784, 28436, 20708, 20177, 479, 1523, 664, 273),
}


def archive(name, digest):
    raw = (FORK["HERE"] / (name + ".json.gz")).read_bytes()
    assert sha256(raw).hexdigest() == digest
    return json.loads(decompress(raw))


def entries(w, sink):
    # Suppress checks specific to the earlier menu, retaining both updates.
    return CHAIN["count"](w, sink, old=True)[:2]


def read(tape, rc, edges):
    for book in tape.values():
        for (prev, _, run), (d, _, n) in pairwise(book):
            assert d >= prev and (not run or n or d > prev)
    d = {a: tape[u][i][0] for a, (u, i) in rc.items()}
    h = {a: tape[u][i][1] for a, (u, i) in rc.items()}
    gaps = FORK["gaps_for"](rc)
    assert all(d[b] == d[a] + 1 for a, b in edges)
    assert all(d[u, j] > d[u, i] for u, i, j in gaps)
    return d, h, gaps


def diff(d, h, gaps, edges):
    return (
        sum(h[b] != h[a] + 1 for a, b in edges),
        sum(h[a] != v for a, v in d.items()),
        sum(h[u, j] - h[u, i] != d[u, j] - d[u, i] for u, i, j in gaps),
    )


def primary(arm, p, row, books, prices):
    sink = row["sink"]
    totals = [0] * 4
    for name, expected in CASES.items():
        run = FORK["primary"](row, books[f"{arm}/{p}/{name}"], p, name)
        w, s = run[:2]
        assert {u for u, b in w.items() if not b[0][0]} == CHAIN["LEAD"]
        _, rc, e = FORK["matches"](w, s, sink)
        tape, n = entries(w, sink)
        d, h, gaps = read(tape, rc, e)
        assert diff(d, h, gaps, e) == expected
        if name == "plain":
            plain, base, old = run, tape, rc
            assert [tuple(g[:3]) for g in prices["gaps"]] == gaps
            for u, i, j, v, *_ in prices["gaps"]:
                assert d[u, j] - d[u, i] == 2 * v
        assert old.items() <= rc.items()
        assert all(w[u][: len(t)] == t for u, t in plain[0].items())
        assert all(tape[u][: len(t)] == t for u, t in base.items())
        if name == "home3":
            assert FORK["trigger"](name) == {233: (6, 3)}
            assert len(plain[0][233]) == 11 and s[233][0] == 0
            assert w[233][9:14] == ((1, 186), (0, 280), (0, 186), (0, 284), (1, 284))
            assert len({x[0] for x in tape[233][9:13]}) == 1
            early = w[233][:13]
        if name == "home5":
            assert h[280, 5] == h[280, 6] and d[280, 6] - d[280, 5] == 2
        if name == "home6":
            points = [((79, i), (52, j)) for i, j in [(21, 38), (24, 42), (48, 74)]]
            assert set(points) <= set(e)
            assert [(h[a], h[b]) for a, b in points] == [
                (10, 11),
                (20, 21),
                (312, 315) if arm == "A" else (302, 305),
            ]
        totals = [
            a + b for a, b in zip(totals, [n, len(e), len(d), len(gaps)], strict=True)
        ]
    print(arm, p, "19 purchases, payments, arrows, closes, gaps", *totals, flush=True)
    assert totals == (
        [133641, 131290, 106773, 102445]
        if arm == "A"
        else [132845, 130513, 106288, 101961]
    )
    return plain, base, {u for u, _ in old}, early


def wave(arm, p, k, record, plain, base, members, early, sink):
    assert len(members) == 207
    rc, e = FORK["secondary"](record, plain, members, sink, k)
    roster = {int(u): x[:2] for u, x in record["roster"].items()}
    w = {
        int(u): FORK["S"]["answer"](int(u), bytes.fromhex(t), roster)
        for u, t in record["words"].items()
    }
    assert {u for u, b in w.items() if not b[0][0]} == {233}
    assert w[233][:3] == ((0, 186), (0, 284), (0, 280))
    fresh, n = entries(w, sink)
    d, h, gaps = read(fresh, rc, e)
    assert d == h
    first = {}
    for u, i, j in gaps:
        if u in members:
            first.setdefault(u, d[u, j] - d[u, i])
    assert first.keys() == members
    if k == 2:
        assert set(first.values()) == {2}

    # Keep the original purchase boundary, with no subsequent signal at all.
    before = plain[0]
    whole = {u: before.get(u, ()) + w.get(u, ()) for u in w.keys() | before.keys()}
    joint, _ = entries(whole, sink)
    off = 298 if arm == "A" else 288
    assert base[233][-1] == (off, off, 1)
    assert whole[233][:13] == early
    assert sum(x for x, _ in before[233]) == 6
    assert record["paid"]["233"][0] == [0, 3]
    assert before[280][-2:] == ((1, 233), (0, 337)) and w[280][:2] == (
        (1, 233),
        (0, 231),
    )
    assert base[280][-2][:2] == (off + 1, off + 1)
    assert fresh[280][0][:2] == (1, 1)
    assert joint[280][len(before[280])][1] == off + 1
    assert all(z[0] == 0 for z in fresh[233][:3])
    assert before[233][-1] == (0, 280)
    assert all(joint[u][: len(t)] == t for u, t in base.items())
    after = {u: joint[u][-len(b) :] for u, b in w.items()}
    assert [v - off for v, _, _ in after[233][:6]] == [0, 0, 2, 2, 4, 2]
    assert all(after[u][i][1] == off + h[a] for a, (u, i) in rc.items())
    unmarked = {a: after[u][i][0] - off for a, (u, i) in rc.items()}
    assert {unmarked[a] - v for a, v in d.items()} == {0, 2}
    back = sum(b[0] < a[0] for book in joint.values() for a, b in pairwise(book))
    result = (n, len(e), len(d), len(gaps), *diff(d, unmarked, gaps, e), back)
    assert result == WAVES[arm, k]

    # Reset the issue run only at 233. All other workers first receive,
    # overwriting D. The first post-launch label must clear each old close.
    seam = {
        u: off + fresh[u][0][0] - base[u][-1][0]
        for u in w.keys() & base.keys()
        if u != 233
    }
    assert min(seam.values()) == seam[280] == 0
    # The fourth and fifth receipts at 280 are consecutive closes in
    # the combined record. A one-round advance makes every seam strict.
    assert sum(x for x, _ in before[280]) == 4
    assert all(z + 2 > 0 for z in seam.values())
    print(arm, p, "top-ups", k, "unmarked D failures", *result[4:], flush=True)


def main():
    books = archive(
        "books", "3db5700308e1fb59410204a71a9821484631efdf5dee87c47e4752ac24084313"
    )
    waves = archive(
        "returns", "5d66bb74992c62efc451cf103f28cb5bb7abb5edc580ac1f40508aaeee3856c0"
    )
    prices = archive(
        "intervals", "d93ffc9e69416837fc2d7ed406f870b9ebc9a2157eacd162fef9b54049679e6f"
    )
    assert len(books) == 76 and len(waves) == 8
    panels = list(FORK["L"]["TEST"]["R"]["H"]["panels"]())
    for arm, num in [("A", 2), ("B", 3)]:
        for p in (0, 1):
            row = panels[num + 4 * p][1]
            plain, base, members, early = primary(arm, p, row, books, prices[arm])
            for k in (1, 2):
                wave(
                    arm,
                    p,
                    k,
                    waves[f"{arm}/{p}/{k}"],
                    plain,
                    base,
                    members,
                    early,
                    row["sink"],
                )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
