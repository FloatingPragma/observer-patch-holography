"""Can the late signed records and latest clock reports determine the remaining price?"""

from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "read.py"))
X = R["X"]
V = range(38)
# One saving, two savings, successful last grant on the first case.
PAIRS = [
    ((12, 19), (12, 30), 33),
    ((19, 20), (30, 20), 20),
    ((0, 30), (12, 30), 33),
    ((34, 34), (37, 34), 14),
    ((7, 19), (7, 30), 33),
    ((32, 30), (7, 30), 7),
]


def menu():
    for n in (96, 108):
        for p in sorted({p for a, b, _ in PAIRS for p in (a, b)}):
            yield p, n, None
        for a, _, u in PAIRS:
            yield a, n, u


def view(cold, p, n, bid, words, snaps):
    slots, h0, lane0, init, credit, debit, flip = cold
    hand, lane, marks = h0, lane0, init
    c, d = credit[:], debit[:]
    for j, (grants, w) in enumerate(
        zip(
            [[p[0]], [p[1]], [0, 1] * n] + ([] if bid is None else [[bid]]) + [[26]],
            words,
            strict=True,
        )
    ):
        start = hand
        hand, lane, expected = X["replay"](hand, slots, grants, lane)
        assert w == [expected.get(str(v), "") for v in V]
        pages = R["pages"](w)
        old = marks
        marks, full, _ = R["FRONTS"](flip, pages, marks)
        if j == 2:
            assert hand == start
            assert X["replay"](start, slots, [0, 1] * 6)[0] == start
            assert len(snaps) == 15
            spans = [[] for _ in V]
            for t, (rc, dc, mm) in enumerate(snaps, 82):
                for u in V:
                    i, k = rc[u] - c[u], dc[u] - d[u]
                    end = i + k
                    assert (
                        i >= 0 and k >= 0 and sum(b >= 251 for b in pages[u][:end]) == i
                    )
                    assert tuple(mm[u]) == (full[u][i - 1] if i else old[u])
                    if u in (0, 1) and t in (82, 96):
                        assert k == 3 * (t // 2)
                    h = (start[u] + k) % 3
                    surplus = (n if u in (0, 1) else 0) + i - k
                    spans[u].append((rc[u], dc[u], h, surplus, tuple(mm[u]), end))
            output = []
            for v, s in enumerate(spans):
                a, b = s[0], s[-1]
                assert a[2] == b[2] and b[3] == a[3] - (6 if v < 2 else 0)
                assert b[4] == tuple(x + 15 for x in a[4])
                assert b[0] > a[0] and b[1] > a[1]
                first = a[-1]
                local = tuple(
                    (j, k, h, r, m, pages[v][first:end]) for j, k, h, r, m, end in s
                )
                # Advance of 0 at each completed intake, -1 at any earlier receipt.
                samples = []
                for prior, after in zip(s, s[1:]):
                    delta = after[0] - prior[0]
                    if delta:
                        samples.extend([-1] * (delta - 1) + [after[4][0] - prior[4][0]])
                output.append((local, tuple(samples)))
        for u in V:
            c[u] += len(full[u])
            d[u] += len(pages[u]) - len(full[u])
    counts = tuple(len(full[u]) for u in (13, 16))
    return output, counts


def segments(word, k):
    return {(word * (k + 1))[j : j + k] for j in range(len(word))}


def obscured(d, v, k):
    cases = {p: segments(words[v][1], k) for p, words in d.items()}
    return {(p, q) for p, _, _ in PAIRS for _, q, _ in PAIRS if cases[p] & cases[q]}


def audit():
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "ebbfa07dc8ec7373fae1908d6a4bddfb0ccb4b449f32dc75f1221764a20ef3d4"
    )
    reference = None
    cover = []
    for expected, (flip, opening, records) in zip(
        (False, True), json.loads(raw), strict=True
    ):
        assert flip == expected
        slots, h, lane = X["initial"](1744, flip, dict(zip(map(str, V), opening)))
        raw_pages = R["pages"](opening)
        marks, full, _ = R["FRONTS"](flip, raw_pages, [(0, 0)] * 38)
        credit = list(map(len, full))
        debit = [len(w) - i for w, i in zip(raw_pages, credit)]
        cold = slots, h, lane, marks, credit, debit, flip
        trial = {}
        for args, (p, n, bid, books, snaps) in zip(menu(), records, strict=True):
            assert args == (tuple(p), n, bid)
            trial[args] = view(cold, tuple(p), n, bid, books, snaps)
        for n in (96, 108):
            d = {p: o for (p, N, b), (o, c) in trial.items() if n == N and b is None}
            hits = []
            for p, q, bid in PAIRS:
                assert min(trial[p, n, None][1]) < 3 <= min(trial[p, n, bid][1])
                assert min(trial[q, n, None][1]) >= 3
                hits.append({v for v in V if d[p][v][0] == d[q][v][0]})
            assert set.union(*hits) == set(V)
            cover.append(hits)
            observed = {p: [line for _, line in output] for p, output in d.items()}
            if reference is None:
                reference = observed
            assert observed == reference
            assert not obscured(d, 28, 7) & obscured(d, 32, 7)
            assert all(obscured(d, 28, 6) & obscured(d, v, 6) for v in V)
    remaining = set(V)
    for (a, b, _), groups in zip(PAIRS, zip(*cover)):
        hit = set.intersection(*groups)
        print(a, b, sorted(hit & remaining))
        remaining -= hit
    assert not remaining
    print(
        "On ten native starts, all 38 have collisions. Seven entries at 28 and 32 suffice here."
    )
    return reference


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    audit()
