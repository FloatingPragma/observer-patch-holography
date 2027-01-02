"""Predict pulses and bid savings from a prefix, with an extra-grant challenge."""

from gzip import decompress
from hashlib import sha256
from itertools import combinations_with_replacement, permutations
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE.parent / "read.py"))
C, F = T["C"], T["F"]
X, D = F["X"], F["D"]
HEADS = ((), (34,), (37,), (34, 37))
RIVAL = (23, 34)


def signs(page):
    return bytes(x >= 251 for x in bytes.fromhex(page["14"])[:80])


def read14(hand):
    # Only 1 is loaded initially. The other possible first lane is then idle.
    # Truncate at 80 signs. Check full payouts at both loaded stations.
    h = hand.copy()
    funds = [0] * 38
    funds[1] = 288
    loaded = False
    count = 0
    lane = 1
    out = bytearray()
    while len(out) < 80:
        assert funds[1] >= 3 and (not loaded or funds[0] >= 3)
        prior = (funds[0], funds[14])
        for u in range(lane, 38, 2):
            n = min(3, funds[u])
            funds[u] -= n
            if u == 14:
                out.extend([0] * n)
            for _ in range(n):
                v = D[u][h[u]]
                h[u] = (h[u] + 1) % 3
                if v < 38:
                    funds[v] += 1
        if lane == 1:
            out.extend([1] * (funds[14] - prior[1]))
            if not loaded:
                count += funds[0] - prior[0]
                if count >= 2:
                    loaded = True
                    funds[0] += 288
        lane = 1 - lane
    return bytes(out[:80])


def recognized(origin, slots):
    # Equal next doors after rearranging a multiset follow by the order theorem.
    pilot = F["archive"]()[0][2]
    templates = {
        signs(b): tuple(p)
        for (p, n, z), (_, _, b, _), _ in pilot
        if tuple(p) in HEADS and n == z == 240
    }
    assert len(templates) == 4
    long = next(w for w, t in templates.items() if t == (34, 37))
    for size in range(4):
        matches = {}
        count = 0
        close = []
        for p in combinations_with_replacement(range(38), size):
            hands = X["RUN"](D, slots, origin, p)[0]
            word = read14(hands)
            weight = len(set(permutations(p)))
            count += weight
            if word in templates:
                matches[p] = templates[word]
            if word[:79] == long[:79] and word != long:
                close.append(p)
        assert count == 38**size
        print(
            size, count, "recognized", len(matches), "79 only", len(close), flush=True
        )
        if size <= 2:
            assert close == ([RIVAL] if size == 2 else [])
        else:
            assert len(close) == 2
        yield matches, templates


def compare(record, slots, origin, lane, templates, recognized_words):
    (start, n, z), (setup, trigger, pages, probe), reports = record
    assert z == 288 and n in (288, 450)
    p = tuple(start)
    h = origin
    for u, recorded in zip(p, setup, strict=True):
        h, lane, expected = X["replay"](h, slots, [u], lane)
        assert recorded == expected
    assert signs(pages) == read14(h)
    end, lane = F["replay"](h, slots, lane, n, z, trigger, pages)
    assert end == h and probe == X["replay"](end, slots, [26], lane)[2]
    saving = F["price"](end)
    counts = tuple(
        sum(x >= 251 for x in bytes.fromhex(probe.get(str(v), ""))) for v in (13, 16)
    )
    sent, received = F["measuring"](pages, slots, reports)
    book = C["Books"](slots, pages)
    causal = book.front(14, 80, True)
    assert causal[11] < 301 and causal[18] < book.ticks[18][119]
    label = templates.get(signs(pages))
    if label is None:
        assert tuple(sorted(p)) == RIVAL
        double = next(w for w, v in templates.items() if v == (34, 37))
        assert signs(pages)[:79] == double[:79]
        assert saving == 1 and counts == (2, 0)
        assert sent[0] == (308, 51) and received[0] == (121, 51)
        assert sent[1] == (338, 56) and received[1] == (133, 56)
        at = book.got[18][11][50]
        assert book.bounds(book.bracket(18, at), 14, book.sent[14][11]) == (41, 42)
        return 0
    assert recognized_words[tuple(sorted(p))] == label
    assert saving == len(label)
    assert counts == {(): (0, 0), (34,): (2, 0), (37,): (0, 0), (34, 37): (3, 3)}[label]
    want = []
    for r in range(4):
        for u, m, d, j, k in ((37, 308, 121, 51, 41), (34, 323, 127, 54, 43)):
            if u in label:
                want.append((m + 30 * r, d + 12 * r, j + 5 * r, k + 4 * r))
    assert sent == [(m, j) for m, _, j, _ in want]
    assert received == [(d, j) for _, d, j, _ in want]
    for m, d, j, k in want:
        assert m <= book.sent[11][18][j - 1]
        at = book.got[18][11][j - 1]
        for u, pos in ((11, m), (18, at)):
            bounds = book.bounds(book.bracket(u, pos), 14, book.sent[14][11])
            assert bounds == (k, k)
    return len(want)


def main():
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "cff767a6f2f1de0ceff30f90cadc6f740c15f3957847b298faa5221ae73c2a31"
    )
    slots, h, _ = X["initial"](1744, False, F["archive"]()[0][1])
    all_hits = {}
    for hits, templates in recognized(h, slots):
        all_hits.update(hits)
    assert all_hits == {p: p for p in HEADS} | {(33, 37): (37,)}
    targets = {p for t in all_hits for p in permutations(t)}
    assert len(targets) == 7
    for (pr, cold, rows), flip in zip(json.loads(raw), (False, True), strict=True):
        assert pr == flip
        slots, h0, lane = X["initial"](1744, pr, cold)
        assert h0 == h
        awaiting = {
            (p, n) for p in targets | set(permutations(RIVAL)) for n in (288, 450)
        }
        pulses = 0
        for row in rows:
            awaiting.remove((tuple(row[0][0]), row[0][1]))
            pulses += compare(row, slots, h0, lane, templates, all_hits)
        assert not awaiting and pulses == 64
        print(
            "Reversed priority",
            flip,
            "recognized releases 14, matched pulses",
            pulses,
            "rivals 4",
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
