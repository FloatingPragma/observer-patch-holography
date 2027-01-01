"""Retrospective resolution of the two routes on the second echo_feed placement."""

from collections import Counter, defaultdict
from functools import cache
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
import sys

DEFAULT = Path(__file__).resolve().parents[10] / "tidal_shape" / "echo_feed"
P, H, D, F, Y, U, Z = 1728332, 1728345, 1727676, 1727667, 1727670, 1727653, 1728322
HASHES = {
    "books": "8b97c830ded3b51f61fe470f0c2de965682426182dfa8b0397ca81a48e17f234",
    "reserve": "1cc4a65af375ef3383d790b3bf7cf60237afe7cde651b701d6a20df4be54375b",
}


def doors(chart, words):
    incoming, sent = defaultdict(list), defaultdict(list)
    for u, word in words.items():
        for k in word:
            if k >= 3:
                incoming[u].append(chart[u][1][k - 3])
            else:
                sent[u, chart[u][0][k]].append(len(incoming[u]))
    return incoming, sent


def forecast(chart, words, out, reserve):
    """No F book, H return stamp, source label or opening hand."""
    assert set(words) == {P, H, D, Y, U, Z}
    incoming, sent = doors(chart, words)
    direct = [0] + [i for i, u in enumerate(incoming[H], 1) if u == P]
    count = [0]
    for u in incoming[H]:
        count.append(count[-1] + (u == P))
    groups = words[P].split(bytes(range(3)))
    assert all(g.count(3 + chart[P][1].index(H)) == 1 for g in groups[1:91])

    def paid(j):
        return 3 + chart[P][1].index(F) in groups[j]

    starts_y = out[0] == 0 and (paid(1) or words[D][0] >= 3)

    # Work backwards along a route by matching the latest available
    # receipt at v to the issuer's local credit. No duration is used.
    def prior(v, u, n):
        r = incoming[v][:n].count(u)
        return sent[u, v][r - 1] if r else 0

    rows = []
    for k in sent[Y, F]:
        t = count[out[k - 1]]
        if not (24 <= t <= 82 if reserve else 21 <= t <= 85):
            continue
        age = 3 if paid(t + 2) else 4
        j = direct[t + age]
        threshold = k + int(not starts_y)
        delta = None
        if age == 4:
            z = prior(H, Z, j - 1)
            u = prior(Z, U, z)
            d = prior(U, D, u)
            delta = incoming[D][:d].count(F) - threshold
        first = j - int(delta == 0)
        if reserve or 25 <= count[first] <= 88:
            rows.append((k, j, first, threshold, delta))
    return starts_y, rows


def audit(chart, words, back, prediction, counts):
    """Now open all books. Independently check the mark at each sender."""
    starts_y, rows = prediction
    incoming, sent = doors(chart, words)
    receipts = [i for i, slot in enumerate(words[H]) if slot >= 3]
    first_door = next(k for k in words[F] if k < 3)
    assert starts_y == (chart[F][0][first_door] == Y)

    @cache
    def frontier(u, n):
        if u == Y or n == 0:
            return n, ()
        v = incoming[u][n - 1]
        r = incoming[u][:n].count(v)
        old = frontier(u, n - 1)
        mark, path = frontier(v, sent[v, u][r - 1])
        return (mark, path + (v,)) if mark > old[0] else old

    for k, j, first, threshold, delta in rows:
        assert back[first - 2] < k == back[first - 1] == back[j - 1]
        via = first < j
        assert frontier(H, first) == (k, (Y, F, D, U, Z) if via else (Y, F, P))
        # A repeated maximum at H would not certify what P sent.
        ordinal = incoming[H][:j].count(P)
        assert frontier(P, sent[P, H][ordinal - 1]) == (k, (Y, F))
        if delta is None:
            continue
        assert frontier(F, sent[F, D][threshold - 1])[0] == k
        assert frontier(F, sent[F, D][threshold - 2])[0] < k
        occupied = incoming[H][j - 2] == Z and receipts[j - 2] + 1 == receipts[j - 1]
        counts[delta] += 1
        counts["Z present"] += occupied
        if via:
            assert occupied
            assert incoming[H][j - 2 : j] == [Z, P]
            assert j == first + 1


def check(directory=DEFAULT):
    for name, digest in HASHES.items():
        raw = decompress((Path(directory) / (name + ".json.gz")).read_bytes())
        assert sha256(raw).hexdigest() == digest
        lab = next(a for a in json.loads(raw) if a["sites"][0] == P)
        chart = {int(k): v for k, v in lab["chart"].items()}
        assert chart[F][0] == [D, Y, P] and chart[H][1][:2] == [Z, P]
        counts = Counter()
        total = 0
        for r in lab["runs"].values():
            words = {int(k): bytes.fromhex(v) for k, v in r["words"].items()}
            pred = forecast(
                chart,
                {u: words[u] for u in (P, H, D, Y, U, Z)},
                r["marks"][0],
                name == "reserve",
            )
            audit(chart, words, r["marks"][1], pred, counts)
            total += len(pred[1])
        assert total == (117 if name == "books" else 145)
        assert counts == (
            {-2: 4, -1: 11, 0: 6, "Z present": 9}
            if name == "books"
            else {-2: 10, -1: 18, 0: 5, "Z present": 20}
        )
        print(name, dict(counts))


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) > 2:
        raise SystemExit(
            "Enable assertions. Optional argument is the echo_feed directory."
        )
    check(*sys.argv[1:])
