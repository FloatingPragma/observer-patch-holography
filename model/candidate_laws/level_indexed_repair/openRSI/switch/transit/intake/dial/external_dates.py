"""Read signed pasts at pulse and issue events using only ordinal payment matches.

Run from this directory for the three base books.
Include --dispatch for the 216 controls from the separate dispatch archive.
"""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
import sys


def archive(path, digest):
    raw = decompress(Path(path).read_bytes())
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def read(args):
    source = archive(
        "../../../../../experiments/tidal_shape/loops/source.json.gz",
        "94771f254e68be2a7b9aab53bd2ebeee2f102cc73557afdb2c1bd34a26f0a463",
    )
    arms = dict(A="3,3,0,0,0", B="4,1,1,0,0", C="4,0,1,0,1")
    base = archive(
        "returns/peer/relay/four.json.gz",
        "4d14de9ad16c94e5f61d075bf8fb37c9e5dccbffd6617d1d815c0829710f8ef7",
    )
    cases = {k: r for k, r in base.items() if k.endswith("/14-29-31-50")}
    assert len(cases) == 3
    if args:
        rows = archive(
            "radar/dispatch.json.gz",
            "fa77b94a9970c21987b3b46029ffa878c70d360bfa2489399d973e2f2a3a7e96",
        )
        assert len(rows) == 216
        cases.update({k: r["panel"] for k, r in rows.items()})
    for key, r in cases.items():
        arm, tag = key.split("/")
        ports = {
            int(u): pair[:2]
            for u, pair in (source[arms[arm]]["roster"] | r["extra"]).items()
        }
        if tag.startswith("reverse-"):
            u = int(tag.split("-")[1])
            ports[u] = [ports[u][0], ports[u][1][::-1]]
        yield (
            key,
            {
                int(u): [
                    (c // 3, ports[int(u)][c // 3][c % 3]) for c in bytes.fromhex(word)
                ]
                for u, word in r["words"].items()
            },
        )


def check(key, w):
    def events(u, edge):
        return [i for i, event in enumerate(w[u], 1) if event == edge]

    a, b, s = events(131, (1, 170)), events(170, (1, 135)), events(170, (0, 131))
    assert len(a) == len(s)
    if len(b) < 17 or len(s) < 14 or not b[14] < s[11] < b[15] < s[13] < b[16]:
        return None
    sent = defaultdict(list)
    received = defaultdict(list)
    for u, word in w.items():
        for i, (incoming, v) in enumerate(word, 1):
            if incoming:
                received[v, u].append(i)
            elif v in w:
                sent[u, v].append(i)
    assert sent.keys() == received.keys()
    source = {
        (v, j): (u, i)
        for (u, v), times in sent.items()
        for i, j in zip(times, received[u, v], strict=True)
    }

    def past(u, pos):
        reached = dict.fromkeys(w, 0)
        todo = [(u, pos)]
        while todo:
            v, end = todo.pop()
            if end > reached[v]:
                todo.extend(
                    source[v, i]
                    for i in range(reached[v] + 1, end + 1)
                    if (v, i) in source
                )
                reached[v] = end
        return reached

    A = {i: past(131, a[i - 1]) for i in (5, 10, 12, 13, 14)}
    B = {j: past(170, b[j - 1]) for j in (7, 15, 17)}
    S = {i: past(170, s[i - 1]) for i in (10, 12, 13, 14)}
    assert A[12][170] >= b[14] and B[17][131] == a[13] - 1 and B[17][170] > s[13]
    assert A[14][170] == s[13]
    assert B[15][77] == A[12][77] and B[15][106] == A[12][106]
    assert B[17][77] == A[14][77] and B[17][106] == A[14][106]
    assert A[5][77] + A[5][106] < B[7][77] + B[7][106]
    outside = w.keys() - {131, 170}
    before = B[7][131] >= a[4]
    assert all(A[14][u] <= B[17][u] and B[15][u] <= A[12][u] for u in outside)
    if before:
        assert all(A[5][u] <= B[7][u] for u in outside)
    else:
        assert A[5][170] < b[6]
        print(key, "A5 and B7 incomparable")
    shared = {i for i in S if all(A[i][u] == S[i][u] for u in outside)}
    assert {10, 14} <= shared and b[11] < s[9] < b[12]
    if 13 in shared:
        assert b[15] < s[12] < s[13] < b[16]
    if key.endswith("14-29-31-50"):
        assert [(r[77], r[106]) for r in (A[5], B[7], A[12], B[15], A[14], B[17])] == [
            (60, 35),
            (60, 36),
            (126, 84),
            (126, 84),
            (146, 102),
            (146, 102),
        ]
    return before, 13 in shared, 12 in shared, key


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--dispatch"]):
        raise SystemExit(__doc__)

    records = [check(key, w) for key, w in read(sys.argv[1:])]
    assert records.count(None) == (190 if sys.argv[1:] else 0)
    hits = [r for r in records if r is not None]
    exceptions = {k for before, _, _, k in hits if not before}
    assert exceptions == (
        {"A/reverse-170", "B/reverse-170", "C/reverse-170", "B/move-27-71"}
        if sys.argv[1:]
        else set()
    )
    count = Counter(tuple(row[:3]) for row in hits)
    assert len(hits) == (29 if sys.argv[1:] else 3)
    assert sum(q for p, q, r, k in hits) == (26 if sys.argv[1:] else 3)
    assert sum(q or r for p, q, r, k in hits) == (28 if sys.argv[1:] else 3)
    print(
        "hits",
        len(hits),
        "A5 before B7",
        len(hits) - len(exceptions),
        "same external prefixes at 10,13,14",
        sum(q for p, q, r, k in hits),
        "at 10,12 or 13,14",
        sum(q or r for p, q, r, k in hits),
    )
    print(count)
