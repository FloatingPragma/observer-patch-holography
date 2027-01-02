"""Four ordered payments, read by their senders or receivers. See OUTGOING.md."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
A = (19, 8)
B = (40, 23)
INDICES = ((2, 44, 57, 60), (1, 46, 77, 97))
EDGES = ((B, 1, A, 2), (A, 44, B, 46), (A, 57, B, 77), (B, 97, A, 60))


def check():
    c = run_path(str(HERE / "crossed.py"))
    g = run_path(str(HERE / "two_links.py"))["graph"]
    grants = run_path(str(HERE / "six_fringes.py"))["GRANTS"]
    assert grants[3] == [240, 240, 150, 410]
    s = c["S"]
    for rev, (head, start, rows) in zip(
        (False, True),
        c["READ"](HERE / "crossed.json.gz", c["DIGESTS"]["crossed"]),
        strict=True,
    ):
        assert head == [rev, 0, 0, 0, 113, 118] and start == [121, 122]
        [(_, words, _)] = [row for row in rows if row[0] == grants[3]]
        pred, uses, order = g(s, rev, words)
        for first, t, last, u in EDGES:
            # The last possible stop at the earlier payment is strictly
            # earlier than the first possible stop at the later payment.
            begin = uses[first][t][first[1]]
            end = uses[last][u][last[0]]
            reached = {begin}
            for p in order:
                if reached.intersection(pred[p]):
                    reached.add(p)
            assert begin != end and end in reached
        intervals = {}
        for edge, indices in zip((A, B), INDICES, strict=True):
            for station in edge:
                book = s["event"](words, station)
                at = [uses[edge][i][station][1] for i in indices]
                counts = [sum(b >= 3 for b in book[:k]) for k in at]
                if station == edge[0]:
                    assert all(book[k - 1] == 2 for k in at)
                else:
                    assert all(book[k - 1] >= 3 for k in at)
                intervals[station] = (counts[1] - counts[0], counts[3] - counts[2])
        assert intervals == {
            19: (126, 9),
            8: (234 - int(rev), 27),
            40: (135, 60),
            23: (247, 67 - int(rev)),
        }
        rates = {s: Q(v, u) for s, (u, v) in intervals.items()}
        assert min(rates[k] for k in B) / max(rates[k] for k in A) > Q(9, 4)
        assert rates[40] / rates[19] == Q(56, 9)
        assert (Q(6, 5) / Q(4, 5)) ** 2 == Q(9, 4)
        assert Q(2494, 1000) ** 2 < Q(56, 9)
        print("Reversed", rev, "early and late receipts", intervals)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
