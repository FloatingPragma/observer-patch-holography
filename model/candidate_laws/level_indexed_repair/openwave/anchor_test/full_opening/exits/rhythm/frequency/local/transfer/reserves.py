"""Account for every transfer between two local dates on 18's book."""

from bisect import bisect_right
from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "prompt.py"))
D = P["D"]


def interval(g, lo, hi):
    # Each endpoint includes only the causal past of this particular issue.
    # Count all postings between the two resulting local book positions.
    cuts = [g.front(18, g.ticks[18][n - 1], False) for n in (lo, hi)]
    assert all(x <= y for x, y in zip(*cuts))
    for v, target in ((0, 2), (32, 54)):
        assert cuts[0][v] - bisect_right(g.ticks[v], cuts[0][v]) > target + 2
    loss = []
    sent = {}
    got = {}
    for v, (a, b) in enumerate(zip(*cuts)):
        if v in (34, 37):
            assert a > 0
        out = bisect_right(g.ticks[v], b) - bisect_right(g.ticks[v], a)
        loss.append(2 * out - b + a)
        signs = g.rows[v][a:b]
        for door, u in enumerate(D[v]):
            sent[v, door] = signs.count(248 + door)
            if u < 38:
                receipts = g.got[u][v]
                before, after = (bisect_right(receipts, d[u]) for d in cuts)
                got[v, door] = after - before
                for count, cut in zip((before, after), cuts):
                    assert count <= bisect_right(g.sent[v][u], cut[v])
    sink = sum(count for k, count in sent.items() if k not in got)
    unmatched = sum(sent[k] - w for k, w in got.items())
    assert sum(loss) == sink + unmatched
    return sent, got, loss, sink, unmatched, cuts


def main():
    raw = decompress((HERE / "prompt.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "dec58f17df4ea3330adb217d0ee44d9a1072334369e129a0c10f1edbce299571"
    )
    template = None
    totals = Counter()
    for flip, cold, trials in json.loads(raw):
        slots, _, _ = P["X"]["initial"](1744, flip, cold)
        for zero, prep, bids, (_, pages, reports, paid) in trials:
            g = P["L"]["Books"](slots, pages)
            if not bids:
                assert paid == []
                for s in range(218, 319):
                    out, received, loss, collected, change, _ = interval(g, s, s + 12)
                    if template is None:
                        template = out
                    assert out == template and all(
                        k in received or D[k[0]][k[1]] == 38 for k in out
                    )
                    assert all(received[k] == out[k] for k in received)
                    assert len(
                        [t for t in P["L"]["phase_reading"](reports, s, 0) if t < 12]
                    ) == len(prep)
                    assert sum(out.values()) == 420
                    assert loss == [6, 6] + [0] * 36
                    assert collected == 12 and change == 0
                    totals["full"] += 1
                for s in (240, 276):
                    _, _, loss, collected, change, _ = interval(g, s, s + 6)
                    assert (*loss[:2], collected, change) == {
                        (): (3, 5, 7, -2),
                        (34,): (4, 4, 6, -2),
                        (37,): (3, 3, 7, -7),
                        (34, 37): (4, 4, 6, -9),
                    }[tuple(prep)]
                    totals["half"] += 1
                continue
            # Align the two possible purchase turns at issue 240 or 276.
            s = 240 if bids[0] < 340 else 276
            _, _, loss, collected, change, cuts = interval(g, s, s + 48)
            ((issues, receipts),) = paid
            assert cuts[0][11] < issues + receipts < cuts[1][11]
            stored = 1 - sum(loss[2:])
            assert sum(loss[:2]) + 1 == stored + change + collected
            assert collected == 48
            row = (*loss[:2], stored, change)
            assert (
                row
                == {
                    (): (23, 24, -1, 1),
                    (34,): (24, 23, 0, 0),
                    (37,): (23, 24, 1, -1),
                    (34, 37): (24, 24, 4, -3),
                }[tuple(prep)]
            ), row
            totals["bid"] += 1
    assert totals == {"full": 2424, "half": 48, "bid": 192}
    print(
        "Matched intervals", totals, "issues per full interval", sum(template.values())
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
