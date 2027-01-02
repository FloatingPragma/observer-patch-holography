"""Move only the right grant to the receipt between two primary payments."""

from concurrent.futures import ProcessPoolExecutor
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE.parent / "acquire.py"))
A, Q = M["A"], M["Q"]
FILE = HERE / "between.json.gz"
PLAN = "750e59b73b32373349c6e145e49ed17ea9427cc20777a6e3d993c052846b91c0"


def chunk(task):
    rows, local = task
    src = run_path(str(A["A"]["LAB"]["LAB"] / "acquire.py"))
    K = src["PRICE"]["K"]
    raw = Q["load"]()
    _, readers, circuits, chart, sites = Q["LAB"]["layout"](rows[0][0])
    layout = M["roles"](circuits)[2:]
    u, _, p, s = readers[1]
    secondary = chart[u][1].index(s) + 3
    slot = chart[u][1].index(p) + 3
    left, right = layout
    det, w = M["roles"](circuits)[:2]
    _, c, _, _, _, y, _, _ = circuits[0]
    (n,) = set(chart[left][1]) - {c, y}
    _, cr, _, hr, *_ = circuits[2]
    (e,) = set(chart[right][1]) - {cr, hr}
    echo = chart[right][1].index(e) + 3
    out = chart[right][0].index(cr)
    if local:
        u, slot = left, chart[left][1].index(n) + 3
    results = []
    for level, rev, t, initial, marks in rows:
        assert level == rows[0][0]
        parent, nodes, early = src["prepare"](
            level, bool(rev), chart, sites, circuits, t, src["SP"]["RIG"]["TABLE"]
        )
        row = raw[f"{level}/{rev}"][t]
        assert early == row[0]
        books, _ = Q["validate_release"](chart, circuits, t, row)
        assert initial == [
            [int(parent.stock[nodes[w]]), int(parent.hand[nodes[w]])]
            for w in sorted(chart)
        ]
        start = parent.debit + parent.credit

        def page(w):
            return parent.words(nodes[w])[start[nodes[w]] :].tobytes()

        for k in range(1, len(marks) + 1):
            while sum(op % 8 == slot for op in page(u)) < k:
                assert not parent.settled
                prior = len(page(right)), len(page(det))
                parent.advance(limit=1, reverse=bool(rev))
            assert [len(page(w)) for w in sorted(chart)] == marks[k - 1][0]
            assert all(books[w].startswith(page(w)) for w in chart)
            if local:
                # Check that the matching X and D events actually occurred in
                # the grant round, rather than earlier in the local prefix.
                assert echo in [op % 8 for op in page(right)[prior[0] :]]
                assert chart[det][1].index(w) + 3 in [
                    op % 8 for op in page(det)[prior[1] :]
                ]
                # All four local counts exclude the preparation payments.
                assert sum(op % 8 == out for op in page(right)) == k - 1
                assert sum(op % 8 == echo for op in page(right)) == k
                assert (
                    sum(op % 8 == chart[det][1].index(w) + 3 for op in page(det)) == k
                )
                assert page(det)[-1] % 8 >= 3 and books[det][len(page(det))] % 8 < 3
                direct = M["branch"](K, parent, nodes, rev, layout, (1, 1))
                results.append([level, rev, t, k, 0, 0, direct])
            for d in (0, 1):
                if k + d + 1 <= len(marks):
                    if local:
                        step, primary = M["branch"](
                            K, parent, nodes, rev, layout, (1, 0), (right, echo, d + 1)
                        )
                        results.append([level, rev, t, k, d + 1, step, primary])
                    trigger = (right, out, d + 1) if local else (u, secondary, d + 1)
                    issued, history = M["branch"](
                        K, parent, nodes, rev, layout, (1, 0), trigger
                    )
                    results.append(
                        [level, rev, t, k, -d - 1 if local else d, issued, history]
                    )
        parent.advance(reverse=bool(rev))
        assert parent.settled and all(page(w) == books[w] for w in chart)
    return results


def main():
    assert sha256((HERE / "PLAN.md").read_bytes()).hexdigest() == PLAN
    local = "--local" in sys.argv
    path = FILE
    rows = M["openings"]()
    with ProcessPoolExecutor(max_workers=4) as pool:
        results = pool.map(
            chunk, [(rows[j : j + 8], local) for j in range(0, len(rows), 8)]
        )
        data = [row for batch in results for row in batch]
    if local:
        reader = run_path(str(HERE / "read.py"))
        pre = reader["M"]
        first = pre["load"]("FILE", pre["FIRST"])
        later = pre["load"]("LATER", pre["NEXT"])
        raw = decompress(path.read_bytes())
        assert sha256(raw).hexdigest() == reader["SHA"]
        mid = iter(json.loads(raw))
        for n, s, t, k, j, step, history in data:
            # JSON keys in the frozen archives are station numbers in decimal.
            history = [{str(v): p for v, p in frame.items()} for frame in history]
            if j == 0:
                control = next(first)
                assert control[:4] == [n, s, t, k] and control[4][-1] == history
            elif j > 0:
                assert next(later) == [n, s, t, k, j, step, history]
            else:
                control = next(mid)
                assert control == [n, s, t, k, -j - 1, step + 1, history]
                assert step > 0
        assert next(first, None) is next(later, None) is next(mid, None) is None
        assert len(data) == 1216
        print(len(data), "local triggers reproduced all 52 signed histories each")
        return
    assert len(data) == 448
    raw = json.dumps(data, separators=(",", ":"), sort_keys=True).encode()
    if "--record" in sys.argv:
        with path.open("xb") as f:
            f.write(compress(raw, compresslevel=5, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(len(data), "cuts", sha256(raw).hexdigest())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in (
        [],
        ["--record"],
        ["--local"],
    ):
        raise SystemExit("Enable assertions. --record writes a new archive.")
    main()
