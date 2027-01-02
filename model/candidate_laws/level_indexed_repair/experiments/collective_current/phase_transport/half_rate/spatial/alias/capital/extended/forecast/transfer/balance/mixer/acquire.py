"""One grant at either end, both, or neither. Optionally delay the right grant."""

from concurrent.futures import ProcessPoolExecutor
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parent / "acquire.py"))
Q = A["Q"]
FILE = HERE / "pages.json.gz"
DELAY = "675470324818f18565570c0e9dd72fe184a74c5a8d7e24bc1d23cfcc0403fbc9"
LATER = HERE / "delayed.json.gz"
PLAN = "800aabe283a4a35e06a8c4b0ff3c04fa70b8e255b7b8178836750350db13a2a0"
FOUR = A["FOUR"]


def openings():
    assert sha256((HERE / "PLAN.md").read_bytes()).hexdigest() == PLAN
    rows = [r for r in A["openings"]() if set(r[2][::2]) <= set("fo")]
    assert len(rows) == 64
    return rows


def roles(rings):
    return rings[0][2], rings[0][3], rings[0][-2], rings[2][2]


def branch(K, parent, nodes, rev, layout, funding, trigger=None):
    import numpy as np

    b = K["fork"](parent)
    start = b.credit + b.debit
    assert np.all(np.diff(b.start) >= start + 60)
    assert b.front.shape[1] >= parent.front.shape[1] + 60
    send, args = A["mounting"](K, b)
    expected = parent.stock.copy()
    for source, value in zip(layout, funding, strict=True):
        if value:
            i = nodes[source]
            assert not send(i, True)
            expected[i] += 1
    assert np.array_equal(b.stock, expected)
    assert np.array_equal(b.credit + b.debit, start)
    total = int(expected.sum())
    history = []
    before = start
    # Keep the complete post-cut pages. Service boundaries allow the
    # intervention to be audited without serving as elapsed time.
    issued = 0
    for i in range(40):
        if i == 20:
            # Allocate a further bounded continuation. The pending services,
            # balances, ordinals and complete preceding books stay in place.
            b = K["fork"](b)
            send, args = A["mounting"](K, b)
        assert K["native"]().advance(*args, rev, 1) == 0
        end = b.credit + b.debit
        assert b.stock.min() >= 0 and int(b.stock.sum()) == total
        assert np.all((end >= before) & (end <= before + 3))
        history.append(
            {
                w: b.words(j)[before[j] :].tobytes().hex()
                for w, j in nodes.items()
                if before[j] != end[j]
            }
        )

        if trigger and not issued:
            u, slot, delay = trigger
            count = sum(op % 8 == slot for op in b.words(nodes[u])[start[nodes[u]] :])
            assert count <= delay
            if count == delay:
                expected = b.stock.copy()
                source = nodes[layout[1]]
                expected[source] += 1
                assert not send(source, True)
                assert np.array_equal(b.stock, expected)
                assert np.array_equal(b.credit + b.debit, end)
                total += 1
                issued = i + 1
        before = end
    if trigger:
        return issued, history
    return history


def chunk(task):
    rows, delay_test = task
    src = run_path(str(A["A"]["LAB"]["LAB"] / "acquire.py"))
    K = src["PRICE"]["K"]
    raw = Q["load"]()
    _, readers, circuits, chart, sites = Q["LAB"]["layout"](rows[0][0])
    layout = roles(circuits)[2:]
    u, _, p, _ = readers[1]
    slot = chart[u][1].index(p) + 3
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
            while page(u).count(slot) < k:
                assert not parent.settled
                parent.advance(limit=1, reverse=bool(rev))
            assert [len(page(w)) for w in sorted(chart)] == marks[k - 1][0]
            assert all(books[w].startswith(page(w)) for w in chart)
            if delay_test:
                for d in (1, 2):
                    if k + d <= len(marks):
                        issued, hist = branch(
                            K, parent, nodes, rev, layout, (1, 0), (u, slot, d)
                        )
                        results.append([level, rev, t, k, d, issued, hist])
            else:
                runs = [branch(K, parent, nodes, rev, layout, f) for f in FOUR]
                results.append([level, rev, t, k, runs])
        parent.advance(reverse=bool(rev))
        assert parent.settled and all(page(w) == books[w] for w in chart)
    return results


def main():
    delay_test = "--delayed" in sys.argv
    assert sha256((HERE / "DELAY_PLAN.md").read_bytes()).hexdigest() == DELAY
    path = LATER if delay_test else FILE
    rows = openings()
    with ProcessPoolExecutor(max_workers=4) as pool:
        results = pool.map(
            chunk, [(rows[j : j + 8], delay_test) for j in range(0, len(rows), 8)]
        )
        data = [row for batch in results for row in batch]
    assert len(data) == (448 if delay_test else 320)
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
        ["--delayed"],
        ["--delayed", "--record"],
    ):
        raise SystemExit("Enable assertions. --record writes a new archive.")
    main()
