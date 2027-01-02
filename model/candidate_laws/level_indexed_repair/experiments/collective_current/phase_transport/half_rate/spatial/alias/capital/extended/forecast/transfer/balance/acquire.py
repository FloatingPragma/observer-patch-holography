"""Price complete output since release on copies of the ordinary runs."""

from concurrent.futures import ProcessPoolExecutor
import ctypes
from gzip import compress, decompress
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import sys
import json

HERE = Path(__file__).resolve().parent
TRANSFER = run_path(str(HERE.parent / "acquire.py"))
A = TRANSFER["A"]
Q = A["Q"]
FOUR = ((0, 0), (1, 0), (0, 1), (1, 1))
PLAN = "6938c4a2cc116dfd0e787d1586db2a410eb2f345113458b088839f511e68bb37"
FILE = HERE / "accounts.json.gz"


def openings():
    assert sha256((HERE / "PLAN.md").read_bytes()).hexdigest() == PLAN
    data = decompress((HERE.parents[1] / "offers.json.gz").read_bytes())
    assert (
        sha256(data).hexdigest()
        == "c7c7fe44fb4d05a55e1b32d3125c875e0054b3b5e7c16f41a38f707c6c11dd6e"
    )
    rows = json.loads(data)
    assert [tuple(row[:3]) for row in rows] == list(A["CASES"])
    return rows


def roles(readers, circuits, chart):
    layout = []
    for j, (a, b, w) in enumerate(A["LAB"]["appointments"](readers, circuits)):
        (v,) = set(chart[w][0]) - {a, b}
        layout.append((b, readers[j + 1][0], v))
    return layout


def mounting(K, bank):
    import numpy as np

    view = K["View"](*(getattr(bank, k).ctypes.data for k in K["FIELDS"]))
    args = (ctypes.byref(view), bank.a.sink, bank.a.bea, bank.front.shape[1])

    def send(i, grant=False):
        command = np.array([-i - 1, 1] if grant else [i], dtype=np.int32)
        result = K["native"]().mounted(*args, command.ctypes.data, len(command))
        assert result in (0, 8)
        return result

    return send, args


def purchase(K, b, nodes, layout, opening):
    import numpy as np

    frozen = K["fork"](b)
    start = frozen.credit + frozen.debit
    send, _ = mounting(K, frozen)
    log = []
    for _, u, v in layout:
        for w in (u, v):
            i = nodes[w]
            remaining = 6 - int(b.debit[i] - opening[i])
            assert 0 <= remaining <= 6
            for _ in range(remaining):
                code = send(i)
                log.append([w, 0, code])
                if code:
                    assert not send(i, True) and not send(i)
                    log.extend([[w, 1, 0], [w, 0, 0]])
    for _, u, v in layout:
        for w in (u, v):
            log.append([w, 0, send(nodes[w])])
    changed = {
        int(2 * frozen.a.names[i // 2] + i % 2): frozen.words(i)[start[i] :]
        .tobytes()
        .hex()
        for i in np.flatnonzero(frozen.credit + frozen.debit != start)
    }
    return log, changed


def branch(K, parent, nodes, rev, layout, funding, *, single_steps=32):
    import numpy as np

    b = K["fork"](parent)
    start = b.credit + b.debit
    assert np.all(np.diff(b.start) >= start + 60)
    assert b.front.shape[1] >= parent.front.shape[1] + 60
    send, args = mounting(K, b)
    expected = parent.stock.copy()
    for (source, _, _), value in zip(layout, funding, strict=True):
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
    assert single_steps in (32, 40)
    goal = single_steps if sum(funding) == 1 else 20
    for i in range(goal):
        if i == 20:
            # Allocate a further bounded continuation. The pending services,
            # balances, ordinals and complete preceding books stay in place.
            b = K["fork"](b)
            _, args = mounting(K, b)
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
        if i == 3:
            paid = purchase(K, b, nodes, layout, parent.debit)
        before = end
    return history, paid


def chunk(rows):
    src = run_path(str(A["LAB"]["LAB"] / "acquire.py"))
    K = src["PRICE"]["K"]
    raw = Q["load"]()
    _, readers, circuits, chart, sites = Q["LAB"]["layout"](rows[0][0])
    layout = roles(readers, circuits, chart)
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

        for k in (1, len(marks)):
            while page(u).count(slot) < k:
                assert not parent.settled
                parent.advance(limit=1, reverse=bool(rev))
            assert [len(page(w)) for w in sorted(chart)] == marks[k - 1][0]
            assert all(books[w].startswith(page(w)) for w in chart)
            readings = [
                branch(K, parent, nodes, rev, layout, funding) for funding in FOUR
            ]
            results.append([level, rev, t, k, readings])
        parent.advance(reverse=bool(rev))
        assert parent.settled and all(page(w) == books[w] for w in chart)
    return results


def main():
    assert (
        sha256((HERE / "LATER_PLAN.md").read_bytes()).hexdigest()
        == "ce0aa9482843f18db51527275d77a065f90999cd1c605aedfb68c9c9103963f7"
    )
    rows = openings()
    out = []
    with ProcessPoolExecutor(max_workers=4) as pool:
        for r in pool.map(chunk, [rows[i : i + 8] for i in range(0, len(rows), 8)]):
            out.extend(r)
            if len(out) % 64 == 0:
                print("appointments", len(out), flush=True)
    more = []
    for level, rev, t, k, readings in out:
        tails = []
        for j in (1, 2):
            history = readings[j][0]
            tails.append(history[20:])
            del history[20:]
        more.append((level, rev, t, k, tails))
    for path, content in ((FILE, out), (HERE / "later.json.gz", more)):
        raw = json.dumps(content, sort_keys=True, separators=(",", ":")).encode()
        if sys.argv[1:] and path != FILE:
            with path.open("xb") as f:
                f.write(compress(raw, compresslevel=6, mtime=0))
        assert decompress(path.read_bytes()) == raw
        print(path.name, sha256(raw).hexdigest())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record-later"]):
        raise SystemExit(
            "Enable assertions. --record-later creates the follow-up only."
        )
    main()
