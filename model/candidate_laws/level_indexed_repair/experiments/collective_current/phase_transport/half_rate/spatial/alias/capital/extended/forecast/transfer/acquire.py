"""Fork the untouched appointments and grant one credit without buying a job."""
from concurrent.futures import ProcessPoolExecutor
import ctypes
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parent / "acquire.py"))
Q = A["Q"]
FILE = HERE / "responses.json.gz"


def openings():
    assert sha256((HERE / "PLAN.md").read_bytes()).hexdigest() == (
        "fd5c6cfd13eef030b8632421afd487e89499362cfd1cd613492cd456f9441de5")
    data = decompress((HERE.parent / "offers.json.gz").read_bytes())
    assert sha256(data).hexdigest() == (
        "c7c7fe44fb4d05a55e1b32d3125c875e0054b3b5e7c16f41a38f707c6c11dd6e")
    rows = [r for r in json.loads(data) if r[2][0] == "-"]
    assert [tuple(r[:3]) for r in rows] == [t for t in A["CASES"] if t[2][0] == "-"]
    return rows


def branch(K, parent, nodes, scan, grant):
    import numpy as np

    b = K["fork"](parent)
    start = parent.credit + parent.debit
    assert np.all(np.diff(b.start) >= start + 12)
    assert b.front.shape[1] >= parent.front.shape[1] + 12
    view = K["View"](*(getattr(b, k).ctypes.data for k in K["FIELDS"]))
    args = ctypes.byref(view), b.a.sink, b.a.bea, b.front.shape[1]
    native = K["native"]()
    expected = parent.stock.copy()
    if grant is not None:
        i = nodes[grant]
        cmd = np.array([-i-1, 1], dtype=np.int32)
        assert native.mounted(*args, cmd.ctypes.data, len(cmd)) == 0
        expected[i] += 1
    assert np.array_equal(expected, b.stock)
    assert np.array_equal(start, b.credit + b.debit)
    total = int(parent.stock.sum()) + int(grant is not None)
    assert b.stock.sum() == total
    steps = []
    pos = start
    for _ in range(4):
        assert native.advance(*args, int(scan), 1) == 0
        assert b.stock.sum() == total and b.stock.min() >= 0
        now = b.credit + b.debit
        assert np.all((now >= pos) & (now <= pos+3))
        steps.append({u: b.words(i)[pos[i]:].tobytes().hex()
                      for u, i in nodes.items() if now[i] > pos[i]})
        pos = now
    return [grant, total, steps]


def chunk(rows):
    src = run_path(str(A["LAB"]["LAB"] / "acquire.py"))
    K = src["PRICE"]["K"]
    raw = Q["load"]()
    layout = Q["LAB"]["layout"](rows[0][0])
    _, readers, circuits, chart, sites = layout
    targets = [None, circuits[1][-2], circuits[2][-2]]
    u, _, primary, _ = readers[1]
    slot = 3 + chart[u][1].index(primary)
    results = []
    for n, scan, key, initial, marks in rows:
        assert n == rows[0][0]
        b, nodes, early = src["prepare"](
            n, bool(scan), chart, sites, circuits, key, src["SP"]["RIG"]["TABLE"])
        row = raw[f"{n}/{scan}"][key]
        assert early == row[0]
        books, _ = Q["validate_release"](chart, circuits, key, row)
        assert initial == [[int(b.stock[nodes[v]]), int(b.hand[nodes[v]])]
                           for v in sorted(chart)]
        start = b.credit + b.debit

        def page(v):
            i = nodes[v]
            return b.words(i)[start[i]:].tobytes()

        def snapshot():
            return [sha256(getattr(b, k).tobytes()).digest() for k in K["FIELDS"]]

        for k in (1, len(marks)):
            while page(u).count(slot) < k:
                assert not b.settled
                b.advance(limit=1, reverse=bool(scan))
            assert [len(page(v)) for v in sorted(chart)] == marks[k-1][0]
            assert all(books[v].startswith(page(v)) for v in chart)
            before = snapshot()
            copies = [branch(K, b, nodes, scan, t) for t in targets]
            assert before == snapshot()
            results.append([n, scan, key, k, copies])
        b.advance(reverse=bool(scan))
        assert b.settled and all(books[v] == page(v) for v in chart)
    return results


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    rows = openings()
    with ProcessPoolExecutor(max_workers=4) as pool:
        chunks = pool.map(chunk, [rows[i:i+8] for i in range(0, len(rows), 8)])
        out = [r for group in chunks for r in group]
    data = json.dumps(out, sort_keys=True, separators=(",", ":")).encode()
    if sys.argv[1:]:
        with FILE.open("xb") as f:
            f.write(compress(data, mtime=0))
    assert decompress(FILE.read_bytes()) == data
    print(len(out), sha256(data).hexdigest())
