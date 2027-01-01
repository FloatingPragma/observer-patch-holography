"""Let each partner decide on its own receipts. Archive all paid words."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
B = run_path(str(HERE.parent / "acquire.py"))
J, P, A, Q, LAB, D = (B[k] for k in ("J", "P", "A", "Q", "LAB", "D"))


def twice(app, ids, payer):
    app.funds(payer, 2)
    app.command([ids[payer], ids[payer]])


def release(written, ids, cells, request):
    b = LAB["DRV"]["fork"](written)
    app = LAB["Lab"](b, ids)
    for i, c in enumerate(cells):
        (byte,) = b.words(ids[c["u"]])
        assert byte % 8 >= 3 and byte // 8 in (3, 7)
        if (byte // 8 == 7) == bool(request & (1 << i)):
            twice(app, ids, c["u"])
    order = D["schedule"]((0, 0, 0), 0)[1]
    for c in cells:
        app.command([ids[c[key]] for key in order])
        book = b.words(ids[c["v"]])
        assert len(book) in (1, 2) and all(w % 8 >= 3 for w in book)
        if len(book) == 1:
            twice(app, ids, c["v"])
    for c in cells:
        for key in D["RETIRE"]:
            app.park(c[key])
    assert b.credit.sum() == b.debit.sum() == 39
    assert b.stock[-1] == 24
    return b


def acquire(width, sense):
    a, ids, cells, chart, _, root = P["L"]["layout"](width, sense)
    quiet = A["Settlement"](a).advance()
    assert quiet.settled and not quiet.credit.any()
    sites = {u: ids[int(u)] for u in chart}
    j = ids[root]
    trials = {}
    for name, config, flip in Q["programs"]():
        if flip:
            continue
        b = B["write"](quiet, ids, cells, config)
        runs = {}
        for request in range(8):
            ready = release(b, ids, cells, request)
            assert not ready.credit[j]
            for reverse in (False, True):
                shot = LAB["DRV"]["fork"](ready)
                J["settle"](shot, ids, [], reverse)
                assert shot.credit[j] == 3 and shot.debit[j] == 2
                record = dict(
                    ready=J["snapshot"](ready, sites), after=J["snapshot"](shot, sites)
                )
                assert runs.setdefault(str(request), record) == record
        trials[name[:2]] = runs
    print(width, sense, root, len(trials), flush=True)
    return dict(mount=[width, sense], trials=trials)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only for first acquisition.")
    raw = json.dumps(
        [acquire(*m) for m in A["MOUNTS"]], sort_keys=True, separators=(",", ":")
    ).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
