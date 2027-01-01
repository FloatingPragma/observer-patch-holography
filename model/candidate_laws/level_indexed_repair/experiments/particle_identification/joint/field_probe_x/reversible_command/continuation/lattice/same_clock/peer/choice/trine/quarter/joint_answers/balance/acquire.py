"""Compare two first receipts before choosing the middle relay."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
J = run_path(str(HERE.parent / "acquire.py"))
P = J["P"]
D = P["D"]
A, Q, LAB = P["A"], P["Q"], P["LAB"]


def write(quiet, ids, cells, config):
    plans = [D["schedule"](cfg, 0) for cfg in config]
    b = LAB["DRV"]["fork"](quiet)
    app = LAB["Lab"](b, ids)
    for c in cells:
        for k in D["SUPPLY"]:
            app.funds(c[k], 1)
    for c, plan in zip(cells, plans, strict=True):
        app.command([ids[c[key]] for key in plan[0]])
    assert b.credit.sum() == b.debit.sum() == 18
    return b


def finish(written, ids, cells, reverse):
    b = LAB["DRV"]["fork"](written)
    app = LAB["Lab"](b, ids)
    marks = []
    for k, base in (("u", 3), ("r0", 5)):
        (byte,) = b.words(ids[cells[1][k]])
        assert byte % 8 >= 3 and byte // 8 in (base, 7)
        marks.append(byte // 8 == 7)
    switch = int(marks[0] != marks[1]) ^ reverse
    for j, c in enumerate(cells):
        order = D["schedule"]((0, 0, 0), switch if j == 1 else 0)[1]
        app.command([ids[c[key]] for key in order])
    for c in cells:
        for key in D["RETIRE"]:
            app.park(c[key])
    assert b.credit.sum() == b.debit.sum() == 11 * len(cells)
    assert b.stock[-1] == 8 * len(cells) and b.stock[:-1].max() == 1
    assert not b.page.any()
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
        b = write(quiet, ids, cells, config)
        runs = {}
        for reverse in (0, 1):
            ready = finish(b, ids, cells, reverse)
            assert not ready.credit[j]
            for first in (0, 1):
                for last in (0, 1):
                    label = f"{first}{last}{reverse}"
                    for order in (1, -1):
                        shot = P["release"](ready, ids, cells, (first, 1, last), order)
                        assert shot.credit[j] == 3 and shot.debit[j] == 2
                        receipts = J["snapshot"](shot, sites)
                        assert runs.setdefault(label, receipts) == receipts
        trials[name[:2]] = {"before": J["snapshot"](b, sites), "runs": runs}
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
