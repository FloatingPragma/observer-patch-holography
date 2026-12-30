"""Pay the two first-step range comparisons at the certified finite budget."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
PREV = run_path(str(HERE.parent / "acquire.py"))
F, A = PREV["F"], PREV["A"]
K = 1253
BUYERS = (0, 4, 6, 9, 1)


def buy(base, buyer):
    grant = {buyer: K}
    child = A["reserve"](base, grant)
    begin = base.credit + base.debit
    start = int(begin[buyer])
    old = child.funding_log.get((buyer, start), ())
    A["advance_reserved"](child, grant)
    assert child.settled and child.funding_log[buyer, start] == old + (K,)
    words = {}
    for u in map(int, np.flatnonzero(child.debit + child.credit != begin)):
        bins = np.bincount(child.words(u)[begin[u] :], minlength=6)
        assert len(bins) == 6
        words[str(u)] = bins.tolist()
    return dict(
        words=words,
        funding=[buyer, start, K],
        sink_gain=int(child.stock[child.a.sink] - base.stock[base.a.sink]),
    )


def measure():
    mesh = A["prepare"](202, seed=1477)
    stock = np.zeros_like(mesh.stock)
    stock[list(A["layers"](mesh))] = 1
    blank = A["Settlement"](
        replace(mesh, stock=stock, mask=np.zeros_like(mesh.mask))
    ).advance()
    assert blank.settled and not (blank.credit + blank.debit).any()
    treated, pulse = F["shot"](blank, 0, 96)
    original = F["load"](HERE.parents[2] / "books.json.gz")["202/1477"]
    assert treated.settled and pulse == original["books"]["central/96"]
    roster = {}
    out = {}
    for arm, base in [("blank", blank), ("treated", treated)]:
        empty = A["reserve"](base, []).advance()
        assert (base.credit == empty.credit).all() and (base.debit == empty.debit).all()
        out[arm] = {}
        for u in BUYERS:
            r = buy(base, u)
            out[arm][str(u)] = r
            for key in r["words"]:
                v = int(key)
                roster[key] = [mesh.near[v].tolist(), mesh.priority[v].tolist()]
    names = {str(u): str(2 * mesh.names[u // 2] + u % 2) for u in BUYERS}
    return dict(sink=int(mesh.sink), roster=roster, names=names, bids=out)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions.")
    raw = json.dumps(measure(), sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "bids.json.gz"
    if sys.argv[1:]:
        with dest.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print("All ten threshold purchases replayed.")
