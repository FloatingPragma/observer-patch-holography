"""Buy the independent work ruler on quiet and source-treated native copies."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "selection.py"))
F = run_path(str(HERE.parent / "acquire.py"))
A = F["A"]
SIZES = (24, 96)


def purchase(bank, u, k):
    child = A["reserve"](bank, {u: k})
    cut = bank.credit + bank.debit
    version = int(cut[u])
    old = child.funding_log.get((u, version), ())
    A["advance_reserved"](child, {u: k})
    assert child.settled and child.funding_log[u, version] == old + (k,)
    touched = np.flatnonzero((child.credit + child.debit) != cut)
    out = {}
    for v in map(int, touched):
        codes = child.words(v)[cut[v] :]
        bins = np.bincount(codes, minlength=6)
        assert len(bins) == 6
        out[str(v)] = list(map(int, bins))
    return out


def measure(key, rows, original, displaced):
    level, seed = map(int, key.split("/"))
    mesh = A["prepare"](level, seed=seed)
    stock = np.zeros_like(mesh.stock)
    stock[list(A["layers"](mesh))] = 1
    cold = A["Settlement"](
        replace(mesh, stock=stock, mask=np.zeros_like(mesh.mask))
    ).advance()
    assert cold.settled and not (cold.debit + cold.credit).any()
    required = S["needed"](rows)
    bought = {}
    seen = set()
    for label, stations in required.items():
        if label == "blank":
            base = cold
        else:
            s, q = map(int, label.split("/"))
            base, receipt = F["shot"](cold, s, q)
            registered = (
                original["books"][f"central/{q}"]
                if s == 0
                else original["books"][f"displaced/{q}"]
                if s == original["displaced"]
                else displaced[str(s)][str(q)]
            )
            assert base.settled and receipt == registered
        empty = A["reserve"](base, [])
        empty.advance()
        assert (empty.credit == base.credit).all() and (empty.debit == base.debit).all()
        readings = {}
        for u in sorted(stations):
            for k in SIZES:
                entry = purchase(base, u, k)
                readings[f"{u}/{k}"] = entry
                seen.update(map(int, entry))
        bought[label] = readings
    return dict(
        sink=int(mesh.sink),
        ruler=bought,
        roster={
            str(u): [mesh.near[u].tolist(), mesh.priority[u].tolist()]
            for u in sorted(seen)
        },
        names={
            str(u): str(2 * mesh.names[u // 2] + u % 2)
            for u in sorted(set.union(*required.values()))
        },
    )


def main():
    rows = S["selections"]()
    all_original = F["load"](HERE.parent.parent / "books.json.gz")
    extra = F["load"](HERE.parent.parent / "projected/neighbours.json.gz")
    out = {}
    for key, roster in rows.items():
        out[key] = measure(key, roster, all_original[key], extra[key])
        print(
            key,
            sum(len(x) for x in out[key]["ruler"].values()),
            "purchases",
            flush=True,
        )
    return out


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions.")
    raw = json.dumps(main(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "bids.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
