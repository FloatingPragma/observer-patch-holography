"""Direct acquisitions on the two complete standard spheres."""

import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[5]))
from continuation import advance_reserved, reserve
from engine import Settlement, prepare

BLOCK = "AB"*120


def records(bank, start, stamps):
    assert bank.settled
    return dict(
        books={str(u): bank.words(u)[start[u]:].tobytes().hex()
               for u in np.flatnonzero(bank.credit + bank.debit > start)},
        clock=[bank.front[j, stamps[u]:bank.credit[u]].tolist()
               for j, u in enumerate((0, bank.a.bea))],
        pages=bank.page.tolist(), latest=bank.known.tolist(),
        direct=bank.direct.tolist(), first=bank.first.tolist(),
        offered=bank.offer.tolist(), acknowledged=bank.ack.tolist(),
    )


def stage(bank, word):
    start = bank.credit + bank.debit
    stamps = bank.credit.copy()
    readers = [0, bank.a.bea]
    active = bank.a.active
    covered = None
    for i, c in enumerate(word, 1):
        advance_reserved(bank, readers if c == "*" else [readers[int(c == "B")]])
        assert bank.settled
        if covered is None and np.all(bank.known[active] > stamps[readers]):
            covered = i
    return records(bank, start, stamps), covered


def prepare_prefix(level, rev):
    mesh = prepare(level, reverse_priority=rev)
    active = np.flatnonzero(mesh.active)
    setup = {str(u): [mesh.near[u].tolist(), int(mesh.hand[u]), int(mesh.mask[u])]
             for u in active}
    opening = Settlement(mesh).advance()
    zeros = np.zeros_like(opening.credit)
    data = dict(setup=setup, opening=records(opening, zeros, zeros))
    parent = reserve(opening, {0: 120, mesh.bea: 120})
    data["prefix"], _ = stage(parent, BLOCK)
    assert not parent.remaining
    return parent, data


def collect(level, rev):
    parent, data = prepare_prefix(level, rev)
    mesh = parent.a
    for order in ("ABB", "BAB", "BBA"):
        trial = reserve(parent, {0: 124, mesh.bea: 125})
        commands, _ = stage(trial, order)
        suffix, covered = stage(trial, BLOCK)
        probe, _ = stage(trial, "***")
        assert not trial.remaining
        data[order] = dict(commands=commands, suffix=suffix, covered=covered, probe=probe)
    return data


def run(record):
    data = {f"{level}/{int(rev)}": collect(level, rev)
            for level in (0, 1) for rev in (False, True)}
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "order.json.gz"
    if record:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("All compact books, pages and inter-observer clock reports match.")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    run(bool(sys.argv[1:]))
