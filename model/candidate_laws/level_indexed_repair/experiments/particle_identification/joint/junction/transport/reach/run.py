"""Release into an empty source and record all unmarked books to clearance."""

from dataclasses import replace
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[3] / "charge")]
from acquire import Q, assemble, measure, physical  # noqa: E402
from guides import guides, next_after, targets  # noqa: E402


def working(u):
    return not physical.drain(u // 2)


def acquire(width):
    rosters = [{}, {}]
    cases = {}
    chart = physical.chart
    for priority, roster in enumerate(rosters):
        mesh, ids, _ = assemble(width, priority, False)
        for s, t, path in guides(Q, chart, working):
            j = path[-1]
            turns = targets(t, path, chart, working)
            hand = np.zeros_like(mesh.hand)
            for u, v in turns.items():
                hand[ids[u]] = chart(u).index(v)
            menu = {"single": [s], "full": [s, s]}
            if next_after(j, s, chart) == t:
                menu.update(gap=[s, s], relay=[j, j])
            for setting, grants in menu.items():
                stock = np.zeros_like(mesh.stock)
                for u in set(turns) - {s}:
                    stock[ids[u]] = 1
                if setting == "gap":
                    stock[ids[path[-2]]] = 0
                cold = physical.Settlement(replace(mesh, stock=stock, hand=hand)).advance()
                assert cold.settled and not cold.debit.any()
                _, row = measure(cold, ids, grants, roster)
                cases[f"{priority}/{s}/{t}/{setting}"] = row
    return dict(cases=cases, rosters=rosters)


def direct(mesh, ids, j, t, advanced, roster):
    # The control parks J one door ahead and starts it vacant.
    stock = np.zeros_like(mesh.stock)
    hand = np.zeros_like(mesh.hand)
    stock[ids[j]] = int(not advanced)
    stock[ids[t]] = 1
    hand[ids[j]] = (physical.chart(j).index(t) + int(advanced)) % 3
    hand[ids[t]] = next(i for i, v in enumerate(physical.chart(t)) if v != j and working(v))
    cold = physical.Settlement(replace(mesh, stock=stock, hand=hand)).advance()
    assert cold.settled and not cold.debit.any()
    _, row = measure(cold, ids, [j], roster)
    return row


def contacts(width):
    rosters = [{}, {}]
    cases = {}
    for priority, roster in enumerate(rosters):
        mesh, ids, _ = assemble(width, priority, False)
        for t in sorted(Q):
            for j in physical.chart(t):
                if working(j):
                    cases[f"{priority}/{j}/{t}"] = [
                        direct(mesh, ids, j, t, advanced, roster) for advanced in (False, True)
                    ]
    return dict(cases=cases, rosters=rosters)


def replay(acquisition, filename):
    data = acquisition(4)
    assert data == acquisition(7)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / filename
    if sys.argv[1:] and not file.exists():
        with file.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print(filename, len(data["cases"]), "cases at both widths", sha256(raw).hexdigest())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only for a new archive.")
    replay(acquire, "books.json.gz")
    replay(contacts, "direct.json.gz")
