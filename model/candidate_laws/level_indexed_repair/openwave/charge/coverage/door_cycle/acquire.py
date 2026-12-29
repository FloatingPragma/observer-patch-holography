"""Issue the three one-contact transfers with a common surrounding bank."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
CHARGE = HERE.parents[3] / "experiments/particle_identification/charge"
sys.path.insert(0, str(CHARGE / "circulation"))
from trial import measure, physical, prices  # noqa: E402
from acquire import Q, assemble  # noqa: E402


def acquire(width):
    rosters = [{}, {}]
    rows = {}
    donors = sorted(
        {u for s in Q for u in physical.chart(s) if not physical.drain(u // 2)}
    )
    assert len(donors) == 49
    for priority, roster in enumerate(rosters):
        mesh, ids, _ = assemble(width, priority, False)
        for u in donors:
            neighbours = physical.chart(u)
            hand = np.zeros_like(mesh.hand)
            for v in neighbours:
                hand[ids[v]] = physical.chart(v).index(u)
            for h, v in enumerate(neighbours):
                hand[ids[u]] = h
                for occupied in (0, 1):
                    stock = np.zeros_like(mesh.stock)
                    stock[ids[u]] = occupied
                    cold = physical.Settlement(
                        replace(mesh, stock=stock, hand=hand.copy())
                    ).advance()
                    assert cold.settled and not (cold.credit + cold.debit).any()
                    before = prices(cold, ids, [u], roster, through_cost=True)
                    paid, transfer = measure(cold, ids, [u], roster)
                    after = prices(paid, ids, [u], roster, through_cost=True)
                    target = [measure(paid, ids, [v] * n, roster)[1] for n in (1, 2)]
                    # Check on three disposable copies that all other ready
                    # doors around U agree, including the two nonselected ones.
                    neighbours_back = [
                        measure(cold, ids, [w, w], roster)[1] for w in neighbours
                    ]
                    rows[f"{priority}/{u}/{h}/{occupied}"] = [
                        before,
                        transfer,
                        after,
                        target,
                        neighbours_back,
                    ]
    return dict(rosters=rosters, rows=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--record", action="store_true")
    if not __debug__:
        parser.error("Enable assertions.")
    args = parser.parse_args()
    panels = acquire(4)
    assert panels == acquire(7)
    raw = json.dumps(panels, sort_keys=True, separators=(",", ":")).encode()
    destination = HERE / "books.json.gz"
    if args.record:
        with destination.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(destination.read_bytes()) == raw
    print(len(panels["rows"]), "balanced native preparations on each physical collar")
