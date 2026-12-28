"""Run a one-door preparation and matching controls on the physical chart."""

from dataclasses import replace
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[3] / "charge/circulation"))
from trial import measure, physical, prices  # noqa: E402
from acquire import Q, assemble  # noqa: E402


def challenge(bank, ids, u, s, roster):
    # Hold the far side for the three prices at U. On separate copies try
    # to buy the first return from S to U, including beside collectors.
    return [
        prices(bank, ids, [u], roster, through_cost=True),
        *[measure(bank, ids, [s] * n, roster)[1] for n in (1, 2)],
    ]


def collect(width):
    rosters, cases = [{}, {}], []
    for priority, roster in enumerate(rosters):
        mesh, ids, _ = assemble(width, priority, False)
        for s in sorted(Q):
            for u in physical.chart(s):
                if physical.drain(u // 2):
                    continue
                assert u not in Q
                trials = []
                for occupied, advance in ((1, 0), (0, 1), (0, 0), (1, 1)):
                    stock = np.zeros_like(mesh.stock)
                    hand = np.zeros_like(mesh.hand)
                    stock[ids[u]] = occupied
                    hand[ids[u]] = (physical.chart(u).index(s) + advance) % 3
                    hand[ids[s]] = physical.chart(s).index(u)
                    cold = physical.Settlement(replace(mesh, stock=stock, hand=hand)).advance()
                    assert cold.settled and not cold.debit.any()
                    hot, paid = measure(cold, ids, [u], roster)
                    trials.append([challenge(cold, ids, u, s, roster), paid,
                                   challenge(hot, ids, u, s, roster)])
                cases.append([priority, u, s, trials])
    return dict(rosters=rosters, cases=cases)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record to create a missing archive.")
    data = collect(4)
    assert data == collect(7)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "books.json.gz"
    if sys.argv[1:]:
        with file.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print(len(data["cases"]), "contact and priority pairs", sha256(raw).hexdigest())
