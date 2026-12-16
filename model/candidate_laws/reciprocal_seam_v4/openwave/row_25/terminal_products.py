"""Two sharp transfers on the r7904 ten-seat tail and its preceding pair."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ...dynamics import CHARGE_THIRDS as Q, Sector

OUT = Path(__file__).with_suffix(".json")
N = (1, 1, 2, 2, 3, 3, 4, 5, 5)
P = (1, 1, 2, 2, 3, 3, 4, 4, 5)
U, L = 4, 5


def path():
    root = OUT.parents[1]
    route = json.loads((root / "row_13/front_gap.json").read_text())
    raw = (root / "row_15/nine_meter.json").read_bytes()
    chart = json.loads(raw)
    stock = json.loads((root / "row_15/nine_native.json").read_text())
    assert sha256(raw).hexdigest() == stock["meter_sha256"]
    assert stock["manifest"] == chart["manifest"] == route["manifest"]
    assert route["holders"][-10:] == chart["holders"]
    assert route["priorities"][-9:] == chart["priorities"]
    assert route["priorities"][-11::10] == [44, 43]
    assert sorted(N + (U,)) == sorted(P + (L,)) == [1, 1, 2, 2, 3, 3, 4, 4, 5, 5]
    return route["manifest"], tuple(route["holders"][-12:])


def visit(names, word, k):
    """One isolated release on seats k and k+1, frozen boundary given by the cuts."""
    cuts = [0, *map(int, np.cumsum([Q[j] for j in word]))]
    assert cuts[-1] == 0
    edge = names[k : k + 2]
    trial = Sector([edge], dict(zip(edge, word[k : k + 2], strict=True)), [cuts[k + 1]])
    ext = dict(zip(trial.owners, trial.exterior, strict=True))
    assert [ext[i] for i in edge] == [-cuts[k], cuts[k + 2]]
    for labels, flux, rate in zip(
        trial.words, trial.fluxes, abs(trial.evolve(1)) ** 2, strict=True
    ):
        pair = tuple(labels[trial.owners.index(i)] for i in edge)
        out = word[:k] + pair + word[k + 2 :]
        assert sum(Q[j] for j in out[: k + 1]) == flux[0]
        yield out, float(rate)


def compare(names, feed, extra):
    """Role order is donor, receiver, nine target seats, companion."""
    initial = (extra, 0) + N + (feed,)
    events = dict(charge=0.0, P_L=0.0, L_U=0.0, P_L_U=0.0)
    for mid, q in visit(names, initial, 10):
        for word, r in visit(names, mid, 0):
            nine = word[2:11]
            positive = tuple(sorted(nine)) == P
            lower = word[-1] == L
            upper = word[1] == U
            flags = (
                sum(Q[i] for i in nine) == 3 and lower,
                positive and lower,
                lower and upper,
                positive and lower and upper,
            )
            for name, hit in zip(events, flags, strict=True):
                if hit:
                    events[name] += q * r
    return events


def report():
    manifest, names = path()
    return dict(
        manifest=manifest,
        holders=names,
        N=N,
        P=P,
        rows=[
            dict(
                companion=u,
                donor=v,
                direct=compare(names, u, v),
                reflected=compare(names[::-1], u, v),
            )
            for u in (0, U)
            for v in (0, U)
        ],
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
