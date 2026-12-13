"""Charge profiles at every delay on two low lines, using terminal signed reports."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ..row_13 import steady_pair as s
from . import low_profile as l


def terminal(data, v):
    w, _, _, cuts = data
    minority = w[:, :9].reshape(-1, 3, 3)
    ok = ((minority == 1).sum(2) == 2).all(1)
    amp = np.einsum("i,nij->nj", l.receiver(), v.reshape(-1, 5, 2))
    panels = {}
    for label, name in [(4, "N"), (5, "P")]:
        passed = ok & (w[:, 9] == label)
        x = amp[passed]
        assert len(x) == 81
        weights = abs(x @ s.probes()) ** 2
        rank = (minority[passed] == label).any(2)
        assert (rank.sum(1) == 1).all() and (rank.sum(0) == 27).all()
        positions = rank.T @ weights
        charge = np.array(
            [
                cuts[passed, 4 + r] - (cuts[passed, 3 - r] if r < 4 else 0)
                for r in range(5)
            ]
        )
        assert (charge[4] == (0 if label == 4 else 3)).all()

        def units(a):
            return np.rint(s.UNIT * a).astype(int).tolist()

        panels[name] = dict(
            passed=units(weights.sum(0)),
            minority=units(positions),
            enclosed_thirds=units(charge @ weights),
        )
    return panels


def read(mounted=False):
    raw = Path(s.__file__).with_suffix(".json").read_bytes()
    parent = json.loads(raw)
    chart = s.wiring(mounted)
    assert all(parent[k] == val for k, val in chart.items())
    data, v = s.source()
    g = s.Guide()
    x = v
    stops = []
    for links in s.LAYERS:
        stops.append(terminal(data, x))
        x = g.layer(links) @ x
    return dict(
        **chart, unit=s.UNIT, steady_sha256=sha256(raw).hexdigest(), stops=stops
    )


verify = s.replay("stops")
if __name__ == "__main__":
    s.p.e.cli(read, __file__, verify=verify)
