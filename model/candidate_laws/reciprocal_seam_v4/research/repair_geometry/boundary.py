"""One earlier exposure before an actual strict service, as a counterfactual."""

import json

import numpy as np

from ....reciprocal_seam.electric import CHARGE_THIRDS as Q, repair_terms
from ....reciprocal_seam.engine import native_inputs
from ...source import RUNS, check_chart
from ...dynamics import Sector
from ..free_records.box import cli


def opening(a, b):
    return sum(
        float(abs(t.amplitude) ** 2) for t in repair_terms(a, b) if t.collar is not None
    )


def read(mounted=False):
    chart = check_chart(mounted)
    runs = json.loads((RUNS / "manifest.json").read_bytes())["runs"]
    row = next(t for t in runs if t["level"] == 1)
    with np.load(RUNS / row["archive"]) as data:
        raw, electric = data["primary_rows"], data["electric"]
        ports, _ = native_inputs(data["neighbors"], data["reverse"], raw)
    ranks = np.ascontiguousarray(raw[:, 8:14]).view("<u2")

    def priority(i, j):
        s = next(k for k, p in ports[i] if p == j)
        return int(ranks[i, s])

    edges = ((66, 67), (66, 28), (25, 66))
    priorities = [priority(*e) for e in edges]
    assert priorities == [1, 4, 8] and priorities == [priority(j, i) for i, j in edges]
    sites = [25, 66, 67, 28]
    assert raw[sites, 0].tolist() == [2, 0, 1, 0]
    assert electric[sites, 5].tolist() == [Q[x] for x in (6, 0, 4, 0)]
    assert raw[25, 2] == raw[66, 2] == 2 and raw[67, 2] == 1
    assert all(opening(t, 0) == 0 for t in (0, 4))
    assert opening(6, 0) == 1 and opening(6, 4) == 0
    trial = Sector((edges[0],), {66: 0, 67: 4}, (0,))
    responses = []
    for n in (0, 1, 2):
        z = trial.evolve(n)
        assert trial.fluxes == ((0,), (0,))
        probability = sum(
            abs(z[j]) ** 2 * opening(6, w[0]) for j, w in enumerate(trial.words)
        )
        responses.append(dict(early=n, strict=float(probability)))
    return dict(
        manifest_sha256=chart["manifest_sha256"],
        owners=sites,
        contacts=[list(t) for t in edges],
        priorities=priorities,
        registered=responses[0],
        changed_order=responses[1:],
    )


if __name__ == "__main__":
    cli(read, __file__)
