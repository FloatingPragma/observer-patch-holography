"""A one-sided bound on an extra charged-pair cost from three phase comparisons."""

from hashlib import sha256
import json
from math import fsum, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...research.free_records.box import cli
from . import pair

SOURCE = Path(pair.__file__).with_suffix(".json")
SETTINGS = ((1, 1), (4, 1), (4, 0))
WEIGHTS = (32, -5, -3)
SHIFT = 1e-5


def infer(banks):
    """The reader only receives three pairs of three-outcome sign histograms."""
    phases = [pair.phase(bank) for bank in banks]
    terms = list(zip(WEIGHTS, phases, strict=True))
    centre = fsum(w * value for w, (value, _) in terms) / 24
    radius = fsum(abs(w) * err for w, (_, err) in terms) / 24 + 1e-12
    return dict(
        phases=[list(p) for p in phases],
        contrast=[centre - radius, centre + radius],
        extra_pair_upper=centre + radius,
    )


def shifted(s, path, k, price):
    """Control only. Charge an extra price when both lowers occupy the same end."""
    neutral, charged = pair.prepare(s, path, k)
    h = s._generator(s.layers[0])
    project = np.zeros_like(h)
    for end in (path[:2], path[-2:]):
        i = pair.at(s, *end)
        project[i, i] = 1
    assert np.array_equal(h @ project, project @ h)
    u = expm(-1j * (h + price * project))
    return [
        pair.terminal(s, path, u @ ((neutral + z * charged) / sqrt(2))) for z in (1, 1j)
    ]


def ideal_counts(probs):
    """Deterministic controls on the same integer grid, no additional sampling."""
    plus, minus = (round(float(p) * pair.TRIALS) for p in probs[:2])
    return [plus, minus, pair.TRIALS - plus - minus]


def read(mounted=False):
    raw = SOURCE.read_bytes()
    data = json.loads(raw)
    source, links = pair.wiring(mounted)
    assert source == data["source"] and data["trials"] == pair.TRIALS
    assert data["error"] == pair.ERROR
    observed = []
    controls = {price: [] for price in (-SHIFT, 0.0, SHIFT)}
    for j, k in SETTINGS:
        route = pair.PATHS[j - 1]
        panel = data["observations"][j - 1]
        assert panel["path"] == list(route[0]) and len(route[0]) == j + 3
        row = panel["records"][k]
        assert row["outer"] == k
        observed.append(row["signs"])
        sector = pair.book(links, route, k)
        for price, series in controls.items():
            series.append(
                [ideal_counts(p) for p in shifted(sector, route[0], k, price)]
            )
    return dict(
        release=source["release"],
        manifest_sha256=source["manifest_sha256"],
        pair_sha256=sha256(raw).hexdigest(),
        settings=[list(x) for x in SETTINGS],
        units="radians per continuing count",
        observed=infer(observed),
        controls=[dict(shift=r, **infer(banks)) for r, banks in controls.items()],
        electron_rest_energy=None,
    )


if __name__ == "__main__":
    cli(read, __file__)
