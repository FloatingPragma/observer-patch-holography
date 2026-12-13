"""Separation-resolved charge pairs within a tagged positive nine."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import two_ages as a

UNIT = a.UNIT
LAGS = np.arange(1, 10)


def weights(cuts):
    # The last recorded cut encloses nine and has outward reading +3.
    q = np.diff(cuts[:, :10], axis=1, prepend=0)
    assert (np.sort(q, axis=1) == [-3, 0, 0, 0, 1, 1, 1, 1, 1, 1]).all()
    cross = np.column_stack([(q[:, :-d] * q[:, d:]).sum(1) for d in LAGS])
    assert (cross.sum(1) == -3).all()
    out = {"pass_rate": np.ones(len(q))}
    for d in LAGS:
        c = q[:, :-d] * q[:, d:]
        out[f"like{d}"] = (c == 1).sum(1)
        out[f"unlike{d}"] = (c == -3).sum(1)
    return out


def pbank(bank):
    # The three positive launches, then their real and imaginary pairings.
    return bank[3:6] + bank[-6:]


def read(mounted=False):
    raw = Path(a.__file__).with_suffix(".json").read_bytes()
    prior = json.loads(raw)
    chart = a.e.m.route(12, mounted)
    manifest = a.e.m.source(mounted)[0]["manifest_sha256"]
    assert manifest == prior["manifest"] and all(
        prior[k] == v for k, v in chart.items()
    )
    data = a.e.m.sector(12)[0]
    rows = a.layouts(data, 1)
    weights_by_lag = weights(data[3][rows[:, 0]])
    line = a.c.fragments(data, chart)[0]
    flights = {t: v[rows] for t, _, v, *_ in a.e.stops(mounted, "release", a.TRAIN)}
    # Build only the two-address blocks needed for the P reader.
    opposing = np.concatenate([flights[t][:, :, :, :3] for t in a.TRAIN], axis=3)
    pair = np.arange(rows.size).reshape(-1, 2)
    r, _ = a.detector(pair, line[rows.ravel()], opposing.reshape(-1, 5, 6))
    triple = a.scores(data[0][rows[:, 0]])[1]
    series = {}
    for t, v in flights.items():
        y = v.reshape(-1, 10, 6)
        accepted = r @ y
        entries = {}
        for key, z in (
            ("full", accepted),
            ("triples", accepted * triple[:, None, None]),
            ("unfiltered", y),
        ):
            bank = a.records(z, weights_by_lag)
            expected = prior["tags"]["P"]["train"][str(t)][key]["pass_rate"]
            assert bank["pass_rate"] == expected
            entries[key] = {name: pbank(b) for name, b in bank.items()}
        series[str(t)] = entries
    return dict(
        manifest=manifest,
        **chart,
        two_ages_sha256=sha256(raw).hexdigest(),
        unit=UNIT,
        series=series,
    )


if __name__ == "__main__":
    a.e.cli(read, __file__)
