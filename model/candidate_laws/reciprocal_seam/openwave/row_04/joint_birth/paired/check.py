"""Rational, uniform sensitivity from a single observed appointment."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
ARRAY = HERE.parents[1] / "charge_release/electric_count/readings.json"
SOURCES = [ARRAY, HERE.parent / "readings.json", HERE.parent / "outside.json"]


def compute(data, station, outside):
    assert (
        data["manifest_sha256"]
        == station["manifest_sha256"]
        == outside["manifest_sha256"]
    )
    a, b = [
        sp.Matrix([[sp.Rational(v) for v in row] for row in rows])
        for rows in data["calibration"]["differences"]
    ]
    K, J = -a[:, :26], -b[:, :26] / 2
    for p in (2 * J - K, 47 * K - 50 * J):
        assert p == p.T
        while p.rows:
            assert p[0, 0] > 0
            p = p[1:, 1:] - p[1:, :1] * p[:1, 1:] / p[0, 0]
    trace = Q(K.inv().trace())
    assert 52 * trace < 44000 < 210**2
    sigma = Q(str(station["scale"]))
    ds = Q(str(station["scale_error"]))
    lo, hi = sigma - ds, sigma + ds
    s = Q(34, 100)
    assert 0 < lo <= hi and s * s < 1 - Q(47, 50) ** 2
    assert 18 * hi / s < 1 and hi < Q(14, 100) ** 2
    assert (1 + 2 / s) / 2 < Q(7, 2) and (1 + 2 / s**2) / 4 < 5
    eps = Q(str(outside["component_error"]))
    assert eps == Q(1, 10**9)
    scale = hi / lo - 1
    norm_loss = scale / 2 + 2 * Q(14, 100) * Q(7, 2) * 210 * eps
    excess = scale * Q(13, 2) + 2 * hi * 5 * 44000 * eps + 26 * eps + Q(2, 10**7)
    rounding = Q(1, 10**9)
    loss = norm_loss + (Q(1, 2) + 2 * eps) * excess + Q(2, 10**7) + rounding
    first = Q(str(outside["lower"]["1"]))
    assert loss < Q(1, 100000) and first > Q(244, 100000)
    return dict(
        manifest_sha256=data["manifest_sha256"],
        source_sha256=[sha256(p.read_bytes()).hexdigest() for p in SOURCES],
        trace_inverse=str(trace),
        cosine_upper="47/50",
        sine_lower="17/50",
        first_lower=float(first),
        pair_ideal_lower=0.00061,
        loss_ceiling=0.00001,
        pair_reported_lower=0.00060,
        loss_upper_trillionths=(loss * 10**12).__ceil__(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    doc = compute(*(json.loads(p.read_bytes()) for p in SOURCES))
    path = HERE / "guarantee.json"
    if parser.parse_args().write:
        path.write_text(json.dumps(doc, indent=2) + "\n")
    else:
        assert doc == json.loads(path.read_bytes())
