"""Repeat the address test with the full array, including inconclusive waits."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json

import numpy as np
from scipy.linalg import eigh
import sympy as sp

from ..charge_release.electric_count import measure as m
from .acquire import HERE, WAITS, preparation, source_gradient

INPUT = m.RECORD
D = len(m.SENSORS)
S = 10**11


def certify(response):
    a, b = [
        sp.Matrix([[sp.Rational(v) for v in row] for row in rows]) for rows in response
    ]
    K, J = -a[:, :D], -b[:, :D] / 2

    def positive(A):
        assert A == A.T
        p = A
        while p.rows:
            assert p[0, 0] > 0
            p = p[1:, 1:] - p[1:, :1] * p[:1, 1:] / p[0, 0]

    positive(2 * J - K)
    positive(K - J)
    assert a[:, D] != sp.zeros(D, 1)
    return dict(
        rank=D,
        cosine_open_interval=["1/2", "1"],
        first_change=next(str(x) for x in a[:, D] if x),
    )


def simulate():
    data = json.loads(INPUT.read_text())
    f, _, _, meta = preparation.source(None)
    assert meta["manifest_sha256"] == data["manifest_sha256"]
    assert meta["extra"] == data["extra"]
    ids = m.SENSORS
    assert all(
        list(f.edges[j]) == pair
        for j, pair in zip(ids, data["array"]["listeners"], strict=True)
    )

    def q(x):
        return np.rint(S * x).astype(np.int64).tolist()

    F = f.field[ids]
    vacuum = F @ F.T
    j = meta["pairs"][0]["seam"]
    zeta = 3 * f.write[:, j]
    phase0 = (9 + 6 * float(source_gradient(f, meta))) / 108 - np.dot(
        abs(zeta) ** 2, -f.phase.imag
    )
    signs = {}
    for n in WAITS:
        rot = f.phase**n
        d = (rot - 1) * zeta
        z = np.exp(
            -(np.linalg.norm(d) ** 2) / 2
            + 1j * (np.dot(abs(zeta) ** 2, rot.imag) - phase0 * n)
        )
        reports = np.array([F @ (d * f.phase.conj()), F @ d]) * z
        signs[str(n)] = q(np.stack([reports.real, reports.imag], axis=-1))
    return dict(
        array_sha256=sha256(INPUT.read_bytes()).hexdigest(),
        unit=S,
        p1=0.5,
        stay_products=q(vacuum[m.TRI] / 2),
        signs=signs,
    )


def assess(r, cal, reference):
    data = json.loads(INPUT.read_text())
    assert r["array_sha256"] == sha256(INPUT.read_bytes()).hexdigest()
    response = data["calibration"]["differences"]
    a, b = np.vectorize(lambda x: float(Fraction(x)))(response)
    c, V = eigh(-b[:, :D] / 2, -a[:, :D])
    s = np.sqrt(1 - c * c)
    W = np.sqrt(2 * s[:, None]) * V.T
    sigma = cal["scale"]
    ds = cal["scale_error"]
    p = r["p1"]

    def diagonal(values):
        cov = np.zeros((D, D))
        cov[m.TRI] = np.array(values) / r["unit"]
        cov[(m.TRI[1], m.TRI[0])] = cov[m.TRI]
        return np.diag(W @ cov @ W.T)

    # For independent banks supply the three upper triangles in time order.
    # The simulated expectations for the stay arm coincide at all three settings.
    earlier, centre, later = map(
        diagonal, r.get("three_products", [r["stay_products"]] * 3)
    )
    weights = np.sum(abs(W), axis=1)
    raw = ((1 - c * c / s**2) * centre + (earlier + later) / (2 * s**2)).sum() / 4
    eps = 1e-9
    delta = eps * np.sum(weights**2 * (abs(1 - c * c / s**2) + 1 / s**2)) / 4
    upper = (raw + delta) * (sigma + ds) - D * (1 - p - eps) / 2 + 1e-7
    if (
        not 0 <= upper < 0.0001
        or np.max(abs(np.array([earlier, centre, later]) * sigma - (1 - p))) > 1e-5
    ):
        raise ValueError("stay calibration")
    out = {}
    for n, pairs in r["signs"].items():
        a = np.array(pairs) / r["unit"]
        t, u = (a[:, :, 0] + 1j * a[:, :, 1]) @ W.T
        corr = (u + 1j * (c * u - t) / s) / 4
        uncertainty = np.linalg.norm(weights * (1 + (1 + c) / s)) * eps * 2 / 4
        lower = (
            (sigma - ds) * max(0, np.linalg.norm(corr) - uncertainty) ** 2
            - (p + eps) * upper
            - 1e-7
        )
        out[n] = float(np.floor(lower * 1e9) / 1e9)
    return dict(
        certificate=certify(response),
        manifest_sha256=data["manifest_sha256"],
        component_error=eps,
        stay_number_upper=float(np.ceil(upper * 1e9) / 1e9),
        lower=out,
        small_positive=sum(x[0] > 0 for x in reference["bounds"]["ordinary"].values()),
    )


def check_replay(saved, replay, cal, reference, result):
    """Check every array report and recompute the complete bound on both arrays."""
    wait = "262144"
    a, b = saved["signs"], replay["signs"]
    assert saved | {"signs": b} == replay
    assert a.keys() == b.keys() and a | {wait: b[wait]} == b
    # At this wait, raising the computed phase to a large power can change
    # the last reported digit. One division is 1/100 of the component budget.
    assert saved["unit"] == S
    for signs in (a[wait], b[wait]):
        assert np.shape(signs) == (2, D, 2)
    for x, y in zip(
        np.asarray(a[wait], dtype=object).flat,
        np.asarray(b[wait], dtype=object).flat,
        strict=True,
    ):
        assert type(x) is int and type(y) is int and abs(x - y) <= 1
    assert assess(saved, cal, reference) == result
    assert assess(replay, cal, reference) == result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    write = parser.parse_args().write
    r = simulate()
    cal = json.loads((HERE / "readings.json").read_text())
    reference = json.loads((HERE / "comparison.json").read_text())
    if write:
        result = assess(r, cal, reference)
        for name, doc in (("array", r), ("outside", result)):
            (HERE / (name + ".json")).write_text(json.dumps(doc, indent=2) + "\n")
    else:
        saved = json.loads((HERE / "array.json").read_text())
        result = json.loads((HERE / "outside.json").read_text())
        check_replay(saved, r, cal, reference, result)
