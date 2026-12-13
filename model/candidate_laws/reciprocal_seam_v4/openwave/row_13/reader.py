"""A single local charge measurement setting predicts a later separation."""

from itertools import combinations
from pathlib import Path
from hashlib import sha256
import json

import numpy as np

from . import escape as e

PREC = 10**10
SCALE = 10**6
PAIRS = tuple(combinations(range(12), 2))
SELECT = (0, 2, 5, 6, 7, 8, 10, 11)


def probes():
    basis = np.eye(6)
    return np.stack(
        [
            *basis,
            *(
                (basis[i] + z * basis[j]) / np.sqrt(2)
                for i, j in combinations(range(6), 2)
                for z in (1, 1j)
            ),
        ]
    )


def measure(operators):
    b = probes()
    return np.einsum("ni,aij,nj->an", b.conj(), operators, b).real


def charges(w, v):
    i, j = np.where(w == 5)[1].reshape(-1, 2).T
    labels = np.zeros(144, int)
    labels[[12 * a + b for a, b in PAIRS]] = np.arange(66)
    effects = np.zeros((66, 6, 6), complex)
    np.add.at(effects, labels[12 * i + j], np.einsum("nai,naj->nij", v.conj(), v))
    np.testing.assert_allclose(effects.sum(0), np.eye(6), atol=2e-13, rtol=0)
    return effects


def merge(aperture):
    labels = [(), *((i,) for i in aperture), *combinations(aperture, 2)]
    indices = [labels.index(tuple(i for i in p if i in aperture)) for p in PAIRS]
    return np.eye(len(labels), dtype=np.int64)[:, indices]


def rank_check(bank, cap, eps_den):
    """Prove injectivity even after errors of 1/eps_den per scalar."""
    # Matrix in units 1/PREC. Use SVD only to propose a rational left inverse.
    n = bank.shape[1]
    proposed = np.linalg.pinv(bank / PREC)
    rounded = np.rint(proposed * SCALE).astype(np.int64).astype(object)
    if np.max(np.sum(np.abs(rounded), axis=1)) > cap * SCALE:
        raise ValueError("Inverse too sensitive")
    residual = rounded @ bank.astype(object) - (PREC * SCALE) * np.eye(n, dtype=object)
    worst = max(abs(residual).sum(axis=1))
    if worst * 1000 >= PREC * SCALE or 1000 * cap * n >= 999 * eps_den:
        raise ValueError("Cannot certify independence")
    return proposed


def verify_all(raw):
    if (
        raw.shape != (66, 36)
        or raw.dtype != np.int64
        or min(raw.ravel()) < 0
        or max(raw.ravel()) > PREC
    ):
        raise ValueError("Expected 66 rows and 36 launch frequencies")
    for subset in combinations(range(12), 8):
        rank_check(merge(subset) @ raw, 1500000, 10**8)


def read(mounted=False):
    prior = Path(e.__file__).with_suffix(".json").read_bytes()
    record = json.loads(prior)
    assert e.m.source(mounted)[0]["manifest_sha256"] == record["manifest"]
    chart = e.m.route(12, mounted)
    assert all(record[k] == v for k, v in chart.items())
    _, w, v, *_ = next(e.stops(mounted, "release", (12,)))
    effects = charges(w, v)
    raw = np.rint(measure(effects) * PREC).astype(np.int64)
    verify_all(raw)
    bank = merge(SELECT) @ raw
    inverse = rank_check(bank, 11100, 10**6)
    # Calibrate a signed linear estimate of the later fragment rate.
    target = record["release"][-1]
    assert target["count"] == 20
    f = np.array(target["trillionths"])
    weights = np.rint((f / 10**12 @ inverse) * PREC).astype(np.int64)
    assert sum(abs(weights)) < 51 * PREC // 100
    residual = weights.astype(object) @ bank.astype(object) - f.astype(object) * (
        PREC**2 // 10**12
    )
    assert max(abs(residual)) * 10**10 < PREC**2

    cases = []
    # Two orthogonal superpositions and the incoherent reference.
    for sign in (1, -1):
        x = np.array([0, 1, -1, 0, sign, -sign]) / 2
        y = merge(SELECT) @ np.einsum("i,aij,j->a", x, effects, x).real
        p = float(np.linalg.norm(e.decode(target["fragment_block"]) @ x) ** 2)
        pred = float(weights @ y / PREC)
        assert abs(p - pred) < 2e-9
        cases.append(dict(sign=sign, reports=y.tolist(), later=p, inferred=pred))
    assert cases[0]["later"] - cases[1]["later"] > 30e-6
    return dict(
        manifest=record["manifest"],
        input_sha256=sha256(prior).hexdigest(),
        **chart,
        calibration_count=12,
        prediction_count=20,
        frequencies_times_1e10=raw.tolist(),
        tested_apertures=495,
        selected=list(SELECT),
        weights_times_1e10=weights.tolist(),
        cases=cases,
        marked_mean=sum(c["later"] for c in cases) / 2,
    )


if __name__ == "__main__":
    e.cli(read, __file__)
