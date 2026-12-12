"""A small periodic calibration, with the inference separated from the source model."""

import argparse
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.dual import (
    survey,
)

HERE = Path(__file__).resolve().parent
SIDE = 12
SIZE = SIDE**2
DEPTHS = [1, 2, 3, 4, 5, 8, 16, 32, 64, 128, 256, 512]


def wiring():
    xy = np.mgrid[:SIDE, :SIDE].reshape(2, -1).T
    links = (xy[:, None, :] + survey.mesh.U) % SIDE @ [SIDE, 1]
    return xy, links


def bond(k):
    d = np.zeros(SIZE)
    d[k * SIDE], d[(k + 1) * SIDE] = 1, -1
    return d


def readings(lags=(1, 9)):
    """Generate actual magnetic second moments of both source exit mixtures."""
    _, links = wiring()
    L = 6 * np.eye(SIZE)
    L[np.arange(SIZE)[:, None], links] = -1
    w, U = np.linalg.eigh(L)
    assert abs(w[0]) < 1e-12 and w[1] > 0.5
    w, U = w[1:], U[:, 1:]
    omega = np.sqrt(w * (1 - w / 36))
    theta = 2 * np.arcsin(np.sqrt(w) / 6)
    d = (bond(0) @ U) / np.sqrt(36 * w * omega)
    amplitude = survey.CHARGE * d
    gap = np.exp(-(amplitude @ amplitude) / 2)
    ports = U * np.sqrt(w / (36 * omega))
    dark = ports @ ports.T
    rows = []
    for t in lags:
        z = -1j * ports @ (amplitude * np.exp(-1j * t * theta))
        V = dark + 2 * np.outer(z.real, z.real)
        contrast = gap * np.outer(z, z).imag
        high = V + contrast
        low = V - contrast
        assert np.linalg.eigvalsh(high).min() > -1e-14
        assert np.linalg.eigvalsh(low).min() > -1e-14
        # Keep the two independent columns of the observed difference.
        # Check every unsaved entry before using this compression.
        change = high - low
        pivots = [0, SIZE - SIDE]
        columns = change[:, pivots]
        restored = columns @ np.linalg.inv(columns[pivots]) @ columns.T
        np.testing.assert_allclose(restored, change, atol=1e-15, rtol=0)
        rows.append(dict(lag=t, pivots=pivots, columns=np.round(columns, 16).tolist()))
    return dict(gap=gap, dark=np.round(dark[0], 16).tolist(), rows=rows)


def infer(data):
    """Use wiring, source work and real measured flux correlations only."""
    xy, links = wiring()
    idx = ((xy[:, None, :] - xy[None, :, :]) % SIDE) @ [SIDE, 1]
    blank = np.array(data["dark"])[idx]
    d = bond(4)
    out = []
    for row in data["rows"]:
        columns = np.array(row["columns"])
        change = columns @ np.linalg.inv(columns[row["pivots"]]) @ columns.T
        actual = []
        p = np.zeros(SIZE)
        for step in range(1, max(DEPTHS) + 1):
            p += (d - 6 * p + p[links].sum(axis=1)) / 9
            if step in DEPTHS:
                actual.append((p @ change @ p) / (data["gap"] * (p @ blank @ p)))
        out.append(
            dict(lag=row["lag"], local=d @ change @ d, steps=DEPTHS, ratios=actual)
        )
    return out


def measure():
    data = readings()
    return dict(counters=data, derived=infer(data))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    if args.verify:
        result = measure()
        expected = json.loads((HERE / "records.json").read_text())
        survey.ruler.check(result, expected)
        print("Verified the finite magnetic counters and neighbour reconstruction.")
    else:
        print(json.dumps(measure(), indent=2, allow_nan=False))
