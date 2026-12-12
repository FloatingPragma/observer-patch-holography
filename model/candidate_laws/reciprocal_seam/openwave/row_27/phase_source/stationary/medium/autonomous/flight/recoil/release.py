"""Find the independent clock and centre readings of two passive wave trains."""

import argparse
import json
from pathlib import Path
import numpy as np

from ... import response as r

HERE = Path(__file__).parent
C = r.g.C
SIX = np.column_stack(
    (np.cos(np.arange(6) * np.pi / 3), np.sin(np.arange(6) * np.pi / 3))
)


def susceptibility(temp):
    h, _, _, _, sectors = r.measure.local()
    gaps, dip, _, change = r.stationary(h, sectors - 1, temp)
    return r.dispersion(gaps, dip, change, 0.0)[0]


def tensor(point):
    # Reconstruct using the six measured orientations before taking gradients.
    R = np.linalg.norm(point)
    proj = SIX @ (point / R)
    return ((SIX.T * (8 * proj**2)) @ SIX) / (6 * R)


def read(n):
    loc = np.array([1.0, 0.0])
    h = tensor(loc)
    move = 1.0e-5
    dh = np.stack(
        [
            (tensor(loc + v * move) - tensor(loc - v * move)) / (2 * move)
            for v in np.eye(2)
        ]
    )
    # x component of the momentum gradient and the time variation of
    # the direction of energy flow. Positive sign denotes an inward start.
    p = n @ dh[0] @ n
    correction = 2 * n @ dh[:, 0, :] @ n
    inward = correction - p
    rate = n @ h @ n
    spatial = h[0, 0] - rate
    return dict(
        slowing=rate,
        inward=inward,
        ruler=spatial,
        normal_stress_half=rate - spatial,
        drift_minus_free=inward - rate,
    )


def run():
    source = json.loads((r.HERE / "readings.json").read_text())
    work = source["source"]["work"]
    # Blank field and normalization. No change of detector signal is an input.
    strength = r.old.H * 4**6 * np.pi * r.g.K**2 / (64 * C * r.old.KAPPA * r.old.GAMMA)
    temperatures = (0, 0.1, 1.0)
    per_work = {str(t): strength * susceptibility(t) for t in temperatures}
    A = work * per_work["0"]
    np.testing.assert_allclose(
        A, source["spectrum"]["lines"][0]["coefficient"][0], rtol=1e-11
    )
    cases = [read(np.array([np.cos(x), np.sin(x)])) for x in np.arange(4) * np.pi / 6]
    pool = [read(n) for n in SIX]
    average = {k: float(np.mean([v[k] for v in pool])) for k in pool[0]}
    return dict(
        source_work=work,
        per_work=per_work,
        material_amplitude=A,
        optical=[3 * A, A],
        angles=cases,
        average=average,
        implied_volume=average["ruler"] * A,
        implied_lapse=average["slowing"] * A,
        optical_vacuum=1.5 * A,
        apparent_strength=C**2 * per_work["0"] * average["inward"],
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--verify", action="store_true")
    opts = cli.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions required")
    result = run()

    def check(u, v):
        if isinstance(u, dict):
            assert u.keys() == v.keys()
            for k in u:
                check(u[k], v[k])
        elif isinstance(u, list):
            for i, j in zip(u, v, strict=True):
                check(i, j)
        else:
            np.testing.assert_allclose(u, v, atol=2e-9, rtol=2e-9)

    if opts.verify:
        check(result, json.loads((HERE / "readings.json").read_text()))
        print(
            "Verified the source, three material preparations and packet comparisons."
        )
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
