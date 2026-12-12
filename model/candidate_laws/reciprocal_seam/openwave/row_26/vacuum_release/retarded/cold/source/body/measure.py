"""All-stock recoil and current, including the twelve colour stocks."""

import argparse
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.clock_pair.shield import (
    drive as d,
)
from .operators import m, response

HERE = Path(__file__).resolve().parent
F = m.F
F12 = json.loads((m.HERE / "entropy.json").read_text())["blanks"][1][1]
masses = json.loads((HERE.parents[2] / "groups" / "scans.json").read_text())["groups"][
    "unit"
]["inertias"]
TOTAL = 4 * masses[0] + 12 * masses[1]
SHARE = (masses[0] - masses[1]) / TOTAL
GROUND = -(F**2) / m.S
DELTA = m.S - 1


def isolated():
    words, _ = m.price.component()
    numbers, y = response(words)
    h, _, _, _, labels = m.local()
    sector = np.eye(3)[labels] / np.sqrt(30)
    levels, v = np.linalg.eigh(sector.T @ h @ sector)
    weights = np.array([[1, F, F12], [F, 1, F], [F12, F, 1]])
    energy_curve = numbers[4] / (128 * 30) * weights
    lines = []
    for E, q in zip(levels, v.T, strict=True):
        psi = sector @ q
        kick = y[:, None, :] - y[None, :, :]
        mobility = np.einsum("i,j,ij,ijk,ijl->kl", psi, psi, -h, kick, kick)
        lines.append(
            dict(
                work=E,
                stock_mobility=mobility.tolist(),
                energy_mobility=q @ energy_curve @ q / E**2,
            )
        )
    return dict(raw=numbers.tolist(), lines=lines)


def drift(X, T, raw, ground=False):
    """Restoring the initial zero of the lower sum under the source contrast."""
    n = np.arange(T + 1)[:, None]
    times = T - n
    w = d.window(times * d.C / 64)
    base = np.zeros((len(X), 2), complex)
    slope = np.zeros_like(base)
    s = -m.S if ground else m.S
    # Mixed signs at the source agree on these three sharp charge probabilities.
    source = [
        (d.orders(0).sum(axis=0), (s - 1) / (2 * s)),
        (d.orders(0)[0] - d.orders(0)[1], (s + 1) / (4 * s)),
        (d.orders(1).sum(axis=0), (s + 1) / (4 * s)),
    ]
    for j in range(2):
        for q, weight in source:
            base[:, j] += weight * F * np.exp(2j * T * (q @ X @ d.orders(j)[1]))
        for i in range(2):
            h = d.orders(i) @ X @ d.orders(j).T
            alpha = 2 * times * h[:, 1, 0]
            beta = 2 * T * h[:, 0, 1]
            x, y = (
                16
                * raw[:, : T + 1, :, 0, 0].reshape(2, T + 1, -1, 3)[:, :, :, 1 + j - i]
            )
            z = -F * F * w * np.sin(y) * np.exp(1j * beta)
            slope[:, j] += (
                z * (np.sinh(x) * np.cos(alpha) - 1j * np.cosh(x) * np.sin(alpha))
            ).sum(axis=0)
    return base, slope


def stop(base, slope):
    z = base.sum(axis=1)
    phase = -np.angle(z)
    step = -(slope.sum(axis=1) / z).imag
    stopped = np.exp(1j * phase)[:, None] * (slope + 1j * step[:, None] * base)
    m.band.close(stopped.sum(axis=1).imag, 0)
    return phase, step, (stopped[:, 1] - stopped[:, 0]).real


def data():
    local = isolated()
    E, _, _, G = d.grids(1024)
    X = d.prices(E)[1]
    pos = (d.RADII[:, None] + [-1, 0, 1]).reshape(-1, 1) * d.U[1]
    gap, _, raw = d.propagate(G, pos, 392, single=True)
    m.band.close(gap, F)
    old = json.loads((d.HERE / "readings.json").read_text())["fine"]["runs"]
    rows = []
    for T in (334, 392):
        base, slope = drift(X, T, raw)
        signed = next(run for run in old if run["wait"] == T and not run["impulse"])
        m.band.close(slope.real, [[x["near"], x["far"]] for x in signed["rows"]])
        z = base.sum(axis=1)
        phase, step, inward = stop(base, slope)
        ground_base, gslope = drift(X, T, raw, True)
        m.band.close(slope, gslope)
        _, _, self_inward = stop(ground_base, gslope)
        for i, R in enumerate(d.RADII):
            lower = DELTA * GROUND * inward[i] / (4 * F**2)
            raw_inward = (slope[i, 1] - slope[i, 0]).real
            rows.append(
                dict(
                    wait=T,
                    R=int(R),
                    stopping_phase=phase[i],
                    stopping_derivative=step[i] * DELTA / F,
                    lower_current_fixed_phase=-GROUND
                    * DELTA
                    * (np.exp(1j * phase[i]) * slope[i].sum()).imag
                    / (4 * F**2),
                    both_low_inward=SHARE * GROUND**2 * self_inward[i] / (4 * F**2),
                    inertia_response=-GROUND * abs(z[i]) * SHARE**2 / (8 * F),
                    lower_sum_inward=lower,
                    colour_sum_inward=-lower,
                    equal_centroid_inward=0.0,
                    weighted_centroid_inward=SHARE * lower,
                    counterweight_inward=-SHARE * lower,
                    weighted_unstopped=SHARE * DELTA * GROUND * raw_inward / (4 * F**2),
                )
            )
    return dict(
        F=F,
        F12=F12,
        masses=masses,
        total=TOTAL,
        share=SHARE,
        low=GROUND,
        contrast=DELTA,
        local=local,
        rows=rows,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    values = data()
    if parser.parse_args().verify:
        d.check(values, json.loads((HERE / "readings.json").read_text()))
        print(
            "Verified all-stock and exchange work centroids, including both source waits."
        )
    else:
        print(json.dumps(values, indent=2, allow_nan=False))
