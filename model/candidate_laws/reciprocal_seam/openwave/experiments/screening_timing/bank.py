"""Finite drives and terminal work. No spatial response predictions enter here."""

from hashlib import sha256
import json
import math
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...row_23.spatial_screening import measure, probe

HERE = Path(__file__).resolve().parent
BASE = measure.HERE
MANIFEST = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
ARMS = [1, 2, 4, 5, 6, 7, 9, 10]
DOSES = (2000, 4000)
SCALE = 10**12
HAND = 10**20


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def reference(rows, divisor):
    """Single-contact action clock with a different initial preparation."""
    diff = [price[0] for b, n, _, price in rows if b == 0 and n in (0, 1)]
    assert diff == [0, 9]

    def read(diag):
        h = np.array([[0, -0.5], [-0.5, diag]])
        return [round(abs(expm(-1j * t * h)[1, 0]) ** 2 * SCALE) for t in range(1, 4)]

    return dict(
        squared_difference=diff[1], neutral=read(0), lower=read(diff[1] / divisor)
    )


def pulses(dose):
    times = (np.arange(511, -1, -1) + 0.5) / 8
    return [
        round(HAND * math.sin(math.exp(-0.2 * u) / (16 * dose)) ** 2) for u in times
    ]


def drive(rows, readings, b, cut, divisor, hands):
    """Simultaneously evolve eight reversible writes, a blank and a parked copy."""
    selected = [r for r in rows if r[0] == b and abs(r[1]) <= cut]
    charges = np.array([r[3] for r in selected], dtype=float).T / divisor
    n = np.array([r[1] for r in selected])
    np.testing.assert_array_equal(n, np.arange(-cut, cut + 1))
    # Excursion and blank costs are relative to winding zero, a common
    # phase within each copy. Every branch retains the complete hopping sum.
    diag = charges[0] + np.concatenate([charges[1:], np.zeros_like(charges[:1])])
    hop = np.diag(np.full(2 * cut, -0.5), 1)
    energies, basis = np.linalg.eigh(np.array([np.diag(x) + hop + hop.T for x in diag]))
    basis = basis.astype(complex)
    ground = basis[-1, :, 0]
    rates = energies - energies[-1, 0]
    # The meter table contains the physical work multiplied by 18.
    prices = np.array(
        [
            [np.array(readings[k % 10, j]) - 2 * (3 * (k // 10) - b) for k in n]
            for j in [0, *ARMS]
        ]
    )

    def evolve(vectors, values, dt, waves):
        local = vectors.swapaxes(-2, -1) @ waves
        return vectors @ (local * np.exp(-1j * dt * values)[..., None])

    def record(work):
        return np.rint(SCALE * work).astype(np.int64).tolist()

    results = []
    for dose in DOSES:
        waves = np.broadcast_to(ground[None, :, None], (*rates.shape, 1)).copy()
        for bright in hands[str(dose)]:
            dt = 2 * math.asin(math.sqrt(bright / HAND))
            half = (1 / 8 - dt) / 2
            waves = evolve(basis[-1], rates[-1], half, waves)
            waves = evolve(basis, rates, dt, waves)
            waves = evolve(basis[-1], rates[-1], half, waves)
        p = abs(waves[:, :, 0]) ** 2
        np.testing.assert_allclose(p.sum(1), 1, atol=1e-10, rtol=0)
        p /= p.sum(1)[:, None]
        parked = abs(ground) ** 2
        parked /= parked.sum()
        np.testing.assert_allclose(p[-1], parked, atol=1e-10, rtol=0)
        # An independent final lottery, with the same measurement on either result.
        meter = (1 - 1 / dose) * prices[0] + prices[1:] / dose
        results.append(
            dict(
                divisor=divisor,
                turn=b,
                cut=cut,
                dose=dose,
                blank=record(p[-1] @ prices[0]),
                driven=record(np.einsum("an,ank->ak", p[:-1], meter)),
                parked_blank=record(parked @ prices[0]),
                parked=record(parked @ meter),
            )
        )
    return results


def acquire():
    campaign = HERE.parents[2] / "runs/level202-r7904/manifest.json"
    data = measure.read(measure.gates(None, False))
    assert digest(campaign) == data["manifest_sha256"] == MANIFEST
    assert data["arms"] == ARMS and data["release"] == "20261203-electric-seams-v1"
    rows = data.pop("bias_n_word_relative_prices_x18")
    data.pop("ground_beat")
    data.pop("biased_beat")
    readings = {(r, j): m for r, j, *m in probe.readings(rows)}
    assert len(readings) == 90
    clocks = {str(d): pulses(d) for d in DOSES}
    hands, trials = {}, []
    for divisor in (18, 36):
        hands[str(divisor)] = reference(rows, divisor)
        for b in (-1, 0, 1):
            for cut in (24, 32):
                trials.extend(drive(rows, readings, b, cut, divisor, clocks))
    return dict(
        inputs=data,
        contacts=measure.RING,
        work_scale_x18=SCALE,
        reference_scale=SCALE,
        duty_scale=HAND,
        reference=hands,
        duty=clocks,
        trials=trials,
    )


def verify(saved):
    fresh = acquire()
    for a, b in zip(saved.pop("trials"), fresh.pop("trials"), strict=True):
        for k in ("blank", "driven", "parked_blank", "parked"):
            np.testing.assert_allclose(a.pop(k), b.pop(k), rtol=0, atol=20)
        assert a == b
    assert saved == fresh


if __name__ == "__main__":
    import argparse

    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    path = HERE / "records.json"
    if parser.parse_args().write:
        data = acquire()
        with path.open("x") as out:
            out.write(json.dumps(data, separators=(",", ":")) + "\n")
    else:
        verify(json.loads(path.read_bytes()))
        print("Enrolments, calibration and 24 pulse histories reproduced.")
