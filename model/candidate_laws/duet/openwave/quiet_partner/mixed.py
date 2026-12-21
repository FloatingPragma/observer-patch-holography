"""Predict a second terminal setting from the first and two single-contact controls."""

import json
from pathlib import Path
import sys

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.quantum.instrument import event
from model.candidate_laws.duet.receipts import same
from . import forecast, settle

OUT = Path(__file__).with_suffix(".json")
STRIDE = 12
TRAIN = 1 + STRIDE * np.arange(6)
TEST = (1, 2, 5, 9, 16, 30, 61)


def native():
    """Sum all intervening quiet histories in the original upper density coordinates."""
    h = forecast.hazards()
    sim = settle.opening(1, 10)[0]
    unit = np.eye(4)
    pole = np.array([0, 0, 0, 1.0])

    def action(j, bit):
        op = event(sim, (j, 15), bit)
        turn = law.pulse(sim.mesh.port[op.index], (2 * bit - 1) * np.pi / 6)
        return settle.cp(turn[3:, 3:].conj().T)

    read = np.stack([pole @ action(6, t) for t in (0, 1)])
    loss = {j: h["quiet"] * (unit - (action(j, 0) + action(j, 1)) / 2) for j in (5, 10)}

    def cell(a, b, n):
        x = a * loss[5] + b * loss[10]
        before = np.linalg.solve(unit + x / h["before"], pole)
        gap = np.linalg.inv(unit + x / h["question"])
        report = read @ np.linalg.matrix_power(gap, int(n)) @ before
        settle.check(report.imag, 0)
        return 2 * report.real - 1

    return cell


def invert(baseline, b1, b2, a1, train):
    """Read only supplied terminal contrasts. No matrix, turn angle or latent counts."""
    step = b2 / b1
    prior = b1 / (baseline * step)
    gap = 1 / step - 1
    initial = 1 / prior - 1

    # For the 5-only arm, resolve the component fixed by the averaged rotation.
    projection = (a1 - b1) / (1 - prior * step)
    azz = projection.mean() / baseline
    # The 10-only axis is perpendicular to the opening pole.
    h = np.array([train[i : i + 3] for i in range(3)])
    shifted = np.array([train[i + 1 : i + 4] for i in range(3)])
    eig = np.linalg.eigvals(np.linalg.solve(h, shifted))
    assert np.isreal(eig).all() and np.all((0 < eig) & (eig < 1))
    poles = np.sort(eig.real ** (1 / STRIDE))[::-1]
    lam = (1 / poles - 1) / gap
    delta = (lam[1] - lam[0]) / 2
    assert 0 < delta < 1
    np.testing.assert_allclose(lam, [1 - delta, 1 + delta, 2], atol=2e-8, rtol=0)
    byy = delta**2 / (1 - azz)
    assert 0 < byy < 1

    def response(n):
        return poles**n / (1 + lam * initial)

    # Resolve spectral weights from setting zero only. Recover the other
    # setting using the odd reflection of the two output directions.
    weights0 = np.linalg.solve(np.stack([response(n) for n in TRAIN[:3]]), train[:3])
    change = projection[1] - projection[0]
    moments = np.array([0, -change, (byy - 3) * change])
    diff = np.linalg.solve(np.stack([np.ones(3), lam, lam**2]), moments)
    weights = np.stack([weights0, weights0 + diff])
    assert np.min(weights) > 0
    np.testing.assert_allclose(weights.sum(axis=1), baseline, atol=1e-8, rtol=0)
    np.testing.assert_allclose(
        weights @ lam, 2 * baseline - projection, atol=1e-8, rtol=0
    )
    return dict(
        singular=np.linalg.svd(h, compute_uv=False).tolist(),
        poles=poles.tolist(),
        rates=lam.tolist(),
        overlap_sq=float(delta**2),
        y_fraction=float(byy),
        weights=weights.tolist(),
        prediction={str(n): ((1 + weights @ response(n)) / 2).tolist() for n in TEST},
    )


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    cell = native()
    calibration = dict(
        baseline=cell(0, 0, 1)[0],
        b1=cell(0, 1, 1)[0],
        b2=cell(0, 1, 2)[0],
        a1=cell(1, 0, 1),
        train=np.array([cell(1, 1, n)[0] for n in TRAIN]),
    )
    result = invert(**calibration)
    assert abs(result["overlap_sq"] - 1 / 5) < 1e-8
    held = {}
    for n in TEST:
        cells = np.array(
            [(cell(a, b, n) + 1) / 2 for a, b in ((0, 0), (1, 0), (0, 1), (1, 1))]
        )
        delta = cells[3] - cells[2] - cells[1] + cells[0]
        np.testing.assert_allclose(
            result["prediction"][str(n)], cells[3], atol=1e-8, rtol=0
        )
        if n == 9:
            assert delta[1] > 0.013
        held[str(n)] = dict(cells=cells.tolist(), interaction=delta.tolist())

    # Keep cross-platform eigensolver noise out of the replay file.
    def stable(x):
        if isinstance(x, dict):
            return {k: stable(v) for k, v in x.items()}
        if isinstance(x, list):
            return [stable(v) for v in x]
        return round(float(x), 7)

    return dict(
        ages=TRAIN.tolist(),
        calibration={k: v.tolist() for k, v in calibration.items()},
        recovered=stable(result),
        direct=held,
    )


def verify():
    report = collect()
    assert same(report, json.loads(OUT.read_text()))
    return report


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        data = collect()
        OUT.write_text(json.dumps(data, indent=2) + "\n")
    else:
        data = verify()
    print(data["recovered"])
    print(data["direct"]["9"])
