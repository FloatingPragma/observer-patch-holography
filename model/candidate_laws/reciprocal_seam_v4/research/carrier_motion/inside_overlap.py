"""Two centres match positive cuts using their own twelve terminal settings."""

import json
from math import log

import numpy as np

from . import flight, inside_sky, meeting_source, sky_pulses

LABELS = "ABCDEFG"
ANCHORS = [2, 1, 3, 5]  # only these at the first comparison fix the change of frame
# Independent choices of delay unit. The fit never receives their ratio.
UNITS = (1, 1.5)
ORIGINS = (2, 1)
SCALES = (2, 1.5, 1, 0.75, 0.5)


def record(bank):
    # Offset the same central delay by the signed readings on the path
    # to the sighting. These offsets stay fixed over the successive tests.
    slots = sky_pulses.steps(meeting_source.read(), bank)
    ports = flight.spectrum()
    response = np.einsum("aij,bji->ab", ports - ports.conj(), ports).real
    offset = (slots - slots[ORIGINS[bank]]) @ response / 2
    return UNITS[bank] * (np.array(SCALES)[:, None, None] + offset[None])


def fit(delays, pilot):
    # Tight-frame identity, 12 directions. Do not use array coordinates,
    # the other team's settings, horizon membership or the true station labels.
    m = delays.mean(axis=-1)
    signed = delays - m[..., None]
    basis = signed[0, pilot]
    gram = basis @ basis.T / 4
    u = np.linalg.cholesky(gram)
    x = signed @ basis.T @ np.linalg.inv(u.T) / 4
    back = np.linalg.solve(u, basis)
    assert abs(x @ back - signed).max() < 1e-12
    assert abs((back * back).sum(axis=0) - 1).max() < 1e-12
    # A positive cut is required for *every* allowed analyser. The twelve
    # settings suffice to infer its minimum only in the affine band.
    v = x / m[..., None]
    return m, x, v, np.linalg.norm(v, axis=-1) < 1 - 1e-10


def correspondence(m1, x1, m2, x2):
    ratio = m2[0] / m1[0]
    first = x1[1:] - x1[0]
    other = x2[1:] - x2[0]
    rotation = np.linalg.solve(first, other / ratio)
    assert abs(rotation @ rotation.T - np.eye(3)).max() < 1e-12
    return ratio, rotation, x2[0] / ratio - x1[0] @ rotation


def marks(left, right, ratio, rotation, offset):
    # Only the agreed gate settings at two stops are selected here.
    # They do not turn tag writes into units of modular flow. No mark
    # positions or velocities were used to determine the frame map.
    a, b = left[:2]
    c, d = right[:2]
    stops = [1, 2]
    m = a[stops, 0]
    n = c[stops, 0]
    assert abs(n - ratio * m).max() < 1e-12
    first, second = [
        inside_sky.local_kinematics(name, data)
        for name, data in zip(sky_pulses.TEAMS, (b[0], d[0]), strict=True)
    ]
    x, y = first / m[:, None], second / n[:, None]
    assert max(np.linalg.norm(v, axis=-1).max() for v in (x, y)) < 1
    prediction = x @ rotation + offset / m[:, None]
    assert abs(y - prediction).max() < 1e-12

    def drift(v):
        return (v[:, 1] - v[:, 0]) / 2

    missing = (1 / m[1] - 1 / m[0]) * offset / 2
    true = drift(y)
    naive = drift(x) @ rotation
    # A direct sighting of each mean is checked against its own withheld
    # pulse comparisons elsewhere. Here the test is the changing origin.
    return {
        "mean_settings": m.tolist(),
        "other_settings": n.tolist(),
        "C_locations": x.tolist(),
        "B_locations": y.tolist(),
        "C_per_write": drift(x).tolist(),
        "B_per_write": true.tolist(),
        "held_velocity_error": float(
            np.linalg.norm(true - naive - missing, axis=1).max()
        ),
        "fixed_origin_error": float(np.linalg.norm(true - naive, axis=1).max()),
    }


def run():
    r = inside_sky.read()
    observed = [record(i) for i in range(2)]
    left, right = [
        fit(z, p) for z, p in zip(observed, ([1, 3, 5], [5, 3, 2]), strict=True)
    ]
    m, x, v, a = left
    n, y, u, b = right
    common = a & b
    ratio, rotation, offset = correspondence(
        m[0, ANCHORS], x[0, ANCHORS], n[0, ANCHORS], y[0, ANCHORS]
    )
    check = common.copy()
    check[0, ANCHORS] = False
    predicted = v @ rotation + offset / m[..., None]
    wrong = v @ rotation + offset / m[0, 0]
    err = np.linalg.norm(u - predicted, axis=2)
    # Compare the readings only where both sets of positive cuts exist.
    assert abs(m[common] * ratio - n[common]).max() < 1e-12
    assert err[check].max() < 1e-12
    disagreement = np.linalg.norm(u - wrong, axis=2)

    # At a boundary a zero in some interpolated direction suffices to stop.
    def emit(mask):
        return [
            "".join(ch for ch, ok in zip(LABELS, row, strict=True) if ok)
            for row in mask
        ]

    calibration = inside_sky.tables(r, r["receivers"][0]["tapes"][-1]["trace"])
    x0, _ = inside_sky.infer(calibration[0], calibration[2])
    assert np.max(abs(x0[:7] @ x0[:7].T - v[2] @ v[2].T)) < 1e-9
    # In C's normalisation compare two fixed angular offsets at successively
    # shorter distances to the end cut. Validate on the common domain.
    changes = []
    for k in range(1, len(m)):
        names = np.flatnonzero(common[k - 1] & common[k])
        t = log(m[k - 1, 0] / m[k, 0])
        if len(names) < 2:
            continue
        i, j = names[:2]
        before = np.linalg.norm(v[k - 1, i] - v[k - 1, j])
        after = np.linalg.norm(v[k, i] - v[k, j])
        assert abs(log(after / before) - t) < 1e-12
        changes.append([LABELS[i] + LABELS[j], t, float(after / before)])
    return {
        "manifest_sha256": r["manifest_sha256"],
        "aperture": LABELS,
        "mean_delays": [m[:, 0].tolist(), n[:, 0].tolist()],
        "cut_delays": [z.round(14).tolist() for z in observed],
        "C": emit(a),
        "B": emit(b),
        "both": emit(common),
        "held": int(check.sum()),
        "ratio": float(ratio),
        "translation": offset.tolist(),
        "orthogonal": rotation.tolist(),
        "worst_held": float(err[check].max()),
        "fixed_translation_error": float(disagreement[check].max()),
        "growth": changes,
        "marks": marks(left, right, ratio, rotation, offset),
        "near_horizon_examples": [
            [
                LABELS[k],
                float(np.linalg.norm(u[2, k])),
                float(np.min(observed[1][2, k]) / n[2, k]),
            ]
            for k in (4, 6)
        ],
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
