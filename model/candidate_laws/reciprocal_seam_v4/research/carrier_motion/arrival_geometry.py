"""Shared positions, velocities and independent colour-blind predictions.

Read only the three receiver tables and the registered visit order.
The reader has no access to randomized launch labels or pulse positions.
"""

import json
from fractions import Fraction as F
from math import exp

import numpy as np

from . import contrast_bounds as cb
from .filter_ranges import clock, positions
from .registration import HERE, digest

FILE = HERE / "arrival_source.json"
REF = ("a", "b", "c", "d")
BLIND = ("u", "v")
TAGS = REF + BLIND
COUNT = 2**22


def calibration(site=4, last=10):
    # Independent exact transfer of a single localized answer. Each
    # registered visit multiplies the denominator by 1+i. The sum of
    # the two incoming amplitudes is preserved on a paired contact.
    cols = np.eye(7, dtype=complex)[:, [site, site + 1]]
    out = []
    for n in range(last + 1):
        if n >= 3:
            a, b = cols.T
            c = a * b.conj()
            table = np.array(
                [(a * a.conj()).real, (b * b.conj()).real, c.real, c.imag]
            ).T
            assert np.array_equal(table, table.astype(int))
            assert np.array_equal(table.sum(axis=0), [2**n, 2**n, 0, 0])
            out.append(table.astype(int))
        after = (1 + 1j) * cols
        for p, q in (((4, 5), (0, 1)), ((3, 4), (5, 6)), ((2, 3),), ((1, 2),))[n % 4]:
            after[p], after[q] = cols[p] + 1j * cols[q], cols[q] + 1j * cols[p]
        cols = after
    return np.array(out)


def matrix(rows):
    # Three pairs of terminal pass counts. Every miss is retained.
    data = np.asarray(rows)
    assert np.all(data >= 0) and (data.sum(axis=-1) == COUNT).all()
    a, b, r, s, t, u = data[:, :, :2].reshape(len(rows), 6).T / COUNT
    z = ((r - s) + 1j * (t - u)) / 2
    k = np.empty((len(rows), 2, 2), complex)
    k[:, 0, 0], k[:, 1, 1], k[:, 0, 1], k[:, 1, 0] = a, b, z, z.conj()
    return k


def polar(p):
    # The reference answer for the pure F launch lies at (1,0) in
    # the DF phase convention and (0,1) for CG.
    z = p[..., 0] + 1j * p[..., 1]
    return z, abs(z) ** 2 + p[..., 2] ** 2


def point(z, w):
    h2 = w - abs(z) ** 2
    assert np.min(h2) > 0
    return np.stack((z.real, z.imag, np.sqrt(h2)), axis=-1)


def aperture(table, sites):
    a, b, r, s = table[:, sites].sum(axis=1).T
    assert min(a) > 0 and min(b) > 0 and np.min(r * r + s * s) > 0
    return -3j * (r + 1j * s) / b, a / b


def trajectory(initial, table):
    z, w = polar(initial)
    k, g = aperture(table, [3, 5])
    return point(z[..., None] * k, w[..., None] * g)


def align(x, y):
    # Use the four matched reference preparations alone, with the
    # reference ray as origin. No exposure ratio of a blind mark enters.
    z, w = polar(x)
    q, r = polar(y)
    k = (z * q.conj()).sum(axis=0) / (abs(q) ** 2).sum(axis=0)
    g = (w * r).sum(axis=0) / (r * r).sum(axis=0)
    return k, g


def change_chart(positions, k, g):
    z, w = polar(positions)
    return point(z * k, w * g)


def predict(initial, table):
    # W is twice the launch odds and the two signs below are the
    # independently readable interference contrasts in the E detector.
    z, w = polar(initial)
    d = 2 / (2 + w)
    u, v = 3 * z.imag * d, -3 * z.real * d
    a, b, r, s = (table[:, 4] / np.exp2(np.arange(3, 11))[:, None]).T
    return (
        (1 - d[..., None]) * a + d[..., None] * b + u[..., None] * r - v[..., None] * s
    )


def from_E(freq):
    p, q, r = freq[..., 0], freq[..., 1], freq[..., 2]
    d = 2 * q
    v = 4 * p - 1
    u = (5 + 3 * v - 64 * r) / 4
    return point((-v + 1j * u) / (3 * d), 2 * (1 - d) / d)


def at_E(rows):
    # E sees only occupied by the mark, or missed. Opening E's records
    # at writes 4,5 and 10 fixes its reconstruction at write three.
    return from_E(rows[:, [1, 2, 7]])


def presence_box(rows):
    one = cb.ONE

    def c(n):
        return cb.Bounds(F(n), F(n))

    p, q, r = [cb.ball(F(rows[k][0], COUNT)) for k in (1, 2, 7)]
    d = c(2) * q
    v = c(4) * p - one
    u = (c(5) + c(3) * v - c(64) * r) / c(4)
    x = (cb.ZERO - v) / (c(3) * d)
    y = u / (c(3) * d)
    h = (c(2) * (one - d) / d - x.square() - y.square()).root()
    return x, y, h


def colour_box(training, bank):
    x, y, h = cb.point(training, False)
    if bank == 1:
        x, y = y, cb.ZERO - x
    return (x - cb.ONE, y, h)


def fifth(box):
    x, y, h = box
    return cb.ONE / (cb.ONE + cb.ONE + x.square() + y.square() + h.square())


def interval_report(records):
    first = records["DF"]
    second = records["CG"]
    third = records["E"]
    boxes = [
        [colour_box(group[tag][0], bank) for tag in TAGS]
        for bank, group in enumerate((first, second))
    ] + [[presence_box(third[t]) for t in TAGS]]
    results = []
    for bank in boxes:
        results.append(
            {
                "reference_determinant": cb.det_box(bank[:4]).report(),
                "blind_heights": [p[2].report() for p in bank[4:]],
                "fifth_chance": [fifth(p).report() for p in bank[4:]],
            }
        )
    results[-1]["fifth_actual"] = [
        cb.ball(F(third[t][2][0], COUNT)).report() for t in BLIND
    ]
    return results


def max_error(a, b):
    return round(float(np.linalg.norm(a - b, axis=-1).max()), 9)


def run():
    data = json.loads(FILE.read_bytes())
    assert data["copies"] == COUNT and data["matched_writes"] == list(range(3, 11))
    assert data["receiver_calibration_sha256"] == digest(HERE / "colour_aperture.json")
    banks = data["observers"]
    transfer = calibration()
    # The initial reconstructions on the two sides use disjoint data.
    # Remove the origin of each filter frame, leaving its phase untouched.
    df = np.array([positions(matrix(banks["DF"][t])) for t in TAGS]) - [1, 0, 0]
    cg = np.array([positions(matrix(banks["CG"][t])) for t in TAGS]) - [0, 1, 0]
    k, g = align(df[:4], cg[:4])
    z, w = polar(cg[:, 0])
    cg_in_first = point(-1j * z, w)
    initial = [df[:, 0], cg_in_first]
    predictions = np.array([predict(x, transfer) for x in initial])
    # Use the common DF units for all times. Estimate the ratio from
    # the shared records at each write, then open the two withheld paths.
    found = change_chart(cg[4:], k, g)
    expected = trajectory(df[4:, 0], transfer)
    dt = clock()
    # E is used neither for aperture matching nor for predicting E.
    e = np.array([banks["E"][t] for t in TAGS])
    assert (e.sum(axis=2) == COUNT).all()
    measured = e[:, :, 0] / COUNT
    third = at_E(measured)
    independent = trajectory(third[4:], transfer)
    e_prediction = predict(third, transfer)
    held = [0, 3, 4, 5, 6]
    kt, gt = aperture(transfer, [3, 5])
    kc, gc = aperture(transfer, [2, 6])
    intervals = interval_report(banks)

    def speeds(positions):
        return np.diff(positions, axis=1) / dt

    return {
        "manifest_sha256": data["manifest_sha256"],
        "counts_sha256": digest(FILE),
        "time_calibration": round(dt, 10),
        "preparation_order": list(TAGS),
        "initial_measured": [p.round(9).tolist() for p in [*initial, third]],
        "DF_blind": df[4:].round(9).tolist(),
        "CG_transformed_blind": found.round(9).tolist(),
        "DF_velocities": speeds(df[4:]).round(9).tolist(),
        "coefficient_rows_E": transfer[:, 4].tolist(),
        "phase_and_magnitude": [
            [round(p.real, 9), round(p.imag, 9), round(q, 9)]
            for p, q in zip(k, g, strict=True)
        ],
        "chart_fit_errors": [
            round(float(max(abs(k + 1j * kt / kc))), 9),
            round(float(max(abs(g - gt / gc))), 9),
        ],
        "held_position_error": max_error(df[4:], found),
        "held_velocity_error": max_error(speeds(df[4:]), speeds(found)),
        "uncorrected_position_error": max_error(df[4:], change_chart(cg[4:], -1j, 1)),
        "trajectory_from_write_three": max_error(df[4:], expected),
        "blind_E_predictions": predictions[:, 4:].round(9).tolist(),
        "blind_E_observations": measured[4:].round(9).tolist(),
        "E_max_errors": [
            round(float(abs(row - measured).max()), 9) for row in predictions
        ],
        "blind_E_max_errors": [
            round(float(abs(row[4:] - measured[4:]).max()), 9) for row in predictions
        ],
        "E_reverse_position_error": max_error(third, df[:, 0]),
        "E_reverse_trajectory_error": max_error(independent, df[4:]),
        "E_held_max": round(
            float(abs(e_prediction[:, held] - measured[:, held]).max()), 9
        ),
        "boxes_DF_CG_E": intervals,
        "simultaneous_risk": 2
        * (2 * 2 * 3 + 1)
        * 6
        * 8
        * exp(-2 * COUNT * (float(cb.TOL) - 1e-9) ** 2),
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
