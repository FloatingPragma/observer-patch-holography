"""Read a common modular interval from the two ends of the strict release."""

import json
from itertools import pairwise
from math import acos, acosh, asin, cosh, log, pi, sqrt

import numpy as np
from scipy.linalg import polar, schur, toeplitz
from scipy.signal.windows import chebwin

from .registration import HERE, digest

INPUT = HERE / "birth_beat_signs.json"
DIM = 20
ERR = 2e-14
TOL = 3.5e-7
DB = 160


def moments(cal, digits):
    p = np.array(cal["bare"]) / digits
    z = np.exp(-1j * (cal["offset"] + np.arange(4) * pi / 2))
    cross = (np.array(cal["turns"]) / digits) @ z / 4
    # The quarter scan measures m_1 m_j conj(m_{j+1}-m_1 m_j).
    triple = cross + p[1] * p[1:-1]
    if abs(triple).min() < 1e-5 or p.min() < 0.0001:
        raise ValueError("Clock return")
    angle = np.r_[0.0, 0.0, -np.cumsum(np.angle(triple))]
    m = np.sqrt(p) * np.exp(1j * angle)
    # Magnitudes are separately measured. Only angular errors accumulate.
    e = ERR * (1 + p[1] + p[1:-1] + ERR)
    mod = np.sqrt(p[1] * p[1:-1] * p[2:])
    if abs(abs(triple) - mod).max() > 1e-11:
        raise ValueError("Phase scan")
    turns = np.r_[0.0, 0.0, np.cumsum(np.arcsin(e / abs(triple)))]
    bounds = np.sqrt(p) * turns + ERR / (np.sqrt(p) + np.sqrt(p - ERR))
    return m, bounds


def weighted_spectrum(cal, digits):
    m, e = moments(cal, digits)
    n = len(m) - 1
    H = toeplitz(m[:n].conj(), m[:n])
    K = toeplitz(np.r_[m[1], m[: n - 1].conj()], m[1:])
    h = np.linalg.norm(toeplitz(e[:n]))
    k = np.linalg.norm(toeplitz(np.r_[e[1], e[: n - 1]], e[1:]))
    eig, Q = np.linalg.eigh(H)
    gap = eig[-DIM]
    if gap <= h or np.max(abs(eig[:-DIM])) > h + 1e-11:
        raise ValueError("Return rank")
    X = Q[:, -DIM:] / np.sqrt(eig[-DIM:])
    R = X.conj().T @ K @ X
    U, _ = polar(R)
    T, _ = schur(U, output="complex")
    z = np.diag(T)
    # In the chosen whitened basis, the exact shift is unitary after
    # restoring the true Gram. The rank bound uses the two distinct sites.
    gram = h / gap
    delta = (k / gap + gram * np.linalg.norm(R, 2)) / (1 - gram)
    delta += np.linalg.norm(U - R, 2) + 2e-10
    dz = 2 * asin(delta / 2)
    dist = np.min(abs(z[:, None] - z + 4 * np.eye(DIM)))
    if dist <= 2 * delta:
        raise ValueError("Frequency collision")
    f = z[None, :] ** np.arange(n + 1)[:, None]
    inv = np.linalg.pinv(f)
    w = (inv @ m).real
    err = abs(inv) @ (e + np.arange(n + 1) * dz) + 2e-10
    order = np.argsort(-w)
    w, z, err = w[order], z[order], err[order]
    if w[0] - err[0] <= w[1] + err[1] or w[1] - err[1] <= max(w[2:] + err[2:]):
        raise ValueError("Unresolved largest weights")
    a = log((w[0] - err[0]) / (w[1] + err[1]))
    b = log((w[0] + err[0]) / (w[1] - err[1]))
    beat = np.angle(z[1] / z[0])
    if beat < 0:
        z = z.conj()
        beat = -beat
    frequencies = np.angle(z[:, None] / z)
    away = abs(np.angle(np.exp(1j * (frequencies - beat))))
    away[1, 0] = 10
    # Would the same modular duration generate one cycle on a third line?
    if w[2] - err[2] <= max(w[3:] + err[3:]) or min(w - err) <= 0:
        raise ValueError("Unresolved spectrum")
    third_lo = log((w[0] - err[0]) / (w[2] + err[2])) * (beat - 2 * dz) / b
    third_hi = log((w[0] + err[0]) / (w[2] - err[2])) * (beat + 2 * dz) / a
    actual = float(frequencies[2, 0])
    third_lo = float(third_lo)
    third_hi = float(third_hi)
    return {
        "third_prediction": [third_lo, third_hi],
        "third_angle": [actual - 2 * dz, actual + 2 * dz],
        "rank": DIM,
        "gram_floor": float(gap - h),
        "home_phase_radius": float(dz),
        "minimum_spacing": float(dist),
        "lines": np.angle(z).tolist(),
        "weights": w.tolist(),
        "weight_radii": err.tolist(),
        "modular_gap": [a, b],
        "beat": float(beat),
        "separation_from_filter": float(away.min() - 2 * dz),
        "period_in_modular_units": [
            float((beat - 2 * dz) / b),
            float((beat + 2 * dz) / a),
        ],
    }


def read(panel, raw):
    clock = weighted_spectrum(panel["calibration"], raw["digits"])
    records = {int(q["tag"]): q["colour"] for q in panel["records"]}
    if len(records) != len(panel["records"]):
        raise ValueError("Duplicate stop")
    n = len(next(iter(records.values())))
    alpha = 10 ** (DB / 20)
    width = 2 * acos(1 / cosh(acosh(alpha) / (n - 1)))
    if width >= clock["separation_from_filter"]:
        raise ValueError("Unresolved side band")
    coeff = chebwin(n, DB)
    coeff = coeff / coeff.sum()
    assert coeff.min() > 0
    p = coeff * np.exp(-1j * np.arange(n) * clock["beat"])
    radius = TOL + sqrt(DIM) / alpha + 1e-10

    def mark(counts):
        y = p @ (np.array(counts) / raw["shots"])
        if abs(y) < 0.001:
            raise ValueError("No clock")
        return y, asin(radius / abs(y))

    home = raw["reference_tag"]
    ref, er = mark(records[home])
    a, b = clock["modular_gap"]

    def stamp(counts):
        y, e = mark(counts)
        phi = float(np.angle(y / ref))
        if phi < -(er + e) or phi + er + e >= pi:
            raise ValueError("First clock branch")
        return {
            "angle": phi,
            "angle_error": e + er,
            "gain": float(abs(y)),
            "time": [max(0.0, (phi - er - e) / b), (phi + er + e) / a],
        }

    stamps = {k: stamp(z) for k, z in records.items()}
    stamps[home]["time"] = [0.0, 0.0]
    order = sorted(stamps, key=lambda k: stamps[k]["angle"])
    intervals = []
    for i, j in pairwise(order):
        q, r = stamps[i], stamps[j]
        d = r["angle"] - q["angle"]
        e = q["angle_error"] + r["angle_error"]
        if d <= e:
            raise ValueError("Clock overlap")
        intervals.append([(d - e) / b, (d + e) / a])
    return {
        "home": panel["home"],
        "calibration": clock,
        "half_width": width,
        "order": order,
        "stamps": {str(k): stamps[k] for k in order},
        "intervals": intervals,
        "later_copy": stamp(panel["later_copy"]),
    }


def make():
    raw = json.loads(INPUT.read_bytes())
    assert raw["pair_sha256"] == digest(HERE / "free_pair.json")
    assert raw["opening_sha256"] == digest(HERE / "opening.json")
    left, right = [read(p, raw) for p in raw["panels"]]
    if left["order"] != right["order"]:
        raise ValueError("Order")
    bands = []
    counts = []
    for x, y in zip(left["intervals"], right["intervals"], strict=True):
        band = [max(x[0], y[0]), min(x[1], y[1])]
        if band[0] > band[1]:
            raise ValueError("Inconsistent beats")
        bands.append(band)
        a, b = left["calibration"]["period_in_modular_units"]
        hits = [i for i in range(1, 20) if i * b >= band[0] and i * a <= band[1]]
        if len(hits) != 1:
            raise ValueError("Clock count")
        counts.append(hits[0])
    tag = str(raw["delayed_tag"])
    exclusion = right["later_copy"]["time"][0] - left["stamps"][tag]["time"][1]
    if exclusion <= 0:
        raise ValueError("Undetected delay")
    return {
        "manifest_sha256": raw["manifest_sha256"],
        "input_sha256": digest(INPUT),
        "scope": "One clock on the coherence of the two largest return lines. The reference uses the cycle-dephased launch on that corner. Labels need the first half-turn convention.",
        "panels": [left, right],
        "overlap": bands,
        "increments": counts,
        "delayed_separation": exclusion,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
