"""Read only the saved observer bank and a separately reconstructed c2 chart."""

from hashlib import sha256
from itertools import product
import json

import mpmath as mp
import numpy as np

from .coverage import calibrate
from .design import AGES, HERE, HOLD, PAIRS, READ, UNIT, WAITS


def require(x, msg):
    if not x:
        raise ValueError(msg)


def geometry():
    C, areas, seams, rank = calibrate()
    # Independent chart and extended precision, with no source amplitudes or prices.
    with mp.workdps(45):
        X = mp.matrix(C.tolist())
        for j, a in enumerate(areas):
            X[:, j] /= mp.sqrt(mp.mpf(int(a.numerator)) / int(a.denominator))
        w, u = mp.eigsy(X.T * X)
        require(abs(w[0]) < 1e-40 and 0 < w[1] and w[26] < 9, "chart")
        phi = [mp.acos(1 - x / 18) for x in w[1:]]
        lines = X * u[:, 1:]
        weights = mp.matrix(
            [
                [lines[i, j] * lines[seams[-1], j] / w[j + 1] for j in range(26)]
                for i in seams[:3]
            ]
        )
        basis = []
        for n in AGES:
            basis.append(
                [1] + [mp.cos(n * t) for t in phi] + [mp.sin(n * t) for t in phi]
            )
        design = mp.matrix([basis[AGES.index(t)] for t in WAITS])
        inv = design**-1
        scale = np.array(weights.tolist(), dtype=float)
        basis = np.array(basis, dtype=float)
        lin = np.array(inv.tolist(), dtype=float)
    return np.array(phi, dtype=float), scale, basis, lin, rank


def normalized(data):
    require(
        data["manifest_sha256"]
        == "af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3",
        "release",
    )
    require(data["ages"] == AGES and data["unit"] == UNIT, "appointments")
    require(
        data["pairs"] == list(map(list, PAIRS)) and tuple(data["receiver"]) == READ,
        "contacts",
    )
    for field, path in (
        ("design_sha256", "DESIGN.md"),
        ("appointments_sha256", "design.py"),
    ):
        require(sha256((HERE / path).read_bytes()).hexdigest() == data[field], path)
    bits = np.array(list(product((0, 1), repeat=3)))
    require(np.array_equal(data["bits"], bits), "matched outcomes")
    rows = np.array(data["location"])
    require(rows.shape == (4, 7) and sorted(rows[:, 2]) == [0, 0, 3, 3], "strict")
    changes = [int(np.count_nonzero(rows[:, 3] != rows[:, k])) for k in (5, 6)]
    require(changes == [0, 4], "charge persistence or control")
    out = []
    require([b["q"] for b in data["banks"]] == [1, -3], "probe")
    for bank in data["banks"]:
        q = bank["q"]
        raw = np.array(bank["counts"])
        require(raw.shape == (len(AGES), 8, 3) and raw.dtype.kind == "i", "raw")
        # Equal probabilities of all eight classes. Other outcomes never filtered.
        diffs = np.einsum("abc,bs->asc", raw, 2 * bits - 1) / (4 * UNIT)
        out.append(diffs * np.array([1 / 3, 3 / q, 3 / q]))
    return np.stack(out, axis=1)


def peak(x):
    return float(np.max(np.abs(x)))


def evaluate(data):
    y = normalized(data)
    phi, s, D, inv, rank = geometry()
    static = -s.sum(axis=1)
    direct = 1 + 1j * np.tan(phi / 2)
    # axes: frequency, charge, source, instrument. No use of a measured E
    # to normalize either of the two prices.
    predicted = np.ones((27, 1, 3, 3), complex)
    predicted[0] = static[:, None]
    predicted[1:] *= s.T[:, None, :, None]
    predicted[1:, ..., :2] *= direct[:, None, None, None]
    Z = np.c_[D[:, 0], D[:, 1:27] + 1j * D[:, 27:]]

    def synth(coeff):
        return np.einsum("an,nqsc->aqsc", Z, coeff).real

    def at(shift):
        return [AGES.index(n + shift) for n in WAITS]

    def solve(obs):
        raw = np.einsum("na,aqsc->nqsc", inv, obs)
        return np.concatenate((raw[:1], raw[1:27] - 1j * raw[27:])) / predicted

    main = solve(y[at(0)])
    blur = solve((y[at(-1)] + y[at(1)]) / 2)
    blurred = np.r_[1, np.cos(phi)][:, None, None, None]
    held = [AGES.index(t) for t in HOLD]
    first = main[:, 0, 0, 1]
    forecast = synth(first[:, None, None, None] * predicted)
    abs_error = peak(main - 1)
    blur_error = peak(blur - blurred)
    check = peak(forecast[held] - y[held])
    all_error = peak(forecast - y)
    residual = peak(synth(predicted) - y)
    require(abs_error < 1e-5 and blur_error < 1e-5, "line gain")
    require(all_error < 1e-6 and check < 1e-6 and residual < 1e-10, "held or timing")
    require(peak(blur - 1) > 0.45, "blurred detector must be resolved")
    # Worst-case propagation of errors in any one signed price before averaging.
    gain_bound = (
        2 * np.linalg.norm(inv, ord=np.inf) * 3 * 2 * 1e-11 / np.min(np.abs(predicted))
    )
    require(gain_bound < 1e-5, "resolution")
    # Follow-up bound using only the original colour price, without
    # requiring an absolute intercept in the alternative gain model.
    low, high = 2 * (1 - np.cos(phi[[0, -1]]))
    fraction = (high - low) / (2 * (high + low))
    fi = first[[1, -1]].real
    endpoints = abs(s[0, [0, -1]])
    endpoint_error = 2 * np.linalg.norm(inv, ord=np.inf) * 6e-11 / endpoints + 1e-9
    strength = (abs(fi[1] - fi[0]) + sum(endpoint_error)) / fraction
    require(strength < 1.1e-6, "screening bound")
    record = dict(
        manifest_sha256=data["manifest_sha256"],
        exact_coverage=rank,
        addresses_changed_per_four=[0, 4],
        probe_charge_thirds=[1, -3],
        settings=len(AGES),
        hold=HOLD,
        counts_per_scalar=UNIT,
        smallest_abs_residue=round(float(np.min(np.abs(s))), 12),
        max_row_sum_inverse=round(float(np.linalg.norm(inv, ord=np.inf)), 9),
        max_gain_error_if_scalar_error_1e_11=round(gain_bound, 10),
        constant_max_gain_error=round(abs_error, 11),
        blur_max_gain_error=round(blur_error, 11),
        max_normalized_error_first_price_to_held=round(check, 12),
        max_normalized_error_first_price_to_all=round(all_error, 12),
        max_normalized_error_chart_to_all=round(residual, 13),
        positive_screening_followup=dict(
            squared_scale=[round(float(x), 12) for x in (low, high)],
            min_resolved_fraction=round(float(fraction), 11),
            abs_first_residues=[round(float(x), 12) for x in endpoints],
            gain_allowances=[round(float(x), 12) for x in endpoint_error],
            total_inside_band_below=1.1e-6,
        ),
        line_columns=[
            "radians_per_record",
            "min_abs_residue",
            "first_local_gain_real",
            "first_local_gain_imag",
            "max_complex_error_from_one",
            "blur_first_real",
            "blur_cos_prediction",
        ],
        lines=[],
    )
    for j, t in enumerate(phi, 1):
        record["lines"].append(
            [
                round(float(x), 11)
                for x in (
                    t,
                    np.min(np.abs(s[:, j - 1])),
                    first[j].real,
                    first[j].imag,
                    peak(main[j] - 1),
                    blur[j, 0, 0, 1].real,
                    np.cos(t),
                )
            ]
        )
    return record


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    raw = (HERE / "records.json").read_bytes()
    result = evaluate(json.loads(raw))
    result["records_sha256"] = sha256(raw).hexdigest()
    print(json.dumps(result, indent=2))
