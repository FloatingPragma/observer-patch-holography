"""Two calibrated polarimeters compare a booked single native seam and its local kick."""

import numpy as np
from model.candidate_laws.mamenas_visser import candidate
from .balance import (
    RADIUS,
    SHOTS,
    ROTOR,
    divide,
    impulse_law,
    interval,
    kick_probabilities,
)


def binary(p, rng):
    return int(rng.binomial(SHOTS, np.clip(p, 0, 1)))


def counts(probabilities, rng):
    p = np.maximum(0.0, probabilities)
    return rng.multinomial(SHOTS, p / p.sum()).tolist()


def differences(a, b, factor=1):
    return [factor * (a[0] - b[0]), factor * (a[1] - b[2]), factor * (a[2] - b[1])]


def rate(count):
    return interval(count / SHOTS, RADIUS)


def negative(source_sector, source, probe_sector, probe):
    if source_sector != probe_sector:
        return 0.5
    return float(np.clip((1 - abs(np.vdot(source, probe)) ** 2) / 2, 0, 0.5))


def twin_signs(edge, sector, vectors, plus, minus, rotations, rng):
    """Read the public SWAP sign and the blind receiver departure on each launch."""
    block = slice(3 * sector, 3 * sector + 3)
    turn = candidate.seam_kraus(edge, np.sqrt(2))[sector][block, block]
    refs = {}
    for label, probe in (("plus", plus), ("minus", minus)):
        departure = float(np.clip(1 - abs(np.vdot(probe, turn @ probe)) ** 2, 0, 1))
        cal = binary(departure, rng)
        refs[label] = (probe, departure, cal)
    records = {}
    for key, v in vectors.items():
        settings = {}
        for orientation, source_group in (
            ("aligned", [np.eye(3)]),
            ("scrambled", rotations),
        ):
            marks = {}
            visible = []
            bookings = []
            for name in ("plus", "minus"):
                probe, d, cal = refs[name]
                pb = np.mean(
                    [negative(sector, R @ v, sector, probe) for R in source_group]
                )
                h = counts([1 - pb, pb * (1 - d), pb * d], rng)
                marks[name] = h
                bookings.append(rate(sum(h[1:])))
                eff = rate(cal)
                visible.append(divide(rate(h[2]), eff) if eff[1] > 0 else None)
            settings[orientation] = {
                "joint_counts_bookplus_bookminus_same_bookminus_departed": marks,
                "signed_booking": differences(bookings[1], bookings[0], 2),
                "signed_endpoint": differences(visible[1], visible[0], 2)
                if all(visible)
                else None,
            }
        records[key] = settings
    return {
        "seam": list(edge),
        "full_turn_departures": {k: v[2] for k, v in refs.items()},
        "stocks": records,
    }


def material_signs(sector, v, rng):
    # Uniform draw of a real probe axis on each launch leaves I/3 at the test port.
    negative_counts = [
        binary(sum(negative(sector, v, test_sector, q) for q in np.eye(3)) / 3, rng)
        for test_sector in (0, 1)
    ]
    m = 0.5 + 3 * (negative_counts[0] - negative_counts[1]) / SHOTS
    return {
        "minus_by_probe_sector": negative_counts,
        "inferred_mark": interval(m, 6 * RADIUS),
    }


def joint_rest_phase(service, axis, v, enrollment, branch, rng):
    # A coherent arm converts the selected circular ray into its axial reference for the word.
    u = np.linalg.matrix_power(service, 64)
    z = np.conj(np.vdot(v, u @ v)) * np.vdot(axis, u @ axis)
    readings = {}
    for host in (0, 1):
        law = impulse_law([1], [host] * 3, "distributed")
        momentum = sum(w * kick_probabilities(0, k) for k, w in law.items())
        values = np.rint(np.fft.fftfreq(ROTOR) * ROTOR).astype(int)
        by_sign = {}
        means = []
        for base, moment in (("X", z.real), ("Y", z.imag)):
            signs = np.array([1 + moment, 1 - moment]) / 2
            joint = counts(np.outer(momentum, np.clip(signs, 0, 1)).ravel(), rng)
            joint = np.array(joint).reshape(ROTOR, 2)
            rows = [
                [int(k), int(sign), int(n)]
                for k, row in zip(values, joint, strict=True)
                for sign, n in zip((1, -1), row, strict=True)
                if n
            ]
            refused = int(rng.negative_binomial(SHOTS, min(enrollment, 1)))
            by_sign[base] = {"joint_momentum_phase": rows, "source_refusals": refused}
            means.append(2 * int(joint[:, 0].sum()) / SHOTS - 1)
        k = sum(value * n for value, _, n in rows) / SHOTS
        obs = complex(*means)
        delta = np.arcsin(2 * np.sqrt(2) * RADIUS / abs(obs))
        readings[str(host)] = {
            "banks": by_sign,
            "signed_host_line": interval(np.angle(obs), delta),
            "material_impulse_units": k / 3,
        }
    return {"polarization": branch, "hosts": readings}
