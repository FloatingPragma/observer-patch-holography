"""Check the small-momentum obstruction on two native retained calendars."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate
from ...row_30.retained_cycle.__main__ import cycle, schedule

HERE = Path(__file__).resolve().parent
COUNTS = HERE.parents[1] / "row_30" / "retained_cycle" / "records.json"
TWISTS = (0.25, 0.125, 0.0625, 0.03125)


def exact_derivative(size, word, wrap):
    """Return T(0) and the rational imaginary coefficient of T'(0)."""
    value = [[Fraction(a == b) for b in range(size)] for a in range(size)]
    derivative = [[Fraction(0) for _ in range(size)] for _ in range(size)]
    for a, b in word:
        # P_ab(φ) has off-diagonal entries exp(±iφ)/2 on the wrap seam.
        sign = 1 if (a, b) == wrap else -1 if (b, a) == wrap else 0
        next_a, next_b = [], []
        for x, y, dx, dy in zip(
            value[a], value[b], derivative[a], derivative[b], strict=True
        ):
            next_a.append((dx + dy + sign * y) / 2)
            next_b.append((dx + dy - sign * x) / 2)
        new_value = [(x + y) / 2 for x, y in zip(value[a], value[b], strict=True)]
        value[a], value[b] = new_value.copy(), new_value
        derivative[a], derivative[b] = next_a, next_b
    assert all(sum(row) == 1 for row in value)
    assert all(sum(column) == 1 for column in zip(*value, strict=True))
    return value, derivative


def transfer(size, word, wrap, twist):
    value = np.eye(size, dtype=complex)
    for a, b in word:
        phase = (
            np.exp(1j * twist)
            if (a, b) == wrap
            else (np.exp(-1j * twist) if (b, a) == wrap else 1)
        )
        value[a], value[b] = (
            (value[a] + phase * value[b]) / 2,
            (phase.conjugate() * value[a] + value[b]) / 2,
        )
    return value


def calendar(path, word, alternating):
    size = len(path)
    wrap = (size - 1, 0)
    assert frozenset(wrap) in set(map(frozenset, word))
    edges = {frozenset(e) for e in candidate.LABELLING}
    assert all(frozenset((path[a], path[b])) in edges for a, b in word)
    value, derivative = exact_derivative(size, word, wrap)
    first = sum(sum(row) for row in derivative) / size
    assert first == 0
    value = np.array(value, dtype=float)
    derivative = np.array(derivative, dtype=float) * 1j
    np.testing.assert_allclose(transfer(size, word, wrap, 0), value, atol=1e-14)
    h = 1e-5
    difference = (transfer(size, word, wrap, h) - transfer(size, word, wrap, -h)) / (
        2 * h
    )
    np.testing.assert_allclose(difference, derivative, atol=1e-10, rtol=0)
    standing = np.linalg.eigvals(value)
    assert sum(abs(standing - 1) < 1e-9) == 1

    readings = []
    for twist in TWISTS:
        values = np.linalg.eigvals(transfer(size, word, wrap, twist))
        eigenvalue = min(values, key=lambda v: abs(v - 1))
        assert abs(eigenvalue - 1) < 0.02
        if alternating:
            np.testing.assert_allclose(
                eigenvalue, np.cos(twist / size) ** 2, atol=1e-13, rtol=0
            )
        readings.append(
            {
                "twist": twist,
                "surviving_amplitude": round(abs(eigenvalue), 13),
                "phase_per_word": round(np.angle(eigenvalue), 13) or 0.0,
                "loss_per_twist_squared": round((1 - abs(eigenvalue)) / twist**2, 9),
            }
        )
    return {
        "ordered_physical_contacts": [[path[a], path[b]] for a, b in word],
        "exact_uniform_amplitude_derivative_imaginary_coefficient": str(first),
        "twist_diagnostic": readings,
    }


def records(path):
    raw = COUNTS.read_bytes()
    data = json.loads(raw)
    starts = data["shots_per_setting"]
    assert data["native_port_cycle"] == list(path)
    radius = sqrt(2 * log(204800) / starts)
    labs = []
    for observer in data["labs"]:
        modes = []
        for winding in (0, 1, 2):
            entry = observer["modes"][str(winding)]
            selected = [
                entry["spatial"],
                *[entry["temporal"]["sharp"][str(t)] for t in (1, 2)],
            ]
            contrasts = []
            for banks in selected:
                signed = []
                for axis in ("X", "Y"):
                    counts = banks[axis]["counts"]
                    assert sum(counts) == starts
                    signed.append((counts[0] - counts[1]) / starts)
                contrasts.append(signed)
            factor = (1.0, 0.75, 0.25)[winding]
            assert abs(contrasts[1][0] - factor) < radius
            assert abs(contrasts[2][0] - factor**2) < radius
            assert all(abs(r[1]) < radius for r in contrasts[1:])
            residual_min = (
                1 + contrasts[2][0] - radius - 2 * (abs(contrasts[1][0]) + radius) ** 2
            )
            if winding:
                assert residual_min > 0
            modes.append(
                {
                    "winding": winding,
                    "spatial_XY": contrasts[0],
                    "word_1_XY": contrasts[1],
                    "word_2_XY": contrasts[2],
                    "single_frequency_residual_lower": residual_min,
                }
            )
        labs.append({"seed": observer["seed"], "modes": modes})
    return {
        "archive_sha256": sha256(raw).hexdigest(),
        "original_starts_per_bank": starts,
        "simultaneous_contrast_radius": radius,
        "labs": labs,
    }


def run():
    path = cycle()
    alternating = schedule(path, 1)
    indices = {p: j for j, p in enumerate(path)}
    all_contacts = [(indices[a], indices[b]) for a, b in candidate.LABELLING]
    translation = []
    for twist in TWISTS:
        size = len(path) // 2
        shift = np.roll(np.eye(size, dtype=complex), 1, axis=0)
        shift[0, -1] = np.exp(1j * twist)
        eigenvalue = min(np.linalg.eigvals(shift), key=lambda value: abs(value - 1))
        np.testing.assert_allclose(
            eigenvalue, np.exp(1j * twist / size), atol=1e-13, rtol=0
        )
        translation.append(
            {"twist": twist, "phase_per_word": round(np.angle(eigenvalue), 13)}
        )
    return {
        "physical_cycle": path,
        "alternating_calendar": calendar(path, alternating, True),
        "all_contact_calendar": calendar(path, all_contacts, False),
        "supplied_dimer_translation": translation,
        "archived_observer_crosscheck": records(path),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    report = run()
    receipt = HERE / "results.json"
    data = json.dumps(report, indent=2, allow_nan=False) + "\n"
    if args.write:
        with receipt.open("x") as output:
            output.write(data)
    elif receipt.read_text() != data:
        raise ValueError("Retained-word check differs from its receipt")
    print(
        "Exact zero first derivative on both native chart words. Archived X/Y count reduction passed."
    )


if __name__ == "__main__":
    main()
