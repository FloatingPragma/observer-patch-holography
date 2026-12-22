"""Screen the central observer's original intensity records for persistent clock lines."""

import gzip
import json
from math import log, sqrt

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_formation.center_clock import CLOCK_PORT, trace_angle
from model.experiments.mamenas_visser_formation.dynamic_slice import rotation

from ...row_22.archive_colour_families import measure as archive


SPLIT = 500
PORTS = 12
CYCLES = np.arange(4, 201)


def observations():
    run = json.loads(archive.RUN.read_bytes())["archive"]
    receipt = json.loads(gzip.decompress(archive.RECEIPT.read_bytes()))
    archive.verify_excerpt(receipt["excerpts"], run, receipt["source"])
    center = receipt["excerpts"][0]
    banks = np.frombuffer(bytes.fromhex(center["banks_hex"]), dtype="u1").reshape(1000, 33)
    words = np.frombuffer(bytes.fromhex(center["clicks_hex"]), dtype="<u2").reshape(1000, 2)
    counts = np.array([n.bit_count() for n in range(256)])[banks]
    clock_steps = np.zeros(len(banks))
    for col, pair in enumerate(law.LABELLING):
        if CLOCK_PORT in pair:
            angles = np.array([trace_angle(rotation(*pair, n)[:3, :3].real) for n in range(9)])
            clock_steps += angles[counts[:, col]] / angles[-1]
    clock = clock_steps.cumsum()
    for check in run["independent_client_verification"]["center_checkpoints"]:
        i = check["sweep"] - 1
        np.testing.assert_allclose(clock[i], check["reference_visits"], rtol=0, atol=1e-8)
        np.testing.assert_array_equal(words[i], check["detector_words"])
    clicks = ((words[:, :, None] >> np.arange(PORTS)) & 1).astype(float)
    return clock, clicks, center["reported_row"]


def compare(clock, clicks):
    # Reader A selects on the first half. Absolute phase carries through the split.
    frequencies = CYCLES / clock[SPLIT - 1]
    basis = np.exp(2j * np.pi * frequencies[:, None] * clock)
    training = clicks[:SPLIT, 0]
    coefficients = basis[:, :SPLIT] @ (training - training.mean(axis=0))
    rows = []
    for port, selected in enumerate(np.argmax(np.abs(coefficients), axis=0)):
        phase = np.angle(coefficients[selected, port])
        weights = (basis[selected, SPLIT:] * np.exp(-1j * phase)).real
        weights -= weights.mean()
        weights /= weights[weights > 0].sum()
        contrasts = weights @ clicks[SPLIT:, :, port]
        # Two draws per date, each with half its date's weight. Two-sided
        # weighted Hoeffding and a union bound over the 12 held port results.
        half_width = sqrt(log(2 * PORTS / 0.01) * np.dot(weights, weights) / 4)
        mean = float(contrasts.mean())
        rows.append({
            "port": port, "training_cycles": int(CYCLES[selected]),
            "cycles_per_reference_visit": float(frequencies[selected]),
            "held_contrast_A_B": contrasts.tolist(),
            "held_pooled_contrast": mean, "simultaneous_99_half_width": half_width,
            "reproduces_positive_phase": bool(mean > half_width and np.all(contrasts > 0)),
        })
    return rows


def run():
    clock, clicks, center_row = observations()
    # Check frequency selection and held phase on a known input at the actual dates.
    reference = 0.5 + 0.4 * np.cos(2 * np.pi * 24 * clock / clock[SPLIT - 1] + 0.7)
    control = np.broadcast_to(reference[:, None, None], clicks.shape)
    assert all(r["training_cycles"] == 24 and r["reproduces_positive_phase"]
               for r in compare(clock, control))
    assert all(abs(r["held_pooled_contrast"]) < 1e-14
               for r in compare(clock, np.full_like(clicks, 0.5)))
    rows = compare(clock, clicks)
    return {"center_row": center_row, "clock_visits_at_split_and_end": clock[[SPLIT - 1, -1]].tolist(),
            "original_click_bits": clicks.size, "ports_with_held_line": [
                r["port"] for r in rows if r["reproduces_positive_phase"]], "ports": rows}


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
