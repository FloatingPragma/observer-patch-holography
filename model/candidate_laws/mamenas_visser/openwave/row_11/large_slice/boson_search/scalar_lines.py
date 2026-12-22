"""Read the rotation-invariant mean intensity at four original 10M clocks."""

import json
from math import log, sqrt

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from ....row_22.lean_10m_evidence.collective_readout import recorded_owners
from .. import center_lines


SPLIT = center_lines.SPLIT
PORTS = center_lines.PORTS
COMPARISONS = 8  # Four owners, each with a held line and a held reader contrast.


def observations(owner):
    words = np.frombuffer(bytes.fromhex(owner["clicks_hex"]), dtype="<u2").reshape(1000, 2)
    count = np.array([x.bit_count() for x in range(256)])
    banks = np.frombuffer(bytes.fromhex(owner["banks_hex"]), dtype="u1").reshape(1000, 33)
    gateways = {p for p, _ in owner["gateways"]}
    clock_port = next(p for p in range(PORTS) if p not in gateways)
    seams = [i for i, pair in enumerate(law.LABELLING) if clock_port in pair]
    assert len(seams) == 5
    counts = np.minimum(count[banks[:, seams]], 4)
    # Normalized triplet angle in center_clock.decode, valid in both protected sectors.
    visits = np.sqrt((counts/2) * (4 + counts/2) / 12).sum(axis=1).cumsum()
    clicks = ((words[:, :, None] >> np.arange(PORTS)) & 1).astype(float)
    if owner["sphere_distance"] == 0:
        center_visits, center_clicks, center_row = center_lines.observations()
        assert center_row == owner["reported_row"] and clock_port == center_lines.CLOCK_PORT
        np.testing.assert_allclose(visits, center_visits, rtol=0, atol=1e-8)
        np.testing.assert_array_equal(clicks, center_clicks)
    return clock_port, visits, clicks.mean(axis=2)


def held_line(clock, scalar):
    frequency = center_lines.CYCLES / clock[SPLIT-1]
    oscillator = np.exp(2j * np.pi * frequency[:, None] * clock)
    first_reader = scalar[:SPLIT, 0]
    amplitudes = oscillator[:, :SPLIT] @ (first_reader - first_reader.mean())
    selected = int(np.argmax(abs(amplitudes)))
    phase = np.angle(amplitudes[selected])
    weights = (oscillator[selected, SPLIT:] * np.exp(-1j * phase)).real
    weights -= weights.mean()
    weights /= weights[weights > 0].sum()
    contrasts = weights @ scalar[SPLIT:]
    # Each port and reader contributes a distinct Bernoulli draw at each date.
    error = sqrt(log(2 * COMPARISONS / .01) * (weights @ weights) / (4 * PORTS))
    return {"training_cycles": int(center_lines.CYCLES[selected]), "frequency_per_visit": frequency[selected],
            "held_contrasts_A_B": contrasts.tolist(), "pooled_contrast": float(contrasts.mean()),
            "simultaneous_99_half_width": error,
            "line_reproduces": bool(min(contrasts) > 0 and contrasts.mean() > error)}


def held_variation(scalar):
    # Reader A sorts the later dates by intensity. B is held out from this selection.
    held = scalar[SPLIT:]
    dates = np.argsort(held[:, 0], kind="stable")
    n = len(dates)//4
    low = held[dates[:n], 1].mean()
    high = held[dates[-n:], 1].mean()
    error = sqrt(log(2 * COMPARISONS / .01) / (n * PORTS))
    return {"dates_per_group": n, "held_reader_B_rates_low_high": [low, high],
            "contrast": high-low, "simultaneous_99_half_width": error,
            "varying_scalar_resolved": bool(high-low > error)}


def run():
    rows = []
    for owner in recorded_owners():
        port, clock, scalar = observations(owner)
        ref = .5 + .4 * np.cos(2 * np.pi * 24 * clock / clock[SPLIT-1] + .7)
        reference = held_line(clock, np.column_stack((ref, ref)))
        assert reference["training_cycles"] == 24 and reference["line_reproduces"]
        assert abs(held_line(clock, np.full_like(scalar, .5))["pooled_contrast"]) < 1e-12
        assert abs(held_variation(np.full_like(scalar, .5))["contrast"]) < 1e-12
        rows.append({"row": owner["reported_row"], "clock_port": port,
                     "visits_split_end": clock[[SPLIT-1, -1]].tolist(),
                     "line": held_line(clock, scalar), "variation": held_variation(scalar)})
    return rows


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
