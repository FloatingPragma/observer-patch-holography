"""Distinguish internal reports and contact energy on one GABJ preparation."""

import json
from math import cos, hypot, log, pi, sin, sqrt

import numpy as np

from ...dynamics import PHASE_DENOMINATOR, RATE, WORK_PER_PHASE
from .rail_clock import sector
from .rail_motion import LABELS, read
from .rail_transfer import EPS, instrument
from .registration import HERE, digest

A, J = LABELS.index("A"), LABELS.index("J")
ANGLE = 1 / (2 * PHASE_DENOMINATOR)
LIMIT = 4e-10
ENERGY_ERROR = 6e-9


def entropy(q):
    if not 0 < q < 1:
        if q in (0, 1):
            return 0.0
        raise ValueError("Probability out of range")
    return -q * log(q) - (1 - q) * log(1 - q)


def coupling(d=ANGLE):
    """Diagonal and crossing contributions to J, up to one common phase."""
    w = hypot(RATE, d)
    return cos(w) - 1j * d * sin(w) / w, 1j * RATE * sin(w) / w


def local_work(pj, pj8, reported, eps=LIMIT):
    # Only the launch probability on J, the blank at J and both quadratures
    # from reversing the second tag on J. No inferred operator or coordinates.
    u, v = coupling()
    if not 0 < pj < 1 or not 0 < pj8 < 1:
        raise ValueError("Need an occupied and an unoccupied branch")
    K = (pj8 - reported) / 2
    c = (K - abs(u) ** 2 * pj) / (v.conjugate() * u)
    error = eps * ((1 + sqrt(2)) / 2 + abs(u) ** 2) / abs(v * u) + 1e-11
    # F (reverse only tag 2) to U (unmarked), one equal coherent launch.
    energy = -2 * RATE * c.real
    if abs(energy) <= 2 * RATE * error:
        raise ValueError("Generator change unresolved")
    return c, error, energy


def infer(raw, h):
    row = raw["panels"][h]
    _, e, _, p, flips, _ = instrument(row, raw["unit"])
    assert e.max() < LIMIT
    idx = raw["first_sites"].index(J)
    pj, pj8 = p[0, J], p[1, J]
    report = flips[idx, J]
    z, error, slope = local_work(pj, pj8, report)
    assert 2 * RATE * error < ENERGY_ERROR
    _, _, incorrect = local_work(pj, pj8, report.conjugate())
    assert slope > 0.098 and incorrect < -0.098
    # The normalization column reads terminal colour without a home cut.
    score = row["single_reversal"][idx][0][0] / raw["unit"]
    assert abs((1 - score) / 2 - pj) < LIMIT + EPS
    # On the J row the A challenge must negate the J challenge.
    alt = flips[raw["first_sites"].index(A), J]
    assert abs(alt + report) < 3 * LIMIT
    # Withhold the blank A bin as a separate calibration check.
    u, v = coupling()
    pa = (report.real + abs(u) ** 2 * pj) / abs(v) ** 2
    assert abs(pa - p[0, A]) < 5 * LIMIT
    assert abs(abs(z) ** 2 - pa * pj) < 5 * LIMIT
    reverse = 2 * (abs(v) ** 2 * pa + abs(u) ** 2 * pj) - pj8
    assert abs(reverse - abs(report) ** 2 / pj8) < 1e-9
    baseline = (pa + pj) / 2
    odds = {"U": baseline - z.real, "F": baseline, "B": baseline + z.real}
    assert 0 < odds["B"] < odds["F"] < odds["U"] < 0.5
    # In the binary odd detector the F-to-U mixture also carries a
    # positive entropy slope through the half-way reference.
    q = (odds["F"] + odds["U"]) / 2
    odd_slope = -z.real * log((1 - q) / q)
    return {
        "J_7": float(pj),
        "J_8_unmarked": float(pj8),
        "X_Y_at_J_8": [float(report.real), float(report.imag)],
        "coherence": [float(z.real), float(z.imag)],
        "coherence_error": float(error),
        "F_to_U_active_generator": float(slope),
        "F_to_U_bridge_work": float(WORK_PER_PHASE * slope),
        "reversing_the_Y_convention": float(incorrect),
        "odd_probabilities": {k: float(q) for k, q in odds.items()},
        "odd_entropy_slope_F_to_U_at_half": float(odd_slope),
        "odd_gap_over_energy_at_half": float(log((1 - q) / q) / (2 * RATE)),
        "internal_entropy_at_half": float(pj * log(2)),
        "internal_entropy_slope_at_quarter": float(pj * log(3)),
        "terminal_X_F": score,
        "terminal_X_at_half": (1 + score) / 2,
        "held_A_7": [float(pa), float(p[0, A])],
        "held_opposite_quadrature_miss": float(abs(alt + report)),
        "J_8_both_tags_prediction": float(reverse),
    }


def atom(s, base, Jindex, signs):
    # Common coherent colour 1,2 at all homes. Propagate the two sectors
    # separately. Colour-independent gates have the same spatial matrix.
    pair = np.repeat(base[:, None], 2, axis=1)
    pair[Jindex] *= signs
    outer = pair @ pair.conj().T / 2
    after = np.column_stack([s.evolve(len(s.layers), v) for v in pair.T])
    odd = []
    for v in pair.T:
        local = s.work(v, s.layers[0])
        odd.append((1 - local["swap_means"][0]) / 2)
    x = abs((pair[Jindex, 0] - pair[Jindex, 1]) / 2) ** 2
    return outer, {
        "generator": sum(s.work(v, s.layers[0])["total"] for v in pair.T)
        / (2 * WORK_PER_PHASE),
        "electric": sum(abs(v) ** 2 @ s.electric for v in pair.T) / 2,
        "odd_AJ": sum(odd) / 2,
        "minus_J_at_7": x,
        "minus_all_at_8": sum(abs((after[:, 0] - after[:, 1]) / 2) ** 2),
        "J_at_8": np.mean(abs(after[Jindex]) ** 2),
    }


def check_law(record, panels):
    s = sector(record)
    guide = record["guide"]
    assert len(s.layers) == 5
    j = s.words.index(tuple(int(x == guide[J]) for x in s.owners))
    a = s.words.index(tuple(int(x == guide[A]) for x in s.owners))
    assert s.edges[s.layers[0][0]] == (guide[A], guide[J])
    assert sum(guide[J] in e for e in s.edges) == 1
    assert abs(s.electric[j] - s.electric[a] - 2 * ANGLE) < 1e-15
    base = s.evolve(7 * len(s.layers))
    families = {"U": (1, 1), "F": (1, -1), "B": (-1, -1)}
    rows, states = {}, {}
    for key, pair in families.items():
        states[key], row = atom(s, base, j, pair)
        rows[key] = {name: float(v) for name, v in row.items()}
        assert abs(row["minus_J_at_7"] - row["minus_all_at_8"]) < 1e-12
    f, u, b = (rows[k] for k in ("F", "U", "B"))
    assert np.max(abs(states["F"] - (states["U"] + states["B"]) / 2)) < 1e-13
    assert np.max(abs(states["F"] - states["U"])) > 0.06
    assert (
        max(row["electric"] for row in rows.values())
        - min(row["electric"] for row in rows.values())
        < 1e-14
    )
    delta = u["generator"] - f["generator"]
    assert abs(delta + b["generator"] - f["generator"]) < 1e-13
    for y in panels.values():
        assert abs(b["J_at_8"] - y["J_8_both_tags_prediction"]) < 10 * LIMIT
        assert abs(delta - y["F_to_U_active_generator"]) < ENERGY_ERROR
        assert abs(f["minus_all_at_8"] - (1 - y["terminal_X_F"]) / 2) < EPS
        assert abs(u["J_at_8"] - y["J_8_unmarked"]) < LIMIT
        for k, z in rows.items():
            assert abs(z["odd_AJ"] - y["odd_probabilities"][k]) < 5e-9
    # Bare U and B have opposite slopes at F. Their unread fair mixture R
    # has the same entire spatial reading as F. At one half replacement
    # each of U, B and R produces a fair sign conditional on J.
    branches = {}
    for name, weight in (("U", 1), ("B", 0), ("R", 0.5)):

        def target(key, weight=weight):
            return weight * u[key] + (1 - weight) * b[key]

        branches[name] = {
            "generator_slope": round(target("generator") - f["generator"], 12) + 0.0,
            "generator_change_at_half": round(
                (target("generator") - f["generator"]) / 2, 12
            )
            + 0.0,
            "J_at_8_at_half": round((target("J_at_8") + f["J_at_8"]) / 2, 12),
            "information_per_J_hit_at_half": entropy(0.5),
        }
    return {"atoms": rows, "replace_F": branches}


def make():
    raw = read("rail_interference")
    rec = read("rail_signals")
    capacity = read("rail_capacity")
    assert raw["signals_sha256"] == digest(HERE / "rail_signals.json")
    assert raw["dates"] == [7, 8, 9]
    source = capacity["source"]
    assert all(raw[k] == v == rec[k] for k, v in source.items())
    assert (
        source["manifest_sha256"]
        == "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47"
    )
    assert capacity["edges"] == ["AG", "AB", "AJ", "GB", "GJ", "BJ"]
    assert PHASE_DENOMINATOR == 108 and RATE == pi / 4 and WORK_PER_PHASE == 6
    panels = {h: infer(raw, h) for h in ("P", "Q")}
    return {
        "scope": "2a and conditional 2b. Unmonitored G launch. U and F from computed angular signs. B and lotteries from the same v4 rule with supplied tag phases. No proper area or reservoir price.",
        "source": source,
        "inputs": {
            name + ".json": digest(HERE / (name + ".json"))
            for name in ("rail_interference", "rail_signals", "rail_capacity")
        },
        "labels": LABELS,
        "sign_input_tolerance": EPS,
        "generator_error": ENERGY_ERROR,
        "material_survey": [capacity["panels"][h]["area"] for h in ("P", "Q")],
        "panels": panels,
        "independent_law_check": check_law(rec, panels),
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2))
