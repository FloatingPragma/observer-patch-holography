"""Read two identical charged substitutions on an upper-filled four-owner tree."""

import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import permutations
import json
from math import log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm
import sympy as sp

from ....electric import CHARGE_THIRDS, ElectricField, swap_term
from ...row_04.local_visibility import aperture, camera_records
from ..exchange_routes import RING, SOURCES, SPUR, STAGING, prepare

HERE = Path(__file__).parent
OWNERS = (RING[1], RING[0], RING[2], SPUR)
LOWER, UPPER = 5, 4
SHOTS = 1 << 22
RANK = (1, 2, 3)


def charge_positions(word):
    return tuple(i for i, stock in enumerate(word) if stock == LOWER)


def swap(word, i, j):
    result = list(word)
    result[i], result[j] = result[j], result[i]
    return tuple(result)


def source(chart, coloured):
    stocks, incoming = prepare(chart)
    hub, left, right, spur = OWNERS
    assert [stocks[x] for x in OWNERS] == [0, LOWER, LOWER, 0]
    flux = {edge: incoming.read(*edge) for edge in chart.edges}
    assert all(incoming.read(hub, y) == 0 for y in OWNERS[1:])
    stocks[hub], stocks[spur] = (1, 2) if coloured else (UPPER, UPPER)
    compensation = []
    if coloured:
        # Park a balancing -1 and +1/3 outside. The hub's +1/3 leaves via the spur.
        minus = min(x for x in chart.neighbors[spur] - set(OWNERS) if stocks[x] == 0)
        plus = min(x for x in chart.neighbors[minus] - set(OWNERS) if stocks[x] == 0)
        stocks[minus], stocks[plus] = LOWER, 1
        compensation = [(hub, spur), (spur, minus), (spur, minus), (plus, minus)]
        for a, b in compensation:
            flux[tuple(sorted((a, b)))] += 1 if a < b else -1
    field = ElectricField(chart.edges, flux, faces=chart.faces)
    div = field.divergence()
    assert all(div.get(x, 0) == CHARGE_THIRDS[s] for x, s in stocks.items())
    start = tuple(stocks[x] for x in OWNERS)
    arms = tuple(int(field.read(hub, x)) for x in OWNERS[1:])
    return start, arms, compensation


def relative_flux(word, start, arms):
    # All unoccupied graph edges are parked. A leaf's only active seam fixes its flux.
    return tuple(
        arms[k - 1] + CHARGE_THIRDS[start[k]] - CHARGE_THIRDS[word[k]] for k in RANK
    )


def fixture(start, arms, wedge=False, cut=False):
    words = sorted(set(permutations(start)))
    dim = len(words)
    h = sp.zeros(dim)
    for i, w in enumerate(words):
        fields = relative_flux(w, start, arms)
        h[i, i] += sp.Rational(
            sum(e * e for e in fields) - sum(e * e for e in arms), 18
        )
        for k in RANK:
            new = swap(w, 0, k)
            j = words.index(new)
            actual = swap_term(w[0], w[k], fields[k - 1])
            assert (actual.left, actual.right, actual.amplitude, actual.collar) == (
                new[0],
                new[k],
                1,
                None,
            )
            changed = list(fields)
            changed[k - 1] = actual.flux
            assert tuple(changed) == relative_flux(new, start, arms)
            sign = 1
            if wedge:
                # Exterior square of this actual site transposition on the TWO lowers.
                ordered = tuple(
                    k if p == 0 else 0 if p == k else p for p in charge_positions(w)
                )
                sign = 1 if sorted(ordered) == list(ordered) else -1
            if cut and {charge_positions(w), charge_positions(new)} == {(1, 2), (0, 2)}:
                sign *= -1
            h[i, i] += sp.Rational(1, 2)
            h[j, i] -= sp.Rational(sign, 2)
    assert h == h.T
    return words, h


def initial(words, start, parity):
    v = sp.zeros(len(words), 1)
    v[words.index(start)] = 1
    if parity:
        v[words.index(swap(start, 0, 3))] = parity
    return v


def target_indices(words):
    return [i for i, w in enumerate(words) if charge_positions(w) == (0, 3)]


def power_witness(h, v, target):
    # By Cayley-Hamilton these moments decide darkness at EVERY exposure.
    moments = []
    for _ in range(h.rows):
        moments.append([str(v[i]) for i in target])
        v = h * v
    return moments


def output(h, v, indices, t):
    v = np.asarray(v, dtype=float).ravel()
    state = expm(-1j * t * np.asarray(h, dtype=float)) @ v
    return float(sum(abs(state[i]) ** 2 for i in indices) / (v @ v))


def closed_echo(words, start, arms, v):
    # Origin tags mark the paths on calibration copies. The interference copies
    # have neither marker, and their route controller is coherently returned.
    paths = {
        "exchange": (1, 3, 2, 1, 3, 2),
        "reference": (1, 3, 3, 1, 2, 2),
    }
    permutations_by_path = {}
    outputs = []
    for label, path in paths.items():
        perm = tuple(range(4))
        for k in path:
            perm = swap(perm, 0, k)
        permutations_by_path[label] = list(perm)
        out = sp.zeros(len(words), 1)
        for i, w in enumerate(words):
            if v[i] == 0:
                continue
            current = w
            fields = list(arms)
            amplitude = v[i]
            for k in path:
                term = swap_term(current[0], current[k], fields[k - 1])
                amplitude *= term.amplitude
                fields[k - 1] = term.flux
                current = swap(current, 0, k)
            assert tuple(fields) == arms
            out[words.index(current)] += amplitude
        outputs.append(out)
    assert permutations_by_path == {"exchange": [3, 2, 1, 0], "reference": [0, 1, 2, 3]}
    overlap = (outputs[0].T * outputs[1])[0] / (v.T * v)[0]
    return permutations_by_path, Fraction(overlap)


def peierls_check(words, h):
    # A completely oriented weak-charge hop picks the destination phase and
    # removes the source phase. On the star all three leaf phases are independent.
    phases = [1, (3 + 4j) / 5, (-5 + 12j) / 13, (8 - 15j) / 17]
    vertex = [np.prod([phases[k] for k in charge_positions(w)]) for w in words]
    native = np.asarray(h, dtype=float)
    edged = native.astype(complex)
    for i, w in enumerate(words):
        for j, u in enumerate(words):
            if native[j, i] and i != j:
                (source,) = set(charge_positions(w)) - set(charge_positions(u))
                (target,) = set(charge_positions(u)) - set(charge_positions(w))
                edged[j, i] *= phases[target] / phases[source]
    np.testing.assert_allclose(
        edged, np.diag(vertex) @ native @ np.diag(np.conj(vertex)), atol=1e-14
    )
    probabilities = abs(expm(-1j * pi * edged)) ** 2
    np.testing.assert_allclose(
        probabilities, abs(expm(-1j * pi * native)) ** 2, atol=1e-13
    )
    return [list(z) for z in [(3, 4, 5), (-5, 12, 13), (8, -15, 17)]]


def readings(manifest=None):
    chart = aperture()
    manifest_sha = camera_records()["manifest_sha256"]
    if manifest:
        assert sha256(Path(manifest).read_bytes()).hexdigest() == manifest_sha
    assert set(OWNERS[1:]) == chart.neighbors[OWNERS[0]]
    assert all(
        not chart.neighbors[a].intersection(set(OWNERS[1:]) - {a}) for a in OWNERS[1:]
    )
    seed = 701049575
    rng = np.random.default_rng(seed)
    data = {}
    forecast = None
    for name, coloured, parity, wedge, cut in [
        ("upper_filled_native", False, 0, False, False),
        ("upper_filled_exterior_square", False, 0, True, False),
        ("upper_filled_exchange_pi_same_diagonal", False, 0, False, True),
        ("colour_reference_symmetric", True, 1, False, False),
        ("colour_reference_antisymmetric", True, -1, False, False),
        ("colour_reference_red_green_product", True, 0, False, False),
    ]:
        start, arms, compensation = source(chart, coloured)
        words, h = fixture(start, arms, wedge=wedge, cut=cut)
        v = initial(words, start, parity)
        target = target_indices(words)
        moments = power_witness(h, v, target)
        dark = all(entry == "0" for row in moments for entry in row)
        assert dark == (wedge or cut or parity == -1)
        settings = {}
        for label, t in (
            ("half_turn", pi / 2),
            ("full_transfer_action", pi),
            ("doubled", 2 * pi),
        ):
            p = output(h, v, target, t)
            count = int(rng.binomial(SHOTS, min(1.0, max(0.0, p))))
            settings[label] = {"probability": round(p, 12), "coincidences": count}
        # Independent contact-parity measurement, before the run, on the two background stocks.
        if coloured:
            s = sp.zeros(len(words))
            for i, w in enumerate(words):
                s[words.index(swap(w, 0, 3)), i] = 1
            even = Fraction((v.T * (sp.eye(len(words)) + s) * v)[0], 2 * (v.T * v)[0])
            even_hits = int(rng.binomial(SHOTS, float(even)))
        else:
            even, even_hits = Fraction(1), SHOTS
        sign = 2 * even - 1
        controls = {}
        if name.startswith("upper_filled_native") or coloured:
            perm, echo = closed_echo(words, start, arms, v)
            assert echo == sign
            bright = (1 + echo) / 2
            controls["origin_permutations"] = perm
            controls["closed_six_command_coherence"] = str(echo)
            controls["closed_six_command_X_bright_counts"] = int(
                rng.binomial(SHOTS, float(bright))
            )
            controls["closed_six_command_Y_plus_counts"] = int(rng.binomial(SHOTS, 0.5))
        if name == "upper_filled_native":
            controls["static_one_body_phases_real_imag_denominator"] = peierls_check(
                words, h
            )
        data[name] = {
            "initial_link_thirds_hub_to_leaves": list(arms),
            "compensating_links": compensation,
            "dressed_basis_word_count": len(words),
            "all_opposite_target_moments": moments,
            "contact_even_reference": str(even),
            "contact_even_counts": even_hits,
            "joint_charge_counts": settings,
            **controls,
        }
        if name == "colour_reference_symmetric":
            forecast = settings["full_transfer_action"]["coincidences"] / SHOTS
    # A product reference with different same-charge colours has half the calibrated even weight.
    p_product = data["colour_reference_red_green_product"]["joint_charge_counts"][
        "full_transfer_action"
    ]
    p_even = data["colour_reference_red_green_product"]["contact_even_counts"] / SHOTS
    radius = sqrt(log(2 * 36 / 0.01) / (2 * SHOTS))
    interval = [
        max(0, forecast - radius) * max(0, p_even - radius),
        min(1, forecast + radius) * min(1, p_even + radius),
    ]
    actual = p_product["coincidences"] / SHOTS
    assert interval[0] < actual + radius and actual - radius < interval[1]
    assert (
        data["upper_filled_native"]["joint_charge_counts"]["full_transfer_action"][
            "probability"
        ]
        > 0.1
    )
    return {
        "release": "20261203-electric-seams-v1",
        "level202_manifest_sha256": manifest_sha,
        "owners_hub_A_B_C": OWNERS,
        "births": SOURCES,
        "loading": STAGING,
        "gateway_records_rank_receipts_outward": [
            chart.gateways[tuple(sorted((OWNERS[0], leaf)))] for leaf in OWNERS[1:]
        ],
        "seed": seed,
        "shots_per_independent_bank": SHOTS,
        "simultaneous_halfwidth_36_banks": radius,
        "target": [OWNERS[0], OWNERS[3]],
        "held_product_forecast": interval,
        "held_product_interval": [max(0, actual - radius), min(1, actual + radius)],
        "panels": data,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    cli.add_argument("--manifest", type=Path)
    args = cli.parse_args()
    raw = json.dumps(readings(args.manifest), indent=2) + "\n"
    if args.verify:
        assert (HERE / "readings.json").read_text() == raw
        print(
            "Verified six filled-junction preparations, dressed exchanges and the held coincidence."
        )
    else:
        print(raw, end="")
