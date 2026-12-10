"""Read a circulating stock's charge by work and the bound negative tag's line period."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from itertools import pairwise
from math import acos, asin, ceil, cos, floor, log, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import eigh_tridiagonal

from ...row_02.charged_recoil_grating import closed_rims as rims
from ...row_02.stationary_recoil_lines.measure import potential as blank_potential
from ...row_04.released_phase import WIRING

HERE = Path(__file__).resolve().parent
N = rims.N
COLOUR_PATH = [1557806904, 1557806856, 1557806859, 1557806857, 1557806862, 1557806850]
# All scalar sampling bounds span the bank of trials with a union budget of 100 and 99% coverage.
SHOTS = 1 << 25
LOG = log(20000)
BIN = 10**9


def counts(label, trials, probability):
    rounded = round(probability * 2**36) / 2**36
    seed = int.from_bytes(sha256(label.encode()).digest()[:16], "big")
    return int(np.random.default_rng(seed).binomial(trials, rounded))


def band(k, n):
    delta = sqrt(LOG / (2 * n)) + 2**-36
    return max(0.0, k / n - delta), min(1.0, k / n + delta)


def out(interval):
    return [floor(interval[0] * BIN), ceil(interval[1] * BIN)]


def oriented(edge):
    a, b = edge
    return (min(a, b), max(a, b)), 1 if a < b else -1


def shift(labels, field, path):
    for a, b in pairwise(path):
        edge, sign = oriented((a, b))
        move = rims.swap_term(labels[a], labels[b], sign * field[edge])
        assert move.amplitude == 1
        labels[a], labels[b], field[edge] = move.left, move.right, sign * move.flux


def assemble(chart, turns, writer):
    limb = next(t for t in rims.prepare(chart, False) if t.left_at_birth == 5)
    labels = dict.fromkeys(rims.TARGET + rims.REFERENCE, 0) | limb.stocks
    edges = set(chart.edges) | {oriented(e)[0] for e in rims.enrolled_edges()}
    field = {e: limb.field.read(*e) if e in chart.edges else Q() for e in edges}
    initial_labels, initial_field = labels.copy(), field.copy()
    path = COLOUR_PATH if writer == "colour" else rims.LOAD[0]
    if writer == "neutral":
        # Move the charged stock temporarily clear of the neutral writer's path.
        shift(labels, field, [rims.LOAD[0][0], rims.LOAD[0][1]])
        path = [rims.LOAD[1][0], *rims.LOAD[0]]
    shift(labels, field, path)
    ring = rims.TARGET
    expected_code = {"colour": 1, "negative": 5, "neutral": 4}[writer]
    assert labels[ring[0]] == expected_code and all(labels[p] == 0 for p in ring[1:])
    cycle = ring + ring[:1]
    for _ in range(abs(turns)):
        shift(labels, field, cycle if turns > 0 else cycle[::-1])
    shift(labels, field, path[::-1])
    if writer == "neutral":
        shift(labels, field, [rims.LOAD[0][1], rims.LOAD[0][0]])
    assert labels == initial_labels
    rim_edges = {oriented(e)[0] for e in rims.loop(ring)}
    assert all(field[e] == initial_field[e] for e in field.keys() - rim_edges)
    # Replay the two registered loading routes, restoring every intermediate owner.
    for path in rims.LOAD:
        shift(labels, field, path)
        for a, b in list(pairwise(path))[-2::-1]:
            shift(labels, field, [b, a])
    assert labels[ring[0]] == 5 and labels[rims.REFERENCE[0]] == 4
    assert all(labels[p] == 0 for p in ring[1:])
    div = dict.fromkeys(labels, Q())
    for (a, b), x in field.items():
        div[a] += x
        div[b] -= x
    assert all(div[p] == rims.CHARGE_THIRDS[s] for p, s in labels.items())
    rim_fields = [
        int(sign * field[e]) if (sign * field[e]).denominator == 1 else None
        for e, sign in map(oriented, rims.loop(ring))
    ]
    assert len(set(rim_fields)) == 1 and rim_fields[0] is not None
    return labels, field, rim_fields


def energy(field):
    return sum(f * f / 18 for f in field.values())


def bond_work(labels, field, direction):
    following = direction % N
    moved, result = labels.copy(), field.copy()
    shift(moved, result, [rims.TARGET[0], rims.TARGET[following]])
    assert moved[rims.TARGET[following]] == 5
    return energy(result) - energy(field)


def phase_read(writer, turns, direction, work):
    # A quarter swap makes (|home>+i|neighbour>)/sqrt(2). Odd exchange after
    # the electric dwell reads (1-sin(work*t))/2 for this sign convention.
    banks = []
    for t in (0.3, 0.6):
        p = (1 - sin(float(work) * t)) / 2
        k = counts(f"ring-bond-{writer}-{turns}-{direction}-{t}", SHOTS, p)
        lo, hi = band(k, SHOTS)
        banks.append(
            {
                "dwell": t,
                "odd_counts": k,
                "signed_angle": (asin(1 - 2 * hi), asin(1 - 2 * lo)),
            }
        )
    # Bounds from each of the two separately timed snapshots, expressed at the longer dwell.
    a, b = banks[0]["signed_angle"]
    c, d = banks[1]["signed_angle"]
    result = max(2 * a, c), min(2 * b, d)
    assert result[0] <= result[1]
    for bank in banks:
        bank["signed_angle_nanounits"] = out(bank.pop("signed_angle"))
    return result, banks


def electric_at(n, flux):
    return blank_potential(n) + Q(flux * n, 3)


def sturm(flux, x, size, lower):
    before, last, changes = Q(), Q(1), 0
    for n in range(-size, size + 1):
        diag = electric_at(n, flux) - (Q(1, 2) if lower and abs(n) == size else 0)
        following = (diag - x) * last - before / 4
        assert following != 0
        changes += int((last > 0) != (following > 0))
        before, last = last, following
    return changes


def spectrum(flux, size):
    n = np.arange(-size, size + 1)
    v = np.array([float(electric_at(int(i), flux)) for i in n])
    eig, vec = eigh_tridiagonal(v, np.full(2 * size, -0.5))
    return n, v, eig, vec


def line_record(chart, turns):
    labels, field, rim_fields = assemble(chart, turns, "colour")
    flux = rim_fields[0]
    assert flux == -turns
    n, v, eig, vec = spectrum(flux, 55)
    # Verify the diagonal from the held charge and individual field readings
    # through both senses of winding, without using an eigenvalue or measured gap.
    for sign in (1, -1):
        ls, fs = labels.copy(), field.copy()
        base = energy(fs)
        for step in range(24):
            at = sign * step
            assert energy(fs) - base == electric_at(at, flux)
            shift(ls, fs, [rims.TARGET[at % N], rims.TARGET[(at + sign) % N]])
    centre = int(np.argmin(v))
    offset = 2 if v[centre + 1] <= v[centre - 1] + 1e-10 else -2
    site = centre + offset
    a, b = vec[site, :2] ** 2
    gap = float(eig[1] - eig[0])
    n2, _, e2, u2 = spectrum(flux, 69)
    assert abs(e2[1] - e2[0] - gap) < 1e-12
    np.testing.assert_allclose(
        u2[n2 == n[site], :2][0] ** 2, [a, b], atol=2e-12, rtol=0
    )
    # The ideal filter selects the span of the two lowest lines, preserving
    # coherence. Neither the gap nor the relative weights enter the decoder.
    intervals, banks = [], []
    for k in range(4):
        accepted = counts(f"ring-filter-{turns}-{k}", SHOTS, float(a + b))
        conditional = (a * a + b * b + 2 * a * b * cos(gap * 2 * k)) / (a + b)
        seen = counts(f"ring-return-{turns}-{k}", accepted, float(conditional))
        intervals.append(band(seen, accepted))
        banks.append(
            {
                "dwell_multiple": k,
                "two_line_pass": accepted,
                "same_tag_and_winding": seen,
                "return_nanounits": out(intervals[-1]),
            }
        )
    return {
        "writer_turns": turns,
        "seam_readings": rim_fields,
        "launch_winding_address": int(n[site]),
        "line_gap_nanounits_model": round(gap * BIN),
        "banks": banks,
    }, intervals


def decode(records, dwell):
    z, one, two = records[:3]
    d1 = z[0] - one[1], z[1] - one[0]
    d2 = z[0] - two[1], z[1] - two[0]
    assert d1[0] > 0 and d2[0] > 0
    xlo, xhi = d2[0] / (2 * d1[1]) - 1, d2[1] / (2 * d1[0]) - 1
    assert -0.5 < xlo < xhi < 1
    freq = acos(xhi) / dwell[1], acos(xlo) / dwell[0]
    third = z[0] - d1[1] * (1 + 2 * xhi) ** 2, z[1] - d1[0] * (1 + 2 * xlo) ** 2
    return freq, third


def colour_access_records(ring_enrollment):
    key = "oriented_gates_owner_peer_slots_rank_receipts_flux"
    gates = {oriented(row[:2])[0]: row for row in ring_enrollment[key]}
    for e in json.loads(WIRING.read_bytes())["edges"]:
        gates[(e["a"], e["b"])] = [
            e["a"],
            e["b"],
            e["slot_a"],
            e["slot_b"],
            e["rank"],
            *e["receipts"],
            e["outward"],
        ]
    route = []
    for a, b in pairwise(COLOUR_PATH):
        row = gates[oriented((a, b))[0]]
        if row[:2] == [a, b]:
            route.append(row)
        else:
            end, start, t, s, rank, end_read, start_read, flux = row
            assert (start, end) == (a, b)
            route.append([a, b, s, t, rank, start_read, end_read, -flux])
    return route


def acquire():
    chart = rims.load_chart()
    saved = json.loads((rims.HERE / "closed-enrollment.json").read_text())
    assert [
        r[:2] for r in saved["oriented_gates_owner_peer_slots_rank_receipts_flux"]
    ] == [list(e) for e in rims.enrolled_edges()]
    assert saved["manifest_sha256"] == rims.MANIFEST
    path = HERE.parents[2] / "runs/level202-r7904/manifest.json"
    assert sha256(path.read_bytes()).hexdigest() == rims.MANIFEST
    signed, contrasts = [], {}
    for writer, turns in (
        ("colour", 1),
        ("colour", -1),
        ("negative", 1),
        ("neutral", 1),
    ):
        labels, field, readings = assemble(chart, turns, writer)
        arms, banks = [], []
        for direction in (1, -1):
            amount = bond_work(labels, field, direction)
            assert (
                abs(amount) * Q(3, 5) < 1
            )  # selects the short arc of both phase meters
            angle, counts_ = phase_read(writer, turns, direction, amount)
            arms.append(angle)
            banks.append(counts_)
        contrast = arms[0][0] - arms[1][1], arms[0][1] - arms[1][0]
        contrasts[writer, turns] = contrast
        signed.append(
            {
                "writer": writer,
                "turns": turns,
                "oriented_rim_field": readings,
                "forward_and_backward_pointer_banks": banks,
                "angle_contrast_nanounits": out(contrast),
            }
        )
    reference = contrasts["negative", 1]
    ratios = {}
    for label, key in (
        ("colour", ("colour", 1)),
        ("opposite", ("colour", -1)),
        ("neutral", ("neutral", 1)),
    ):
        ratio_values = [v / u for v in contrasts[key] for u in reference]
        ratios[label] = out((min(ratio_values), max(ratio_values)))
    assert ratios["colour"][0] < -BIN / 3 < ratios["colour"][1] < 0
    assert ratios["opposite"][0] < BIN / 3 < ratios["opposite"][1]
    assert ratios["neutral"][0] <= 0 <= ratios["neutral"][1]
    # Dirichlet restriction and the endpoint-subtracted form bracket the unbounded
    # winding ladder. The exterior row sums beyond ±32 exceed all tested lines.
    line_brackets = {}
    for flux, bounds in [
        (0, [("-0.562721", "-0.562720"), ("0.126902", "0.126904")]),
        (-1, [("-0.673780", "-0.673778"), ("-0.276375", "-0.276372")]),
    ]:
        assert min(electric_at(i, flux) for i in (-33, 33)) - Q(3, 2) > 1
        for i, (low, high) in enumerate(bounds):
            assert (
                sturm(flux, Q(low), 32, True) == i
                and sturm(flux, Q(high), 32, False) == i + 1
            )
        line_brackets[str(flux)] = [list(interval) for interval in bounds]
    hand = counts("ring-local-dimer-clock", SHOTS, sin(1.0) ** 2)
    p, q = band(hand, SHOTS)
    dwell = 2 * asin(sqrt(p)), 2 * asin(sqrt(q))
    records, raw = [], []
    for turns in range(5):
        rec, pairs = line_record(chart, turns)
        records.append(rec)
        raw.append(pairs)
    predictions = []
    for train, held in [(0, 3), (1, 2), (1, 4)]:
        frequency, forecast = decode(raw[train], dwell)
        observation = raw[held][3]
        other_forecast = decode(raw[1 - train], dwell)[1]
        assert forecast[0] <= observation[0] <= observation[1] <= forecast[1]
        assert other_forecast[1] < observation[0] or observation[1] < other_forecast[0]
        predictions.append(
            {
                "calibration_turns": train,
                "held_turns": held,
                "clock_gap_nanounits": out(frequency),
                "held_three_dwell_forecast_nanounits": out(forecast),
                "held_three_dwell_reading_nanounits": out(observation),
            }
        )
    return {
        "release": "20261203-electric-seams-v1",
        "manifest_sha256": rims.MANIFEST,
        "target_ring": rims.TARGET,
        "colour_source_route": COLOUR_PATH,
        "colour_access_gates_slots_rank_receipts_flux": colour_access_records(saved),
        "ring_source_rank": 49,
        "shots_per_bank": SHOTS,
        "dimer_bright": hand,
        "dwell_nanounits": out(dwell),
        "bond_pointers": signed,
        "charge_in_negative_reference_units_nanounits": ratios,
        "sturm_brackets_in_reference_sectors": line_brackets,
        "clock_records": records,
        "transported_clock_predictions": predictions,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument(
        "--archive",
        type=Path,
        help="compare all enrollment records with the mounted radius-7904 run",
    )
    args = parser.parse_args()
    receipt = HERE / "readings.json"
    if args.archive:
        saved = json.loads((rims.HERE / "closed-enrollment.json").read_bytes())
        if rims.enroll(args.archive) != saved:
            raise ValueError("The supplied archive differs from the enrolled circuit")
        live_route = rims.enroll(args.archive, pairwise(COLOUR_PATH))
        if live_route[
            "oriented_gates_owner_peer_slots_rank_receipts_flux"
        ] != colour_access_records(saved):
            raise ValueError(
                "The colour access route differs from its archived gate records"
            )
    readings = acquire()
    if args.write:
        receipt.write_text(json.dumps(readings, indent=2) + "\n")
    elif readings != json.loads(receipt.read_text()):
        raise ValueError("flux-period readings changed")
    print(readings["charge_in_negative_reference_units_nanounits"])
    print(readings["transported_clock_predictions"])
