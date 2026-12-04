"""Read the weak-stock exchange clock with a stationary signed flux source."""

import argparse
from copy import deepcopy
from dataclasses import replace
from fractions import Fraction
from hashlib import sha256
import json
from math import acos, asin, ceil, floor, log, pi, sqrt
from pathlib import Path

import networkx as nx
import numpy as np
from scipy.linalg import expm

from ....electric import CHARGE_THIRDS, repair_terms, swap_term
from ...receipts import matches
from ...row_03.local_clock_fringe.attachments import GAIN, GAPS
from ...row_03.local_clock_fringe.observer_readout import SHOTS, decode_clock, sample_clock
from ...row_26.neutral_field_source.closed_loop import RINGS, energy
from ...row_29.finite_pulse import sides
from ...row_29.spatial_carrier import HOME, camera_charts, prepare_wave, source


HERE = Path(__file__).resolve().parent
ANCHOR = HERE.parents[1] / "row_26/neutral_field_source/receipt.json"
RECEIPT = HERE / "clocks.json"
STATIONS = ("source", "comparison")
TOURS = (0, 1, -1)
SEED = 27153041
# Local stations read the two reference hands every half exposure and weak
# stock order at every whole exposure. The reducer gets only the counts.
PANEL = np.linspace(0, 10, 21)
EPSILON = sqrt(log(2 * 12 * (len(PANEL) * 4 + len(PANEL[::2])) / .01) / (2 * SHOTS))


def require(ok, message):
    if not ok:
        raise ValueError(message)


def outward(lo, hi):
    return [floor(lo * 10**8) / 10**8, ceil(hi * 10**8) / 10**8]


def divide(a, b):
    require(min(*a, *b) > 0, "Positive elapsed intervals required")
    return [a[0] / b[1], a[1] / b[0]]


def tagged_transfer(archived):
    """Measure received/emitted frequencies using both retained pulse marks."""
    by_arm = {}
    for arm, bank in archived["source_on_off_clock_banks"].items():
        intervals = {}
        for role in ("at_emitter", "at_receiver"):
            times, radius = decode_clock(np.array(bank[role]["quadrature_hits"]))
            require(abs(times[-1, 0] - times[-1, 1]) <= sum(radius),
                    "The local oscillators disagree")
            intervals[role] = [times[-1, 1] - radius[1], times[-1, 1] + radius[1]]
        # Two marks span one emitted and one received interval. Frequency
        # ratio is elapsed emitter time divided by elapsed receiver time.
        by_arm[arm] = divide(intervals["at_emitter"], intervals["at_receiver"])
    double = divide(by_arm["loaded"], by_arm["ordinary"])
    return {"mark_owners": [archived["source_receiver"], archived["far_clock_owner"]],
            "local_mark_events": [archived[k + "_marks_at_local_field_appointments"]
                                  for k in ("emitted", "received")],
            "received_over_emitted_frequency_by_arm": {k: outward(*v) for k, v in by_arm.items()},
            "loaded_over_ordinary_frequency_ratio": outward(*double),
            "four_bank_joint_coverage_at_least": .98}


def receiver_routes(chart, rings, references):
    graph = nx.from_edgelist(sorted(chart.edges))
    graph.remove_nodes_from(references)
    for ring in rings:
        graph.remove_edges_from(sides(ring))
    paths = nx.single_source_shortest_path(graph, HOME)
    result = []
    for ring in rings:
        approach = min((paths[x] for x in ring if x in paths), key=lambda p: (len(p), p))
        a = approach[-1]
        b = ring[(ring.index(a) + 1) % len(ring)]
        result.append((approach, (a, b)))
    return result


def exchange_clock(left, right, incoming, electric_gain):
    """Both columns belong to the same Gauss sector, including the seam."""
    require({left, right} == {4, 5}, "The charged clock uses one of each weak single")
    stocks = [(left, right, incoming)]
    first = swap_term(*stocks[0])
    stocks.append((first.left, first.right, first.flux))
    require(stocks[0] != stocks[1], "Clock requires a distinguishable stock order")
    dressed_swap = np.zeros((2, 2))
    for j, branch in enumerate(stocks):
        term = swap_term(*branch)
        dressed_swap[stocks.index((term.left, term.right, term.flux)), j] = 1
        quiet, = repair_terms(*branch)
        require((quiet.left, quiet.right, quiet.flux) == branch and quiet.amplitude == 1,
                "Unaddressed clock must remain parked")
    energies = [Fraction(flux)**2 / 2 for _, _, flux in stocks]
    generator = (np.eye(2) - dressed_swap) / 2 + np.diag([float(electric_gain * u) for u in energies])
    return generator, energies


def cosine_band(bands, cos_lo, cos_hi, time_lo, time_hi):
    """Keep every periodic lift compatible with these angle and time bounds."""
    near, far = acos(cos_hi), acos(cos_lo)
    remaining = []
    for lo, hi in bands:
        for k in range(ceil(hi * time_hi / (2 * pi)) + 1):
            base = 2 * pi * k
            for a, b in ((base + near, base + far), (base - far, base - near)):
                lower = max(lo, a / time_hi)
                upper = min(hi, b / time_lo)
                if lower <= upper:
                    remaining.append((lower, upper))
    require(remaining, "No common frequency fits the stock order and local hands")
    return remaining


def reduce_rate(reference_counts, stock_hits):
    """Bounds from the port records alone under the declared two-level clock."""
    # The reference time differences include the first event's angle error.
    x, y = np.moveaxis(reference_counts / SHOTS - 1 / 6, 2, 0)
    angles = np.unwrap(np.angle(x + 1j * y), axis=0)
    phase_error = 2 * asin(sqrt(2) * EPSILON / GAIN)
    steps = np.diff(angles, axis=0)
    require(np.all(steps > phase_error) and np.all(steps < pi - phase_error),
            "Unresolved local hand turn")
    times = (angles - angles[0]) / np.array(GAPS)
    widths = phase_error / np.array(GAPS)
    require(np.all(abs(times[:, 0] - times[:, 1]) <= sum(widths)), "Reference hands disagree")
    err = widths[1]
    p = np.array(stock_hits) / SHOTS
    require(p[0] == 1, "Weak-stock order missing at the first event")
    bands = [(0., 2.)]
    for k in range(1, (len(p) - 1) // 2 + 1):
        tau, twice = times[[2 * k, 4 * k], 1]
        # Replace the last reading by its value at exactly 2*tau. The
        # half-unit off-diagonal matrix element bounds |p'| by 1/2.
        mismatch = (abs(twice - 2 * tau) + 3 * err) / 2
        loss = 1 - p[k]
        if loss <= EPSILON:
            continue
        lower = max(0., 1 - p[2 * k] - EPSILON - mismatch) / (loss + EPSILON)
        upper = (1 - p[2 * k] + EPSILON + mismatch) / (loss - EPSILON)
        cos_lo, cos_hi = max(-1., lower / 2 - 1), min(1., upper / 2 - 1)
        require(cos_lo <= cos_hi, "Stock counts reject their two-level contrast")
        bands = cosine_band(bands, cos_lo, cos_hi, tau - err, tau + err)
    return outward(min(lo for lo, _ in bands), max(hi for _, hi in bands))


def run():
    archive_bytes = ANCHOR.read_bytes().replace(b"\r\n", b"\n")
    archived = json.loads(archive_bytes)
    camera, charts = camera_charts()
    require(camera["manifest_sha256"] == archived["manifest_sha256"], "Different release")
    enrolled = charts["archived_enrollment"]
    chart = replace(enrolled, faces={k: enrolled.faces[k] for k in RINGS[:2]})
    rings = list(chart.faces.values())
    require([list(r) for r in rings] == archived["same_material_closed_loop"]["six_owners_per_face"][:2],
            "Different source and comparison rings")
    park, stocks, tours, references = source(chart)
    routes = receiver_routes(chart, rings, references)
    blank_energy = energy(park, chart.edges)
    banks = []
    for index, turn in enumerate(TOURS):
        stored = prepare_wave(chart, park, stocks, tours, {RINGS[0]: turn})
        excess = energy(stored, chart.edges) - blank_energy
        require(excess == 27 * turn**2, "Uncalibrated source energy")
        for station_index, (route, (a, b)) in enumerate(routes):
            # Each clock is interrogated on a matched replica. Its approach
            # never crosses either readout ring or changes the stored circulation.
            field, material = deepcopy(stored), stocks.copy()
            for u, v in zip(route, route[1:]):
                move = swap_term(material[u], material[v], field.read(u, v))
                field.apply_term(u, v, move)
                material[u], material[v] = move.left, move.right
            require(field.divergence() == {p: CHARGE_THIRDS[s] for p, s in material.items()},
                    "Clock approach violated Gauss balance")
            incoming = field.read(a, b)
            require((material[a], material[b]) == (5, 4) and incoming == (3 * turn if station_index == 0 else 0),
                    "Unexpected clock preparation")
            readings = {}
            for law_index, (law, gain) in enumerate((("exchange", 0), ("electric_phase_control", Fraction(1, 9)))):
                generator, levels = exchange_clock(material[a], material[b], incoming, gain)
                ideal = np.array([abs(expm(-1j * t * generator)[0, 0])**2 for t in PANEL[::2]])
                detuning = float(gain * (levels[1] - levels[0]))
                gap = sqrt(1 + detuning**2)
                expected = 1 - np.sin(gap * PANEL[::2] / 2)**2 / gap**2
                np.testing.assert_allclose(ideal, expected, rtol=0, atol=2e-14)
                rng = np.random.default_rng(SEED + 4 * index + 2 * station_index + law_index)
                reference = sample_clock(rng, PANEL)
                counts = rng.binomial(SHOTS, np.clip(ideal, 0, 1))
                rate = reduce_rate(reference, counts)
                require(rate[0] <= gap <= rate[1], "Local clock rejects its prediction")
                readings[law] = {"reference_quadrature_hits": reference.tolist(),
                                 "ordered_weak_stock_hits": counts.tolist(),
                                 "rate_interval": rate, "predicted_gap_squared": str(1 + (gain * (levels[1] - levels[0]))**2)}
            banks.append({"turn": turn, "source_excess_storage": int(excess),
                          "station": STATIONS[station_index], "read_seam": [a, b],
                          "initial_outward_thirds": int(incoming), "readings": readings})
    # Intervals here compare source/comparison clock rates, each relative to
    # its own stationary two-mode reference under the matched calibration.
    ratios = {}
    for turn in TOURS:
        local, displaced = (b for b in banks if b["turn"] == turn)
        ratios[str(turn)] = {law: outward(*divide(reading["rate_interval"],
                                    displaced["readings"][law]["rate_interval"]))
                             for law, reading in local["readings"].items()}
    require(all(v["exchange"][0] <= 1 <= v["exchange"][1] for v in ratios.values()) and
            ratios["1"]["electric_phase_control"][0] > max(1, ratios["-1"]["electric_phase_control"][1]),
            "Source reversal or reference control failed to discriminate")
    return {"release": archived["release"], "run": camera["run"], "manifest_sha256": camera["manifest_sha256"],
            "row26_source_receipt_sha256_lf": sha256(archive_bytes).hexdigest(),
            "retained_tagged_transfer": tagged_transfer(archived), "clock_charge_reference_stations": references,
            "independent_clock_approaches": {k: r for k, (r, _) in zip(STATIONS, routes, strict=True)},
            "shots_per_setting": SHOTS, "simultaneous_coverage_clock_banks": .99, "acquisitions": banks,
            "source_over_comparison_clock_frequency_intervals": ratios}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.write:
        RECEIPT.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    elif not matches(RECEIPT, result):
        raise SystemExit("Clock receipt differs")
    print("Verified source and comparison weak-stock clocks and tagged frequency transfer.")
