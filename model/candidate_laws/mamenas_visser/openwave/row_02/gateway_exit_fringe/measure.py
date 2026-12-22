"""Detect an archived gateway phase in a later endpoint charge record."""

import argparse
from functools import cache
import gzip
from hashlib import sha256
import json
from math import sin, sqrt
from pathlib import Path

import numpy as np

from ...clock_readout import signed_error
from ..charged_gateway_phase import measure as gateway
from ..charged_phase_transfer import measure as phase
from ..gateway_clock_store import measure as store

HERE = Path(__file__).resolve().parent
BANK = 2**28
FAMILY = 2**16
SEEDS = (224531, 224537)
TOL = 2e-12
SETTINGS = {"plus_quadrature": 1j, "minus_quadrature": -1j, "zero_phase": 1,
            "location_read": 1j, "idle_turn": 1j, "ordinary": 1}
PATH_RECORDS = ("unread", "departure", "receiver", "fresh_plus", "fresh_minus")
TERMINAL_RECORDS = ("did_not_reach_exit", "departure", "receiver")


def choose_exit(gate, peer):
    port = gate["peer_port"]
    word = gateway.recoil.sphere.clock.rest.sphere.first_word(peer)
    options = sorted(next(p for p in edge if p != port)
                     for edge in gateway.recoil.law.LABELLING if port in edge)
    clear = [p for p in options if word[p] == 0]
    return tuple((p, word[p]) for p in options), clear[0] if clear else None


def exchange(pair):
    return (pair - 1j * pair.T) / sqrt(2)


def read_sites(pair):
    return np.array([np.linalg.norm(pair[3:, :3])**2, np.linalg.norm(pair[:3, 3:])**2])


def exit_law(mark, clear, edge, setting):
    turn = gateway.endpoint_turns(edge, "-")[1]
    mass = float(np.vdot(mark, mark).real)
    pair = np.zeros((6, 6), dtype=complex)
    pair[3:, :3] = np.outer(mark, clear)
    weights = np.zeros((len(PATH_RECORDS), len(TERMINAL_RECORDS)))
    if setting == "ordinary":
        # The fresh comparator compares opposite material sectors. Its signs are fair.
        for index, sign in enumerate(gateway.SIGNS, start=3):
            host_turn, marked_turn = gateway.endpoint_turns(edge, sign)
            delivered = np.zeros_like(pair)
            delivered[3:, :3] = marked_turn @ pair[3:, :3] @ host_turn.T / sqrt(2)
            weights[index, 1:] = read_sites(delivered)
        np.testing.assert_allclose(weights[:, 2], 0, atol=TOL, rtol=0)
    else:
        split = exchange(pair)
        if setting != "idle_turn":
            split[:3, 3:] = split[:3, 3:] @ turn.T
        split[:3, 3:] *= SETTINGS[setting]
        if setting == "location_read":
            for index, block in enumerate(((slice(3, 6), slice(3)), (slice(3), slice(3, 6))), start=1):
                recorded = np.zeros_like(split)
                recorded[block] = split[block]
                weights[index, 1:] = read_sites(exchange(recorded))
            np.testing.assert_allclose(weights[1:3, 1:], mass / 4, atol=TOL, rtol=0)
        else:
            weights[0, 1:] = read_sites(exchange(split))
            coherence = mass if setting == "idle_turn" else np.vdot(mark, turn @ mark)
            predicted = (mass + (SETTINGS[setting] * coherence).real) / 2
            np.testing.assert_allclose(weights[0, 2], predicted, atol=TOL, rtol=0)
    np.testing.assert_allclose(weights.sum(), mass, atol=TOL, rtol=0)
    return weights


@cache
def clock_frame(edge):
    modes, _, relatives = store.clock(edge)
    return modes, -float(np.angle(relatives[0]))


def prepare_laws(setup, clear, edge):
    u, v, host, _, first, _, hops, _ = setup
    modes, gap = clock_frame(edge)
    result = []
    for angle in (1j, -1j):
        history = []
        orbital = []
        out = {key: [] for key in SETTINGS}
        for event, missed, mark, _ in gateway.transport_branches(u, v, host, angle, first, hops, "retained"):
            history.append(event)
            if mark is None:
                orbital.append([missed, 0., 0.])
                for rows in out.values():
                    weights = np.zeros((len(PATH_RECORDS), len(TERMINAL_RECORDS)))
                    weights[0, 0] = missed
                    rows.append(weights)
                continue
            line = abs(modes.conj().T @ mark)**2
            orbital.append(line)
            for key, rows in out.items():
                rows.append(exit_law(mark, clear, edge, key))
            # The independently chosen local eigenlines give a direct clock-rung forecast.
            prediction = (line.sum() + sin(gap) * (line[2] - line[0])) / 2
            np.testing.assert_allclose(out["plus_quadrature"][-1][0, 2], prediction, atol=TOL, rtol=0)
        result.append((history, np.array(orbital), {key: np.array(rows) for key, rows in out.items()}))
    return result


def summary_stat(table, history, orbital=False):
    at_site = np.array([key[-1] == "arrival" for key in history])
    signs = np.array([1 if key[1] == "+" else -1 for key in history])[at_site]
    kept = table[at_site]
    n = kept.sum()
    readings = kept @ np.arange(3) if orbital else kept[..., 2].sum(axis=1)
    return float(signs @ readings / n), float(readings.sum() / n), int(n) if n >= 1 else float(n)


def contrast(data):
    a, b = data
    return a["weighted"] - b["weighted"], a["pooled"] - b["pooled"], a["radius_99"] + b["radius_99"]


def acquire(rng, table, history, orbital=False):
    counts = phase.bank(rng, table, BANK)
    mean, pooled, n = summary_stat(counts, history, orbital)
    expect, other, _ = summary_stat(table, history, orbital)
    error = (2 if orbital else 1) * signed_error(n, FAMILY)
    assert abs(mean-expect) < error and abs(pooled-other) < error
    return {"counts": counts.tolist(), "weighted": mean, "pooled": pooled,
            "far": n, "radius_99": error}


def range_product(a, b):
    values = [x * y for x in a for y in b]
    return min(values), max(values)


def overlaps(value, error, interval):
    lo, hi = interval
    return value + error >= lo and value - error <= hi


def local_gap(calibration):
    intervals = [r["gap_99"] for row in calibration.values() for r in row["ramsey"]]
    return min(g[0] for g in intervals), max(g[1] for g in intervals)


def path_plate(rng):
    readings = {}
    for label, z in SETTINGS.items():
        if label in ("location_read", "idle_turn", "ordinary"):
            continue
        values = {}
        for axis, mean in (("X", z.real), ("Y", z.imag)):
            counts = phase.bank(rng, [(1+mean)/2, (1-mean)/2], store.CAL).tolist()
            assert abs((counts[0]-counts[1])/store.CAL - mean) <= signed_error(store.CAL, FAMILY)
            values[axis] = counts
        readings[label] = values
    return readings


def run():
    source = gzip.decompress((phase.DONOR_PACKAGE / "sources.json.gz").read_bytes())
    route_raw = (gateway.HERE / "gateway_sources.json.gz").read_bytes()
    previous = (store.HERE / "records.json.gz").read_bytes()
    old = json.loads(gzip.decompress(previous))
    assert sha256(source).hexdigest() == phase.EXCERPT
    assert sha256(route_raw).hexdigest() == old["routes_sha256"]
    routes = {tuple(row["source"]): row for row in json.loads(gzip.decompress(route_raw))["routes"]}
    old_rows = {tuple(row["source"]): row for row in old["donors"]}
    labs = [[np.random.default_rng(s) for s in np.random.SeedSequence(seed).spawn(3)] for seed in SEEDS]
    clocks = [{}, {}]
    plates = [path_plate(std) for std, _, _ in labs]
    donors = []
    resolved = 0
    matched = 0
    largest = 0.
    unsigned_peak = 0.
    prediction_peak = 0.
    old_peak = 0.
    for level, windows in json.loads(source)["levels"].items():
        for window in windows:
            for donor in window["donors"]:
                port = gateway.recoil.sphere.clock.rest.sphere.first_word(donor).index(1)
                key = (level, donor["cell"], port)
                route = routes[key]
                row = {"source": key}
                if route["selected_slot"] is None:
                    donors.append({**row, "refusal": "no_gateway"})
                    continue
                gate = route["gates"][route["selected_slot"]]
                peer = route["peer_excerpt"]
                options, target = choose_exit(gate, peer)
                row.update(peer_cell=gate["peer_cell"], exit_candidates=options)
                if target is None:
                    donors.append({**row, "refusal": "no_archived_clear_exit"})
                    continue
                edge = tuple(sorted((gate["peer_port"], target)))
                key_edge = "/".join(map(str, edge))
                packed = prepare_laws(gateway.route_setup(donor, route), gateway.material(peer, target, 0), edge)
                a, b = packed
                assert a[0] == b[0]
                history = a[0]
                previous_row = old_rows[key]
                match = tuple(previous_row["store_seam"]) == edge
                matched += match
                for label in SETTINGS:
                    np.testing.assert_allclose(a[2][label].sum(axis=(1,2)), b[2][label].sum(axis=(1,2)), atol=TOL, rtol=0)
                    x, y = (summary_stat(row_[2][label], history) for row_ in packed)
                    np.testing.assert_allclose([x[1], x[2]], [y[1], y[2]], atol=TOL, rtol=0)
                    if label not in ("plus_quadrature", "minus_quadrature"):
                        np.testing.assert_allclose(a[2][label], b[2][label], atol=TOL, rtol=0)
                row.update(exit_port=target, exit_seam=edge, history=history, stations=[], matches_prior_store=match)
                signs = []
                for i, (std, source_rng, exit_rng) in enumerate(labs):
                    if key_edge not in clocks[i]:
                        clocks[i][key_edge] = store.calibrate(edge, std)
                    gaps = local_gap(clocks[i][key_edge])
                    coeff = tuple(sin(x)/2 for x in gaps)
                    rays = [acquire(source_rng, t[1], history, orbital=True) for t in packed]
                    arms = {label: [acquire(exit_rng, t[2][label], history) for t in packed] for label in SETTINGS}
                    src, _, src_error = contrast(rays)
                    plus, pooled, radius = contrast(arms["plus_quadrature"])
                    minus, other, opposite_radius = contrast(arms["minus_quadrature"])
                    measured_predict = range_product(coeff, (src-src_error, src+src_error))
                    assert overlaps(plus, radius, measured_predict)
                    assert overlaps(-minus, opposite_radius, measured_predict)
                    assert abs(pooled) <= radius and abs(other) <= opposite_radius
                    for label in ("zero_phase", "location_read", "idle_turn", "ordinary"):
                        control, pooled_control, error = contrast(arms[label])
                        assert abs(control) <= error and abs(pooled_control) <= error
                    from_store = None
                    if match:
                        before = previous_row["stations"][i]["arms"]["retained"]
                        delta, _, err = store.contrasts(before)
                        old_gap = local_gap(old["calibrations"][i][key_edge])
                        from_store = range_product(tuple(sin(x) for x in old_gap), (delta-err, delta+err))
                        assert overlaps(plus, radius, from_store)
                        old_peak = max(old_peak, abs(plus - (from_store[0]+from_store[1])/2))
                    row["stations"].append({"source_lines": rays, "exit_positions": arms,
                                            "exit_contrast_99": [plus-radius,plus+radius],
                                            "source_forecast_99": measured_predict,
                                            "matching_store_forecast_99": from_store})
                    largest = max(largest, abs(plus))
                    unsigned_peak = max(unsigned_peak, abs(pooled))
                    prediction_peak = max(prediction_peak, abs(plus - (measured_predict[0]+measured_predict[1])/2))
                    signs.append((plus > radius) - (plus < -radius))
                resolved += signs[0] == signs[1] != 0
                donors.append(row)
    assert 2 * len(donors) * (4 * (len(SETTINGS)+1)) + 2 * 30 * 2 * 6 <= FAMILY
    return {"design_sha256": sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(),
            "routes_sha256": sha256(route_raw).hexdigest(), "earlier_store_sha256": sha256(previous).hexdigest(),
            "seeds": SEEDS, "bank": BANK, "path_records": PATH_RECORDS, "terminal_records": TERMINAL_RECORDS,
            "phase_plates": plates, "clock_calibrations": clocks,
            "summary": {"eligible": sum("stations" in row for row in donors),
                        "resolved_both": resolved, "matching_store": matched,
                        "max_site_difference": round(largest, 12), "max_pooled_difference": round(unsigned_peak, 12),
                        "max_source_forecast_residual": round(prediction_peak, 12),
                        "max_store_forecast_residual": round(old_peak, 12)},
            "donors": donors}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    raw = gateway.held.encoded(result)
    path = HERE / "records.json.gz"
    if args.write:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    elif gzip.decompress(path.read_bytes()) != raw:
        raise SystemExit("Gateway position records differ")
    print(json.dumps(result["summary"], indent=2))


if __name__ == "__main__":
    main()
