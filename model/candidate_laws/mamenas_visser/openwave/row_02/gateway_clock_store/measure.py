"""Read a cold store fed by the actual archived gateway arrival."""

import argparse
from functools import cache
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ...clock_readout import angle_read, signed_error
from ...row_09.__main__ import frame
from ..charged_gateway_phase import measure as gateway
from ..charged_phase_transfer import measure as phase

HERE = Path(__file__).resolve().parent
BANK = 2**27
CAL = 2**25
FAMILY = 2**16
SEEDS = (223831, 223843)
ARMS = ("retained", "source_only", "location_first", "fresh_store")
TOL = 2e-12
RUNGS = np.arange(3)


@cache
def store_edge(port):
    seams = [edge for edge in gateway.recoil.law.LABELLING if port in edge]
    return min(seams, key=lambda edge: next(p for p in edge if p != port))


@cache
def clock(edge):
    modes = frame(edge, 1)
    turn = gateway.endpoint_turns(edge, "-")[1]
    effective = modes.conj().T @ turn @ modes
    values = np.diag(effective)
    np.testing.assert_allclose(effective, np.diag(values), atol=TOL, rtol=0)
    order = np.argsort(-np.angle(values))
    modes = modes[:, order]
    values = values[order]
    relatives = values[1:] * values[:-1].conj()
    gaps = -np.angle(relatives)
    assert np.all(gaps > 0)
    np.testing.assert_allclose(gaps, gaps[0], atol=TOL, rtol=0)
    return modes, turn, relatives


def calibrate(edge, rng):
    modes, _, relatives = clock(edge)
    result = {}
    for port in edge:
        ramsey = []
        for z in relatives:
            banks = {key: {"draws": phase.bank(rng, [(1+value)/2, (1-value)/2], CAL).tolist()}
                     for key, value in (("X", z.real), ("Y", z.imag))}
            lo, hi = angle_read(banks, FAMILY)
            assert 0 < -hi <= -np.angle(z) <= -lo
            ramsey.append({"quadratures": banks, "gap_99": [-hi, -lo]})
        standards = [phase.bank(rng, abs(modes.conj().T @ ket)**2, CAL).tolist() for ket in modes.T]
        assert standards == (CAL * np.eye(3, dtype=int)).tolist()
        result[str(port)] = {"ramsey": ramsey, "line_standards": standards}
    return result


def cold_store(mark, modes, turn, fresh):
    """Two signed contact branches with source and receiving level records."""
    projected = modes.conj().T @ mark
    populations = abs(projected)**2
    initial = np.outer(mark, modes[:, 0])
    instrument = []
    for sign, rotation in ((1, np.eye(3)), (-1, turn)):
        if fresh:
            share = (populations.sum() + sign * populations[0]) / 2
            wave = initial * np.sqrt(max(0., share / populations.sum())) if populations.sum() else initial
        else:
            wave = (initial + sign * initial.T) / 2
        after = rotation @ wave @ rotation.T
        instrument.append(abs(modes.conj().T @ after @ modes.conj())**2)
    table = np.array(instrument)
    predicted = np.zeros_like(table)
    if fresh:
        for i, sign in enumerate((1, -1)):
            mass = populations.sum()
            if mass:
                predicted[i, :, 0] = populations * (mass + sign * populations[0]) / (2 * mass)
    else:
        predicted[0, 0, 0] = populations[0]
        predicted[:, 1:, 0] = populations[1:] / 4
        predicted[:, 0, 1:] = populations[1:] / 4
    np.testing.assert_allclose(table, predicted, atol=TOL, rtol=0)
    for j in RUNGS:
        np.testing.assert_allclose(sum(table[:, a, j-a].sum() for a in range(j+1)),
                                   populations[j], atol=TOL, rtol=0)
    return table


def make_law(setup, theta, arm):
    u, v, host, _, first, _, hops, gate = setup
    edge = store_edge(gate["peer_port"])
    modes, turn, _ = clock(edge)
    route_arm = "location_first" if arm == "location_first" else "retained"
    history = []
    weights = []
    for event, missed, mark, _ in gateway.transport_branches(u, v, host, theta, first, hops, route_arm):
        history.append(event)
        if mark is None:
            weights.append(np.array([missed]))
        elif arm == "source_only":
            weights.append(abs(modes.conj().T @ mark)**2)
        else:
            weights.append(cold_store(mark, modes, turn, arm == "fresh_store").ravel())
    flat = np.concatenate(weights)
    np.testing.assert_allclose(flat.sum(), 1, atol=TOL, rtol=0)
    return history, flat, [len(row) for row in weights]


def read(frequencies, history, widths, source_only):
    far = 0.
    signed_sum = 0.
    total = 0.
    offset = 0
    for (_, first, _, event), size in zip(history, widths, strict=True):
        chunk = frequencies[offset:offset+size]
        offset += size
        if event != "arrival":
            continue
        if source_only:
            values = chunk
        else:
            values = chunk.reshape(2, 3, 3).sum(axis=(0, 1))
        far += chunk.sum()
        energy = float(values @ RUNGS)
        signed_sum += energy if first == "+" else -energy
        total += energy
    return float(far), float(signed_sum / far), float(total / far)


def collect(laws, rng, arm):
    data = []
    exact = []
    for history, probabilities, widths in laws:
        source_only = arm == "source_only"
        counts = phase.bank(rng, probabilities, BANK)
        n, signed, unsigned = read(counts, history, widths, source_only)
        p, expect, unweighted = read(probabilities, history, widths, source_only)
        radius = 2 * signed_error(int(n), FAMILY)
        assert abs(signed - expect) < radius and abs(unsigned - unweighted) < radius
        exact.append((p, expect, unweighted))
        data.append({"counts": counts.tolist(), "arrival_count": int(n), "signed_rungs": signed,
                     "pooled_rungs": unsigned, "radius_99": radius})
    np.testing.assert_allclose(exact[0][0], exact[1][0], atol=TOL, rtol=0)
    np.testing.assert_allclose(exact[0][1], -exact[1][1], atol=TOL, rtol=0)
    np.testing.assert_allclose(exact[0][2], exact[1][2], atol=TOL, rtol=0)
    return {"history": history, "widths": widths, "phase_banks": data}, exact


def contrasts(bank):
    a, b = bank["phase_banks"]
    return (a["signed_rungs"] - b["signed_rungs"], a["pooled_rungs"] - b["pooled_rungs"],
            a["radius_99"] + b["radius_99"])


def run():
    source = gzip.decompress((phase.DONOR_PACKAGE / "sources.json.gz").read_bytes())
    routes = (gateway.HERE / "gateway_sources.json.gz").read_bytes()
    earlier = (gateway.HERE / "records.json.gz").read_bytes()
    check = json.loads(gzip.decompress(earlier))
    assert sha256(source).hexdigest() == phase.EXCERPT
    assert check["routes_sha256"] == sha256(routes).hexdigest()
    entries = {tuple(row["source"]): row for row in json.loads(gzip.decompress(routes))["routes"]}
    donors = []
    labs = [[np.random.default_rng(s) for s in np.random.SeedSequence(seed).spawn(2)] for seed in SEEDS]
    calibration = [{}, {}]
    resolved = 0
    largest = 0.
    halves = 0.
    variation = 0.
    for level, windows in json.loads(source)["levels"].items():
        for window in windows:
            for donor in window["donors"]:
                port = gateway.recoil.sphere.clock.rest.sphere.first_word(donor).index(1)
                key = (level, donor["cell"], port)
                row = {"source": key}
                selected = entries[key]
                if selected["selected_slot"] is None:
                    donors.append({**row, "protocol_refusal": "no_clear_peer"})
                    continue
                setup = gateway.route_setup(donor, selected)
                gate = setup[-1]
                edge = store_edge(gate["peer_port"])
                row.update(peer_cell=gate["peer_cell"], store_seam=edge, stations=[])
                laws = {arm: [make_law(setup, theta, arm) for theta in (1j, -1j)] for arm in ARMS}
                signs = []
                for i, (standard_rng, rng) in enumerate(labs):
                    key_edge = "/".join(map(str, edge))
                    if key_edge not in calibration[i]:
                        calibration[i][key_edge] = calibrate(edge, standard_rng)
                    collected = {}
                    exact = {}
                    for arm in ARMS:
                        collected[arm], exact[arm] = collect(laws[arm], rng, arm)
                        np.testing.assert_allclose([entry[0] for entry in exact[arm]], 2.**(-1-len(setup[-2])),
                                                   atol=TOL, rtol=0)
                    src, pooled, src_e = contrasts(collected["source_only"])
                    dst, unsigned, dst_e = contrasts(collected["retained"])
                    assert abs(dst - src / 2) <= dst_e + src_e / 2
                    assert abs(unsigned) <= dst_e and abs(pooled) <= src_e
                    np.testing.assert_allclose(np.array(exact["source_only"])[:, 1:] / 2,
                                               np.array(exact["retained"])[:, 1:], atol=TOL, rtol=0)
                    for control in ("location_first", "fresh_store"):
                        y, z, err = contrasts(collected[control])
                        assert max(abs(y), abs(z)) <= err
                        np.testing.assert_allclose(np.array(exact[control])[:, 1], 0, atol=TOL, rtol=0)
                    record = calibration[i][key_edge]
                    gap_lo = min(r["gap_99"][0] for reading in record.values() for r in reading["ramsey"])
                    gap_hi = max(r["gap_99"][1] for reading in record.values() for r in reading["ramsey"])
                    bounds = sorted(g * x for g in (gap_lo, gap_hi) for x in (dst-dst_e, dst+dst_e))
                    row["stations"].append({"arms": collected, "store_difference_rungs": dst,
                                            "store_difference_clock_99": [bounds[0], bounds[-1]]})
                    largest = max(largest, abs(dst))
                    halves = max(halves, abs(dst-src/2))
                    variation = max(variation, abs(unsigned))
                    signs.append((dst > dst_e) - (dst < -dst_e))
                resolved += signs[0] == signs[1] != 0
                donors.append(row)
    assert 2 * len(donors) * len(ARMS) * 2 * 2 + 2 * 30 * 2 * 4 <= FAMILY
    return {"routes_sha256": sha256(routes).hexdigest(), "earlier_phase_sha256": sha256(earlier).hexdigest(),
            "design_sha256": sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(),
            "bank": BANK, "calibration_bank": CAL, "seeds": SEEDS, "calibrations": calibration,
            "summary": {"admitted": sum("stations" in row for row in donors),
                        "jointly_resolved": resolved, "max_difference_rungs": round(largest, 12),
                        "max_half_source_residual": round(halves, 12),
                        "max_pooled_difference_rungs": round(variation, 12)},
            "donors": donors}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = run()
    raw = gateway.held.encoded(data)
    path = HERE / "records.json.gz"
    if args.write:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    elif gzip.decompress(path.read_bytes()) != raw:
        raise SystemExit("Gateway energy detector records differ")
    print(json.dumps(data["summary"], indent=2))


if __name__ == "__main__":
    main()
