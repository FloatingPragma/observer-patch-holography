"""Compare the residual exit fringe with native continuation of the measured position bias."""

import argparse
from functools import cache
import gzip
from hashlib import sha256
import json
from math import cos, sqrt
from pathlib import Path

import numpy as np

from ...clock_readout import signed_error
from ..charged_gateway_phase import measure as gateway
from ..charged_phase_transfer import measure as phase
from ..gateway_exit_fringe import measure as exit_fringe

HERE = Path(__file__).resolve().parent
BANK = 2**27
FAMILY = 2**16
SEEDS = (224719, 224737)
TOL = 2e-12
ECHO = {"positive": (1j, 1, False), "negative": (-1j, 1, False),
        "late_quadrature": (1j, 1j, False), "copy_exit": (1j, 1, True),
        "zero_exit": (1, 1, False)}
FORWARD = ("defer", "copy_exit_forward", "ordinary")
MARK = (slice(3, 6), slice(0, 3))
CLEAR = (slice(0, 3), slice(3, 6))


def after_exit(mark, clear, edge, z):
    pair = np.zeros((6, 6), complex)
    pair[MARK] = np.outer(mark, clear)
    turned = exit_fringe.exchange(pair)
    rotated = gateway.endpoint_turns(edge, "-")[1]
    turned[CLEAR] = z * (turned[CLEAR] @ rotated.T)
    result = exit_fringe.exchange(turned)
    mass = np.vdot(mark, mark).real
    coherence = np.vdot(mark, rotated @ mark)
    np.testing.assert_allclose(exit_fringe.read_sites(result),
                               [(mass-(z*coherence).real)/2, (mass+(z*coherence).real)/2], atol=TOL, rtol=0)
    return result, z * coherence


def path_blocks(pair, copy):
    if not copy:
        return [(0, pair)]
    branches = []
    for i, block in enumerate((MARK, CLEAR), start=1):
        flagged = np.zeros_like(pair)
        flagged[block] = pair[block]
        branches.append((i, flagged))
    return branches


def echo(pair, theta, copy, target):
    result = np.zeros((3, 2, 3))
    for flag, wave in path_blocks(pair, copy):
        plated = wave.copy()
        plated[CLEAR] *= theta
        for j, sign in enumerate((1, -1)):
            branch = (plated + sign * plated.T) / 2
            result[flag, j, 1:] = exit_fringe.read_sites(branch)
            np.testing.assert_allclose(result[flag, j, 1], result[flag, j, 2], atol=TOL, rtol=0)
    signal = result[:, 0].sum() - result[:, 1].sum()
    np.testing.assert_allclose(signal, 0 if copy else theta.real * target.imag, atol=TOL, rtol=0)
    np.testing.assert_allclose(result.sum(), np.vdot(pair, pair).real, atol=TOL, rtol=0)
    return result


@cache
def full_turn(edge, sign):
    clear, marked = gateway.endpoint_turns(edge, sign)
    matrix = np.zeros((6, 6))
    matrix[:3, :3] = clear.real
    matrix[3:, 3:] = marked.real
    return matrix


def onward(pair, host, edge, arm):
    result = np.zeros((3, 2, 4))
    for flag, wave in path_blocks(pair, arm == "copy_exit_forward"):
        stock = np.einsum("ab,c->abc", wave, np.r_[host, np.zeros(3)])
        exchanged = stock.swapaxes(1, 2)
        for j, sign in enumerate((1, -1)):
            if arm == "ordinary":
                # Independent fresh comparison. The same-sector overlap of the
                # B marginal with the clear pointer is the SWAP mean.
                b_clear = wave[3:, :3] @ host.conj()
                mass = np.vdot(stock, stock).real
                overlap = np.vdot(b_clear, b_clear).real
                fraction = (mass + sign * overlap)/(2*mass) if mass else 0
                branch = stock * sqrt(max(0., fraction))
            else:
                branch = (stock + sign * exchanged) / 2
            turn = full_turn(edge, "+" if sign == 1 else "-")
            turned = np.einsum("ab,cd,xbd->xac", turn, turn, branch, optimize=True)
            for site in range(3):
                selected = [slice(0, 3)] * 3
                selected[site] = slice(3, 6)
                event = turned[tuple(selected)]
                result[flag, j, site+1] = np.vdot(event, event).real
    a, b = exit_fringe.read_sites(pair)
    expected = [a, b, 0.] if arm == "ordinary" else [a, b/2, b/2]
    np.testing.assert_allclose(result.sum(axis=(0,1))[1:], expected, atol=TOL, rtol=0)
    np.testing.assert_allclose(result.sum(), np.vdot(pair, pair).real, atol=TOL, rtol=0)
    return result


def choose_next(peer, start, previous):
    word = gateway.recoil.sphere.clock.rest.sphere.first_word(peer)
    options = sorted(next(p for p in edge if p != start)
                     for edge in gateway.recoil.law.LABELLING if start in edge)
    return next((p for p in options if p != previous and word[p] == 0), None)


def make_laws(setup, host, edge, onward_host, forward_edge):
    u, v, blank, _, first, _, hops, _ = setup
    banks = []
    for angle in (1j, -1j):
        history = []
        laws = {key: [] for key in (*ECHO, *(FORWARD if onward_host is not None else ()))}
        for event, missed, mark, _ in gateway.transport_branches(u, v, blank, angle, first, hops, "retained"):
            history.append(event)
            if mark is None:
                for label, values in laws.items():
                    data = np.zeros((3, 2, 3 if label in ECHO else 4))
                    data[0, 0, 0] = missed
                    values.append(data)
                continue
            outputs = {z: after_exit(mark, host, edge, z) for z in (1j, -1j, 1)}
            for label, (z, theta, copy) in ECHO.items():
                pair, target = outputs[z]
                laws[label].append(echo(pair, theta, copy, target))
            if onward_host is not None:
                pair = outputs[1j][0]
                for label in FORWARD:
                    laws[label].append(onward(pair, onward_host, forward_edge, label))
        arrays = {key: np.array(value) for key, value in laws.items()}
        for values in arrays.values():
            np.testing.assert_allclose(values.sum(), 1, atol=TOL, rtol=0)
        banks.append((history, arrays))
    assert banks[0][0] == banks[1][0]
    return banks


def reading(counts, history, label):
    far = np.array([event[-1] == "arrival" for event in history])
    sign = np.array([1 if event[1] == "+" else -1 for event in history])[far]
    data = counts[far]
    total = data.sum()
    if label in ECHO:
        value = data[:, :, 0].sum(axis=(1,2)) - data[:, :, 1].sum(axis=(1,2))
    else:
        value = data[..., 3].sum(axis=(1,2))
    return float(value.sum()/total), float(sign@value/total), total


def acquire(rng, history, law, label):
    counts = phase.bank(rng, law, BANK)
    unweighted, weighted, n = reading(counts, history, label)
    exact, signed, _ = reading(law, history, label)
    error = signed_error(int(n), FAMILY)
    assert abs(unweighted-exact) <= error and abs(weighted-signed) <= error
    if label == "copy_exit_forward":
        for first in gateway.SIGNS:
            eligible = [i for i, event in enumerate(history) if event[1] == first and event[-1] == "arrival"]
            rows = counts[eligible, 2]
            enrolled = rows.sum()
            assert enrolled > 0
            assert abs(rows[...,3].sum()/enrolled - .5) <= signed_error(int(enrolled), FAMILY)/2
    return {"counts": counts.tolist(), "mean": unweighted, "signed_mean": weighted,
            "far": int(n), "radius_99": error}


def contrast(rows, name):
    left, right = rows
    return left[name] - right[name], left["radius_99"] + right["radius_99"]


def compare(rng, banks, earlier, gap, forward):
    history = banks[0][0]
    records = {label: [acquire(rng, history, bank[label], label) for _, bank in banks]
               for label in banks[0][1]}
    visible = min(*(row["mean"]-row["radius_99"] for row in records["positive"]),
                  *(-row["mean"]-row["radius_99"] for row in records["negative"]))
    for label in ("late_quadrature", "copy_exit"):
        assert all(abs(row["mean"]) <= row["radius_99"] for row in records[label])
    bright_source = []
    arrivals = [j for j, event in enumerate(history) if event[-1] == "arrival"]
    for source_lines in earlier["source_lines"]:
        mid = np.asarray(source_lines["counts"])[arrivals, 1].sum()/source_lines["far"]
        error = source_lines["radius_99"]/4
        midpoint = cos(sum(gap)/2)*(1-mid) + mid
        low = cos(gap[1])*(1-max(0., mid-error)) + max(0., mid-error)
        high = cos(gap[0])*(1-min(1., mid+error)) + min(1., mid+error)
        bright_source.append((midpoint, low, high))
    residual = 0.
    for row, (forecast, low, high) in zip(records["positive"], bright_source, strict=True):
        assert row["mean"] + row["radius_99"] >= low and row["mean"] - row["radius_99"] <= high
        residual = max(residual, abs(row["mean"]-forecast))
    old, old_err = contrast(earlier["exit_positions"]["plus_quadrature"], "weighted")
    sign, sign_err = contrast(records["zero_exit"], "signed_mean")
    assert abs(sign + 2*old) <= sign_err + 2*old_err
    carried = None
    if forward:
        move, move_err = contrast(records["defer"], "signed_mean")
        read, read_err = contrast(records["copy_exit_forward"], "signed_mean")
        assert abs(move-old/2) <= move_err + old_err/2
        assert abs(read-old/2) <= read_err + old_err/2
        assert all(row["mean"] == 0 for row in records["ordinary"])
        carried = abs(move-old/2)
    return {"settings": records, "bright_forecast": bright_source, "sign_prediction": -2*old,
            "forward_prediction": old/2 if forward else None}, visible, residual, carried


def run():
    formation = gzip.decompress((phase.DONOR_PACKAGE / "sources.json.gz").read_bytes())
    routes = (gateway.HERE / "gateway_sources.json.gz").read_bytes()
    previous = (exit_fringe.HERE / "records.json.gz").read_bytes()
    assert sha256(formation).hexdigest() == phase.EXCERPT
    ledger = json.loads(gzip.decompress(previous))
    assert sha256(routes).hexdigest() == ledger["routes_sha256"]
    samples = {tuple(row["source"]): row for row in json.loads(gzip.decompress(routes))["routes"]}
    older = {tuple(row["source"]): row for row in ledger["donors"]}
    labs = [[np.random.default_rng(s) for s in np.random.SeedSequence(seed).spawn(2)] for seed in SEEDS]
    plates = [exit_fringe.path_plate(rng) for rng, _ in labs]
    donors = []
    min_visible = 1.
    max_residual = 0.
    max_carried = 0.
    followed = 0
    resolved = 0
    for level, windows in json.loads(formation)["levels"].items():
        for window in windows:
            for donor in window["donors"]:
                port = gateway.recoil.sphere.clock.rest.sphere.first_word(donor).index(1)
                key = (level, donor["cell"], port)
                before = older[key]
                row = {"source": key}
                if "refusal" in before:
                    donors.append({**row, "refusal": before["refusal"]})
                    continue
                route = samples[key]
                gate = route["gates"][route["selected_slot"]]
                peer = route["peer_excerpt"]
                source_port = gate["peer_port"]
                target = before["exit_port"]
                edge = tuple(before["exit_seam"])
                successor = choose_next(peer, target, source_port)
                forward = successor is not None
                followed += forward
                onward_host = gateway.material(peer, successor, 0) if forward else None
                forward_edge = tuple(sorted((target, successor))) if forward else None
                banks = make_laws(gateway.route_setup(donor, route), gateway.material(peer, target, 0),
                                  edge, onward_host, forward_edge)
                history = banks[0][0]
                assert json.loads(json.dumps(history)) == before["history"]
                key_edge = "/".join(map(str, edge))
                row.update(exit_seam=edge, onward_seam=forward_edge, history=history, stations=[])
                intervals = []
                for index, (_, rng) in enumerate(labs):
                    gap = exit_fringe.local_gap(ledger["clock_calibrations"][index][key_edge])
                    result, visible, residual, carried = compare(rng, banks, before["stations"][index], gap, forward)
                    row["stations"].append(result)
                    min_visible = min(min_visible, visible)
                    max_residual = max(max_residual, residual)
                    if carried is not None:
                        max_carried = max(max_carried, carried)
                        change, uncertainty = contrast(result["settings"]["defer"], "signed_mean")
                        intervals.append((change > uncertainty) - (change < -uncertainty))
                resolved += bool(intervals and intervals[0] == intervals[1] != 0)
                donors.append(row)
    assert len(donors) == 240
    assert len(donors) * 2 * (4*(len(ECHO)+len(FORWARD)) + 4) + 12 <= FAMILY
    return {"earlier_exit_sha256": sha256(previous).hexdigest(), "gateway_excerpts_sha256": sha256(routes).hexdigest(),
            "design_sha256": sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(), "shots": BANK,
            "seeds": SEEDS, "late_plate_calibration": plates,
            "summary": {"exit_eligible": sum("stations" in row for row in donors), "onward_eligible": followed,
                        "min_fringe_lower_99": round(min_visible, 12), "fringe_max_forecast_residual": round(max_residual, 12),
                        "resolved_onward_contrast": resolved,
                        "onward_max_forecast_residual": round(max_carried, 12)},
            "donors": donors}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    data = gateway.held.encoded(result)
    dest = HERE / "records.json.gz"
    if args.write:
        with dest.open("xb") as saved:
            saved.write(gzip.compress(data, mtime=0))
    elif gzip.decompress(dest.read_bytes()) != data:
        raise SystemExit("Gateway exit continuation records differ")
    print(json.dumps(result["summary"], indent=2))


if __name__ == "__main__":
    main()
