"""Measure the source-dependent local clock and current without a radial phase driver."""
import math

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model import cell, federation
from ...clock_readout import run_cli
from ...row_02.acquisition import histogram
from .instrument import (forecast_cap, geometry, lean_labels, meter, occupation, one_contact,
                         schedule, stationary, trace_sample)

N = 2**40
CAL = 2**44
LIMIT = 16384
SEEDS = (520031, 520032)
AGES = {1: 512, 20: 2**13, 80: 2**15, 320: 2**17}


def interval(count, n=N):
    """Invert Bernstein with variance <= p, reserving a common simultaneous 99% budget."""
    f = count/n
    l = math.log(2*LIMIT/.01)/n
    b, d = math.sqrt(2*l), 2*l/3
    x = (max(0., math.sqrt(b*b+4*max(0., f-d))-b)/2)**2
    y = ((math.sqrt(b*b+4*(f+d))+b)/2)**2
    return [max(0., x-1e-14), min(1., y+1e-14)]


def sub(a, b):
    return [a[0]-b[1], a[1]-b[0]]


def scale(a, t):
    return sorted([a[0]*t, a[1]*t])


def normalize(a, gain):
    if gain[0] <= 0:
        raise ArithmeticError("no resolved native clock gain")
    q = [x/y for x in a for y in gain]
    return [min(q), max(q)]


def fit(intervals, radii):
    a, b, c = radii
    w = (1/c - 1/b)/(1/a-1/b)
    one, two = scale(intervals[a], w), scale(intervals[b], 1-w)
    forecast = np.add(one, two).tolist()
    margin = sub(intervals[c], forecast)
    return {"radii": radii, "forecast": forecast, "held_minus_forecast": margin,
            "compatible": bool(margin[0] <= 0 <= margin[1])}


def primitives(rng):
    raw, bias, leaks = {}, 0., 0.
    for first, last in cell().seams:
        for edge in ((first, last), (last, first)):
            settings = {}
            for a, b in np.ndindex(2, 2):
                arms = {}
                for reader in ("retained", "delivered", "ordered_reset"):
                    probs = one_contact(edge, a, b, reader)
                    bank = np.array(histogram(rng, probs, CAL)["draws"])
                    arms[reader] = bank.tolist()
                    if reader != "retained":
                        continue
                    tags = bank.sum(axis=0)
                    supported = [2*a+b] if a == b else [1, 2]
                    leak = interval(CAL - int(tags[supported].sum()), CAL)[1]
                    leaks = max(leaks, leak)
                    if a != b:
                        lo, hi = interval(int(tags[2*b+a]), CAL)
                        bias = max(bias, .5-lo, hi-.5)
                settings[str((a, b))] = arms
            raw[str(edge)] = settings
    return raw, bias, leaks


def clock_calibration(rng):
    raw, gains = {}, []
    for a, b in cell().seams:
        for edge in ((a, b), (b, a)):
            by_tag = [histogram(rng, p[0], CAL)["draws"] for p in meter(edge)]
            gain = sub(interval(by_tag[1][1], CAL), interval(by_tag[0][1], CAL))
            raw[str(edge)] = {"X_dark_slot_1_by_tag": by_tag, "gain_99": gain}
            gains.append(gain)
    return raw, [min(r[0] for r in gains), max(r[1] for r in gains)]


def read_meter(p, rng):
    unmarked, marked = meter((0, 1))
    # The 60 independently tested internal-edge meters use a common dot product
    # and turn angle; consequently their complete X bank is the same.
    q = (1-p)*unmarked[0] + p*marked[0]
    clock_counts = histogram(rng, q, N)["draws"]
    tags = histogram(rng, [1-p, p], N)["draws"]
    return {"X": clock_counts, "sector": tags}


def voltage(signal, reference, gain, weight):
    clock_delta = sub(interval(signal["X"][1]), interval(reference["X"][1]))
    tag_delta = sub(interval(signal["sector"][1]), interval(reference["sector"][1]))
    return {"clock_99": scale(normalize(clock_delta, gain), weight),
            "sector_99": scale(tag_delta, weight)}


def current(p, reference, board, rounds, groups, rng):
    rows, loads = [], np.zeros((board.n, 2))
    for a, b in board.seams:
        banks = []
        for prior in (p, reference):
            values = np.array([prior[a]/2, prior[b]/2])
            banks.append(histogram(rng, [*values, 1-values.sum()], N)["draws"])
        flows = [sub(interval(z[0]), interval(z[1])) for z in banks]
        # One conditioned contact at a random age; each edge occurs once per menu.
        flow = scale(sub(*flows), rounds/groups)
        loads[a] += flow
        loads[b] += scale(flow, -1)
        rows.append({"edge": [a, b], "source_blank_forward_backward_hold": banks, "outward_flux_99": flow})
    return rows, loads.tolist()


def alternative_outputs(board, gain, rng):
    """Repeat the cell voltmeter when the sign is kept but another output register is read."""
    rounds = AGES[1]
    source = np.zeros(board.n)
    source[0] = 1
    inputs = np.column_stack((source, np.full(board.n, 1/board.n)))
    controls = {}
    for arm in ("delivered", "ordered_reset"):
        transition = np.eye(board.n)
        for a, b in board.seams:
            for i, j, pair in ((a, b, (1, 0)), (b, a, (0, 1))):
                word = 1 if i == a else 2
                prob = one_contact((a, b), *pair, arm)[:, word].sum()/len(board.seams)
                transition[j, i] += prob
                transition[i, i] -= prob
        p = inputs.copy()
        integrated = np.zeros_like(p)
        for _ in range(rounds):
            integrated += p
            p = transition @ p
        values = []
        for own, blank in integrated/rounds:
            sig, ref = read_meter(own, rng), read_meter(blank, rng)
            values.append({"source": sig, "uniform_start": ref,
                           **voltage(sig, ref, gain, rounds/(2*len(board.seams)))})
        controls[arm] = values
    return controls


def acquire(board, rng, source_cols, p, endpoints, stationary_data, groups, gain, delta):
    distances = geometry(board)
    dmax = int(distances.max())
    rounds, colours = AGES[board.cells], len(groups)
    weight = rounds/(2*colours)
    blank = np.full(board.n, 1/board.n)
    cell_board = board.cells == 1
    panels = {}
    for i, src in enumerate(source_cols):
        stationary_column, solve_error = stationary_data[i]
        sets = {f"shell_{r}": np.flatnonzero(distances == r) for r in range(dmax+1)}
        if cell_board:
            sets.update({f"vertex_{j}": [j] for j in range(board.n)})
        reads, intervals = {}, {}
        for label, members in sets.items():
            sig, ref = [read_meter(np.mean(v[members]), rng) for v in (p[:, i], blank)]
            result = voltage(sig, ref, gain, weight)
            pred = float(stationary_column[members].mean())
            finite = float((p[members, i].mean() - 1/board.n)*weight)
            if not all(v[0] <= finite <= v[1] for v in result.values()):
                raise ArithmeticError(f"unresolved local Green read {board.name} {src} {label}")
            reads[label] = {"source": sig, "uniform": ref, **result,
                            "finite_prediction": finite, "stationary_prediction": pred}
            if label.startswith("shell_"):
                intervals[int(label[6:])] = result["clock_99"]
        near = fit(intervals, [1, 2, 3])
        if cell_board:
            far = near
        else:
            start = dmax//4
            far = fit(intervals, [start, round(3*dmax/8), 2*start])
        radius_rows = {"near_hop_fit": near, "far_hop_fit": far}
        if cell_board and src == 0:
            rods = law.port_vectors()[0]
            r = [float(np.linalg.norm(rods[0]-rods[np.flatnonzero(distances == k)[0]]) /
                       np.linalg.norm(rods[0]-rods[1])) for k in (1, 2, 3)]
            radius_rows["near_chord_fit"] = fit(dict(zip(r, (intervals[j] for j in (1, 2, 3)), strict=True)), r)
        record = {"reads": reads, **radius_rows, "stationary_solve_error_cap": solve_error,
                  "max_finite_minus_stationary": float(np.max(abs(weight*(p[:, i]-blank) - stationary_column)))}
        if cell_board:
            currents, outflow = current(p[:, i], blank, board, rounds, colours, rng)
            endpoint = histogram(rng, endpoints[:, i], N)["draws"]
            for j, bounds in enumerate(outflow):
                expected = float(src == j)-endpoints[j, i]
                if not bounds[0] <= expected <= bounds[1]:
                    raise ArithmeticError("measured edge currents miss the steady load")
            for row in currents:
                a, b = row["edge"]
                expected = sub(reads[f"vertex_{a}"]["clock_99"], reads[f"vertex_{b}"]["clock_99"])
                difference = sub(row["outward_flux_99"], expected)
                if not difference[0] <= 0 <= difference[1]:
                    raise ArithmeticError("a held clock gradient misses the independent current")
            record.update(contacts=currents, net_outflow_99=outflow, final_marker_counts=endpoint,
                          all_clock_gradients_compatible=True)
        panels[str(src)] = record
    summary = panels["0"]
    return {"cells": board.cells, "edges": len(board.seams), "colors_or_single_edges": colours,
            "ages": rounds, "hop_eccentricity": dmax, "panels": panels,
            "region_boundary_counts": [sum((distances[a] <= r) != (distances[b] <= r) for a, b in board.seams)
                                       for r in range(dmax+1)],
            "cell_empirical_kernel_voltage_allowance": (weight*(rounds-1)*delta/2 if cell_board else None),
            "summary": {"far_hop_fit": summary["far_hop_fit"], "near_hop_fit": summary["near_hop_fit"],
                        "max_truncation_observed": summary["max_finite_minus_stationary"]}}


def run():
    """A one-marker source and its local, clocked potential after ordinary SWAP comparisons."""
    boards = [cell(), *(federation(i) for i in range(3))]
    plans = []
    for b in boards:
        groups = schedule(b)
        src = [0, int(np.argmax(geometry(b)))] if b.cells == 1 else [0]
        p, end = occupation(b, src, AGES[b.cells], groups)
        predictions = []
        for s in src:
            v, residual = stationary(b, s)
            predictions.append((v, forecast_cap(b, geometry(b), v, residual)))
        plans.append((src, p, end, predictions, groups))
    labs, summary = [], []
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        contacts, bias, leak = primitives(rng)
        calibration, gain = clock_calibration(rng)
        # One marker: 5 of 30 selected edges touch it. All edges have their
        # separately measured bound for producing an unexpected total tag count.
        delta = 5/30*bias + leak
        records = [acquire(b, rng, *plan, gain, delta) for b, plan in zip(boards, plans, strict=True)]
        cell_control = alternative_outputs(boards[0], gain, rng)
        traces = [trace_sample(boards[0], plans[0][-1], rng) for _ in range(3)]
        labs.append({"seed": seed, "comparison_sign_by_output_tags": contacts, "one_contact_errors": [bias, leak],
                     "native_clock_calibration": calibration, "common_dark_gain_99": gain,
                     "boards": records, "changed_output_cell_clocks": cell_control,
                     "illustrative_cell_traces": traces})
        summary.append({"seed": seed, "native_gain": gain, "cell_single_contact_tv_upper": delta,
                        "cell_voltage_calibration_allowance": records[0]["cell_empirical_kernel_voltage_allowance"],
                        "boards": [r["summary"] for r in records]})
    return {"schema": "mv.openwave.20.retained_green.v1", "law": law.NAME, "shots": N,
            "calibration_shots": CAL, "finite_icell_to_lean_port": lean_labels(boards[0]),
            "confidence_family": LIMIT, "summary": summary, "labs": labs}


if __name__ == "__main__":
    run_cli(__file__, run)
