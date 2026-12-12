"""Transport words whose responses can be read without an incident field calibration."""

import argparse
import hashlib
import json
import subprocess
import sys
from fractions import Fraction as F
from math import cos, gcd, lcm, pi, sin
from pathlib import Path

import networkx as nx

HERE = Path(__file__).resolve().parent
if not __debug__:
    raise RuntimeError("Run without -O for exact assertions.")
ROOT = HERE.parents[5]
sys.path.insert(0, str(ROOT))
from model.candidate_laws.reciprocal_seam.openwave.row_31.loop_phase import (
    loop_phase as lp,
)


def chart_from(data):
    faces = [[] for _ in data["corners"]]
    for i, (left, right) in enumerate(zip(data["left"], data["right"], strict=True)):
        if left != right:
            faces[left].append((i, 1))
            faces[right].append((i, -1))
    return lp.FieldChart(
        data["owners"], data["edges"], faces, [F(x, 6) for x in data["corners"]]
    )


def scale(d, q):
    return tuple(q * x for x in d)


def size(d):
    return int(sum(map(abs, d)))


def word(chart):
    """Cheapest integral compensation among elementary faces. Unit cost per signed edge."""
    candidates = []
    for f, area in enumerate(chart.area):
        if area > 1:
            continue
        column = chart.column(f)
        graph = nx.Graph([chart.seams[i] for i, sg in chart.faces[f]])
        if not nx.is_connected(graph) or set(dict(graph.degree).values()) != {2}:
            continue
        after, _ = chart.step(column, [F(0)] * chart.Fn)
        compensation = lp.neg(lp.add(column, after))
        m = lcm(*(x.denominator for x in compensation))
        d = tuple(map(int, scale(column, m)))
        mid = tuple(map(int, scale(compensation, m)))
        candidates.append((2 * size(d) + size(mid), f, m, d, mid))
    cost, f, m, d, mid = min(candidates)
    return {"eligible": len(candidates), "cost": cost, "face": f, "multiplier": m}, (
        d,
        mid,
        d,
    )


def track(chart, impulse):
    """Order the unit directed edges into closed walks."""
    g = nx.MultiDiGraph()
    for (a, b), w in zip(chart.seams, impulse, strict=True):
        if w:
            g.add_edges_from([(a, b) if w > 0 else (b, a)] * abs(w))
    walks = []
    for part in sorted(nx.weakly_connected_components(g), key=min):
        path = [
            a for a, b in nx.eulerian_circuit(g.subgraph(part).copy(), source=min(part))
        ]
        walks.append(path)
    return walks


def routing(chart, inputs):
    graph = nx.Graph(chart.seams)
    paths = [track(chart, d) for d in inputs]
    used = {v for walks in paths for p in walks for v in p}
    approaches = nx.multi_source_dijkstra_path(graph, sorted(used))
    # Shortest vacant feeders. Their internal vertices must avoid the other station.
    available = sorted((len(p), v) for v, p in approaches.items() if v not in used)
    stations = [v for n, v in available if n == 2][:3]
    assert len(stations) == 3
    routes = []
    for station in stations:
        free = graph.copy()
        free.remove_nodes_from(v for v in stations if v != station)
        approach = nx.single_source_shortest_path(free, station)
        rounds = []
        for walks in paths:
            route = [station]
            for cycle in walks:
                _, entry = min((len(approach[v]), v) for v in cycle if v in approach)
                i = cycle.index(entry)
                route.extend(approach[entry][1:])
                route.extend(cycle[i + 1 :] + cycle[: i + 1])
                route.extend(approach[entry][-2::-1])
            rounds.append(route)
        routes.append(rounds)
    return {"stations": stations, "routes": routes}


def native(args, request=None):
    cmd = ["node", str(HERE / "native.mjs"), "--archive", str(args.archive)]
    if args.ldc:
        cmd.extend(["--ldc", str(args.ldc)])
    if request is None:
        cmd.append("--chart")
    return json.loads(
        subprocess.check_output(cmd, input=json.dumps(request), text=True)
    )


def worklist():
    trials = {}
    for s in range(7):
        labels = [s, 5, 5]
        for name, signs in {
            "forward": [1, 1, 0],
            "reverse": [-1, 1, 0],
            "alone": [1, 0, 0],
            "idle": [0, 0, 0],
        }.items():
            trials[f"{s} {name}"] = [labels, signs]
    for direction in (1, -1):
        trials[f"two {direction}"] = [[5, 5, 5], [direction, 1, direction]]
    trials["omit return"] = [[5, 5, 5], [1, 0, 0], True]
    return trials


def full(sparse, n):
    out = [F(0)] * n
    for i, x in sparse:
        out[i] = F(x)
    return tuple(out)


def validate(chart, trial, row):
    """Audit all intermediate fields, including the open control."""
    assert row["labels"] == trial[0] and row["signs"] == trial[1]
    assert row["dropLast"] == (len(trial) > 2 and trial[2])
    ops = [(full(d, chart.S), t) for t, d in enumerate(row["kicks"])]
    E, b = chart.zero(), [F(0)] * chart.Fn
    for kick, t in ops:
        E = lp.add(E, kick)
        if t + 1 < len(ops):
            E, b = chart.step(E, b)
        seams, faces = row["after"][t]
        assert (E, tuple(b)) == (full(seams, chart.S), full(faces, chart.Fn))
    assert (any(E) or any(b)) == row["dropLast"]
    return ops


def fringe(chart, a, b):
    E, B = lp.net_word(chart, a, b)
    assert not any(E) and not any(B)
    # Contrast with an unrelated incident field and an arbitrary gradient added.
    incident = tuple(F((-1) ** i, 1 + i) for i in range(chart.S))
    gradient = tuple(F(i * i - j * j, 7) for i, j in chart.seams)
    phase = lp.phase_kappa(chart, chart.zero(), a, b)
    assert phase == lp.phase_kappa(chart, incident, a, b)
    assert phase == lp.phase_kappa_from_records(chart, incident, a, b, gradient)
    return phase / lp.KAPPA


def audit(chart, trip, results, trials):
    ops = {k: validate(chart, trials[k], r) for k, r in results.items()}
    coefficient = lp.H * lp.dot(trip[0], trip[1]) / (2 * lp.KAPPA)
    assert coefficient != 0
    records = []
    # Decode the phases before comparing to the raw transport increments.
    for s in range(7):
        odd = fringe(chart, ops[f"{s} reverse"], ops[f"{s} forward"])
        even = fringe(chart, ops[f"{s} idle"], ops[f"{s} alone"])
        records.append({"stock": s, "reverse_to_forward": odd, "idle_to_alone": even})
    weak = records[5]["reverse_to_forward"]
    assert weak != 0
    q = []
    for s, record in enumerate(records):
        record["in_weak_units"] = -record["reverse_to_forward"] / weak
        d, _ = ops[f"{s} alone"][0]
        charge = F(-lp.dot(d, trip[0]), lp.dot(trip[0], trip[0]))
        q.append(charge)
        record["seam_reading"] = charge
        assert record["idle_to_alone"] == coefficient * charge**2
    assert q[5] != 0
    for s, record in enumerate(records):
        assert record["in_weak_units"] == -q[s] / q[5]
    for name, (labels, signs, *open_word) in trials.items():
        total = sum(q[s] * sign for s, sign in zip(labels, signs, strict=True))
        assert ops[name] == [
            (scale(d, 0 if open_word and t == 2 else -total), t)
            for t, d in enumerate(trip)
        ]
    lower = records[5]["idle_to_alone"]
    odd_pair = fringe(chart, ops["two -1"], ops["two 1"])
    even_pair = fringe(chart, ops["5 idle"], ops["5 forward"])
    assert odd_pair == 2 * weak and even_pair == 4 * lower
    residual = results["omit return"]["after"][2]
    assert residual[0] and not residual[1]
    return {
        "radians_per_squared_raw_charge": coefficient,
        "signals": records,
        "two_lowers": {
            "odd_shared": odd_pair,
            "odd_separate_sum": 2 * weak,
            "even_shared": even_pair,
            "even_separate_sum": 2 * lower,
        },
        "missing_last_impulse_seams": residual[0],
        "checked_histories": len(trials),
        "complete_histories_restoring_all_stocks_and_field": len(trials) - 1,
        "native_exchange_calls": sum(row["swaps"] for row in results.values()),
    }


def overlap(trip, x):
    """Repeat a field-reset word with successive (signed) integer multiplicities."""
    zero = (0,) * len(trip[0])
    schedule = [zero] * (len(x) + 2)
    for i, c in enumerate(x):
        for t, w in enumerate(trip):
            schedule[t + i] = lp.add(schedule[t + i], scale(w, c))
    return schedule


def linear_trials():
    tests = {}
    for s in range(7):
        for name, signs in {
            "idle": [0, 0, 0],
            "signal": [1, 0, 0],
            "weak": [0, 1, 0],
            "both": [1, 1, 0],
            "reverse": [-1, 1, 0],
        }.items():
            tests[f"{s} {name}"] = [[s, 5, 5], signs]
    tests["two"] = [[5, 5, 5], [1, 1, 1]]
    tests["omit return"] = [[5, 5, 5], [1, 1, 0], True]
    return tests


def overlap_audit(chart, trip, args, charges):
    x, y = (2, 4, 5), (5, 4, 2)
    p, q = overlap(trip, x), overlap(trip, y)
    px, py = routing(chart, p), routing(chart, q)
    assert px["stations"] == py["stations"]
    routes = [px["routes"][0], py["routes"][1], px["routes"][2]]
    tests = linear_trials()
    req = {"routes": routes, "stations": px["stations"], "trials": list(tests.values())}
    results = dict(zip(tests, native(args, req), strict=True))
    ops = {k: validate(chart, tests[k], r) for k, r in results.items()}
    for name, (labels, signs, *drop) in tests.items():
        for t, (kick, _) in enumerate(ops[name]):
            expected = chart.zero()
            if not (drop and t == 4):
                for path, s, sign in zip((p, q, p), labels, signs, strict=True):
                    expected = lp.add(expected, scale(path[t], -sign * charges[s]))
            assert kick == expected
    records = []
    for s in range(7):
        idle = ops[f"{s} idle"]
        phases = {
            k: fringe(chart, idle, ops[f"{s} {k}"])
            for k in ("signal", "weak", "both", "reverse")
        }
        assert phases["signal"] == phases["weak"] == 0
        assert phases["both"] == -phases["reverse"] == 336 * charges[s] * charges[5]
        records.append(dict(stock=s, **phases))
    two = fringe(chart, ops["5 idle"], ops["two"])
    assert two == 2 * records[5]["both"]
    return {
        "signal": x,
        "weak": y,
        "stations": px["stations"],
        "route_lengths": [[len(p) - 1 for p in walks] for walks in routes],
        "checked_histories": len(tests),
        "native_exchange_calls": sum(row["swaps"] for row in results.values()),
        "fringes": records,
        "two_lowers": two,
        "programme_sha256": digest(req),
        "replay_sha256": digest(results),
        "missing_last_impulse_seams": results["omit return"]["after"][-1][0],
    }


def selection(weak_phase):
    """Controls on alternative electric columns. Radians are exact, margins are illustrative."""
    theta = float(weak_phase)
    tau = pi / 6
    rho = (1 - cos(tau)) / (1 - cos(theta))
    beta = (1 + rho * sin(theta) / sin(tau)) / 2
    assert 0 < rho < 1 and 0 < beta < 1

    def ph(t):
        return complex(cos(t), sin(t))

    weak_right = beta * ph(tau) + (1 - beta) * ph(-tau)
    assert abs((1 - rho + rho * ph(theta)) - weak_right) < 1e-13
    changes = []
    for c in (F(-3), F(0), F(1, 13), F(1, 2), F(1), F(2), F(3), F(13)):
        a, b = c.as_integer_ratio()
        # Weak detector and the material pulses stay fixed in all controls.
        colour_left = 1 - rho + rho * ph(-theta * float(c))
        gap = abs(colour_left - weak_right.conjugate())
        assert abs(gap - 2 * rho * abs(sin(theta * float(1 - c) / 2))) < 1e-11
        assert (gap < 1e-11) == (c == 1)
        changes.append(
            {
                "raw_colour": str(c),
                "components_with_pi_6": 12 // gcd(12, b - a),
                "weak_reads_per_colour_in_identity_component": abs(a)
                if a
                else "circle",
                "colour_reads_per_weak_in_identity_component": b,
                "colour_mixture_chord": round(gap, 10),
            }
        )
    return {
        "weak_determinant_radians": weak_phase,
        "gate_fraction": round(rho, 12),
        "positive_weak_pulse_fraction": round(beta, 12),
        "controls": changes,
    }


def digest(obj):
    return hashlib.sha256(
        json.dumps(obj, separators=(",", ":"), sort_keys=True).encode()
    ).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--ldc", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    src = native(args)
    chart = chart_from(src)
    choice, trip = word(chart)
    station_program = routing(chart, trip)
    trials = worklist()
    station_program["trials"] = list(trials.values())
    results = dict(zip(trials, native(args, station_program), strict=True))
    record = audit(chart, trip, results, trials)
    record["stations"] = station_program["stations"]
    record["route_lengths"] = [
        [len(p) - 1 for p in walks] for walks in station_program["routes"]
    ]
    record["replay_sha256"] = digest(results)
    record["programme_sha256"] = digest(station_program)
    phase = overlap_audit(
        chart, trip, args, [r["seam_reading"] for r in record["signals"]]
    )
    assert lp.dot(trip[0], trip[0]) == 1620 and lp.dot(trip[0], trip[1]) == -2016
    payload = {
        "release": "20261203-electric-seams-v1",
        **src["digests"],
        "chart": {"owners": len(chart.owners), "seams": chart.S, "faces": chart.Fn},
        "word": {
            **choice,
            "D_squared": lp.dot(trip[0], trip[0]),
            "D_K_D": -lp.dot(trip[0], trip[1]),
            "signed_edges": [[[i, v] for i, v in enumerate(d) if v] for d in trip],
        },
        "two_forward_steps": record,
        "four_forward_steps": phase,
        "determinant_test": selection(phase["fringes"][5]["both"]),
    }
    body = json.dumps(payload, indent=2, default=str) + "\n"
    path = HERE / "readings.json"
    if args.write:
        path.write_text(body)
    elif body != path.read_text():
        raise ValueError("Receipt mismatch")
    print(
        "Verified two and four forward steps, all stock returns, all terminal fields and signed phases."
    )


if __name__ == "__main__":
    main()
