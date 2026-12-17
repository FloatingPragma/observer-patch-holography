"""Recover a common chronology and signed displacements from joint counts."""

import json
from cmath import phase
from itertools import combinations, pairwise
from math import asin, prod, sqrt, tan

import numpy as np

from . import joint_plan as plan
from .joint_plan import ANGLE, EPS, RADIUS, TALLY
from .registration import HERE, digest

RAW = HERE / "joint_passage.json"
TURNS = HERE / "joint_turns.json"
EARLIER = HERE / "echo_route.json"


def resolve(bench, trial, home):
    if home == "P":
        first, second = map(plan.cross, bench["passive"])
        now = plan.cross(trial["idle"])

        def test(n):
            err = abs(phase(now / first) - n * phase(second / first))
            band = (
                plan.budget(now)
                + plan.budget(first)
                + n * (plan.budget(first) + plan.budget(second))
            )
            return err - band
    else:

        def test(n):
            return abs(trial["active"] - bench["active"][n - 1]) / TALLY - 2 * EPS

    choices = [n for n in range(1, 9) if test(n) <= 0]
    if len(choices) != 1:
        raise ValueError("Clock comparison unresolved")
    return choices[0]


def amplitudes(counts, home):
    a = np.asarray(counts) / TALLY
    assert a.shape == (2, 5) and np.all(a >= 0) and np.all(a.sum(axis=1) == 1)
    marginal = {"P": [1, 1, -1, -1], "W": [1, -1, 1, -1]}[home]
    z = complex(*(a[:, 1:] @ marginal))
    return {
        "phase": phase(z) / ANGLE,
        "radius": asin(4 * sqrt(2) * EPS / abs(z)) / ANGLE,
        "frequency": 1 - float(a[1, 0]),
    }


def exposure(p, home, stamp, tag, clock):
    # Each impulse is the difference of two separately read arguments.
    # At either end of the fitted g band take the larger stay error.
    drift = {i: plan.detector(v) for i, v in p["drift"].items()}

    def coefficient(g):
        return 0.5 - tan(g) / (2 * g)

    unit = asin(2 * sqrt(2) * EPS / 0.80) / ANGLE
    w = coefficient(clock["g"])
    diff = max(abs(coefficient(g) - w) for g in clock["g_band"])
    radius = unit
    for n, e, moved in plan.infer(stamp, *tag)[1]:
        edge = e if e in p["responses"] else e[::-1]
        pulse = plan.detector(p["responses"][edge][n - 1]) - drift[edge[0]]
        if moved:
            radius += 2 * unit * (0.5 + 5 - n)
        else:
            radius += 2 * unit * (abs(w) + diff) + abs(pulse) * diff
    return radius


def identify(bench, pred, trial, home, control):
    count = resolve(bench, trial, home)
    if count != 5:
        raise ValueError("Outside the registered five-visit comparison")
    read = {tag: amplitudes(rows, home) for tag, rows in trial["fields"].items()}
    table = pred["proposed"]

    def residual(row, model):
        return max(abs(val["phase"] - row[tag][model]) for tag, val in read.items())

    errors = {k: residual(v, "mid") for k, v in table.items()}
    winners = [k for k, v in errors.items() if v < RADIUS]
    if control is None and len(winners) != 1:
        raise ValueError("Field comparison unresolved")
    if control is not None and control not in winners:
        raise ValueError("Reserve disagrees")
    winner = winners[0] if control is None else control
    return {
        "count": count,
        "picked": winner,
        "read": read,
        "error": errors[winner],
        "other_best": min(err for k, err in errors.items() if k != winner),
        "compatible": sorted(winners),
        "controls": {
            m: residual(table[winner], m) for m in ("after", "before", "no_stay")
        },
    }


def geometry(rows, home, history, reference):
    singles = {}
    route = "".join(
        station
        for j, station in enumerate(history)
        if not j or history[j - 1] != station
    )
    hops = [frozenset(route[i : i + 2]) for i in range(3)]
    gram = np.eye(3)
    volume = 0
    max_field = 0
    tol = 0
    for reading in rows:
        setting = reading["booked"]
        row = np.array(reading["counts"][home]) / TALLY
        assert np.all(row >= 0) and row.sum() == 1
        nod = row[1:].reshape(4, 2)
        delta = np.r_[row[0], nod.sum(axis=1)] - np.asarray(reference[1]) / TALLY
        max_field = max(max_field, float(max(abs(delta))))
        h = nod.sum()
        assert h > 0.062
        # The numerator uses two aggregated counts. Denominator = 1-miss.
        tol = max(tol, 3 * EPS / h)
        result = (nod[:, 0].sum() - nod[:, 1].sum()) / h
        n = len(setting)
        if n == 0:
            assert abs(1 - result) <= tol
        elif n == 1:
            k = next(iter(setting))
            singles[k] = result
            expected = 1 / 3 if frozenset(k) in hops else 1
            if abs(result - expected) > tol:
                raise ValueError("Single turn disagrees with the field history")
        else:
            which = sorted(hops.index(frozenset(e)) for e in setting)
            sign = prod(setting.values())
            if n == 2:
                i, j = which
                gram[i, j] -= 3 * sign * result / 8
                gram[j, i] = gram[i, j]
            elif which == [0, 1, 2]:
                volume += 3 * sign * result / 8
    assert len(singles) == 8 and len(rows) == 29 and max_field <= 2 * EPS
    eig = np.linalg.eigvalsh(gram)
    squares = np.zeros((4, 4))
    for i, j in combinations(range(4), 2):
        squares[i, j] = squares[j, i] = gram[i:j, i:j].sum()
    g = gram[0, 1]
    s = sqrt(1 - g * g)
    # Signed height fixes the last coordinate, including the planar control.
    axes = np.array(
        [
            [1, 0, 0],
            [g, s, 0],
            [gram[0, 2], (gram[1, 2] - g * gram[0, 2]) / s, volume / s],
        ]
    )
    assert np.max(abs(axes @ axes.T - gram)) < 20 * tol
    moves = np.array(
        [np.zeros(3) if a == b else axes[route.index(a)] for a, b in pairwise(history)]
    )
    heights = [
        u / sqrt(1 - v * v)
        for u in (volume - 3 * tol, volume + 3 * tol)
        for v in (g - 1.5 * tol, g + 1.5 * tol)
    ]
    return {
        "route": route,
        "history": history,
        "mean_radius": tol,
        "max_field_discrepancy": max_field,
        "single": singles,
        "gram": gram.tolist(),
        "spectrum": eig.tolist(),
        "volume": volume,
        "volume_radius": 3 * tol,
        "height": [min(heights), max(heights)],
        "squares": squares.tolist(),
        "displacements": moves.tolist(),
        "positions": np.vstack([np.zeros(3), moves.cumsum(axis=0)]).tolist(),
    }


def make():
    bench, plan_data, raw, turns, earlier, prior, names = [
        json.loads(p.read_bytes())
        for p in (plan.BENCH, plan.PLAN, RAW, TURNS, EARLIER, plan.PRIOR, plan.NAMES)
    ]
    assert plan_data["bench"] == digest(plan.BENCH) and raw["plan"] == digest(plan.PLAN)
    assert all(
        q["manifest_sha256"] == raw["manifest_sha256"]
        for q in (bench, plan_data, turns, earlier, prior, names)
    )
    assert turns["passage"] == digest(RAW) and raw["trials"] == turns["trials"] == TALLY
    recovered = {}
    for home, t in zip("PW", "AB", strict=True):
        meters = bench["homes"][home]
        preds = plan_data["homes"][home]
        stamps = {
            plan.key(f): f
            for f in plan.order(prior["receivers"][t], names["opened"][t]["names"])
        }
        hidden = [identify(meters, preds, q, home, None) for q in raw["hidden"]]
        native = hidden[raw["registered"]]["picked"]
        reserve = identify(meters, preds, raw["reserve"], home, native)
        worst = 0
        for obs in hidden + [reserve]:
            k = obs["picked"]
            for tag, r in obs["read"].items():
                err = exposure(meters, home, stamps[k], tag, preds["clock"])
                r["calibration"] = err
                residual = abs(r["phase"] - preds["proposed"][k][tag]["mid"])
                worst = max(worst, residual + err + r["radius"])
        assert worst < RADIUS
        motions = {}
        clock = preds["clock"]["idle" if home == "P" else "active"]
        for tag, seq in turns["reports"].items():
            h = preds["proposed"][native][tag]["history"]
            m = geometry(seq, home, h, raw["reserve"]["fields"][tag])
            m["velocity_estimates"] = (
                np.array(m["displacements"]) / np.mean(clock)
            ).tolist()
            route = m["route"]
            old = earlier["surveys"][t]["routes"][route]
            assert old["history"] == h
            m["survey_difference"] = float(
                np.max(abs(np.array(m["squares"]) - old["squares"]))
            )
            assert (
                m["survey_difference"]
                < earlier["squared_radius"] + 9 * m["mean_radius"]
            )
            m["change_in_frequency"] = (
                reserve["read"][tag]["frequency"]
                - earlier["shared"][route]["frequency"]
            )
            motions[tag] = m
        recovered[home] = {
            "hidden": hidden,
            "check": reserve,
            "interval": clock,
            "moving_speed": [1 / clock[1], 1 / clock[0]],
            "worst": worst,
            "motions": motions,
        }
    code = [
        plan.key(
            {
                "".join(sorted(edge)): j + 1
                for j, row in enumerate(order)
                for edge in row
            }
        )
        for order in raw["opened"]
    ]
    assert all([v["picked"] for v in r["hidden"]] == code for r in recovered.values())
    a, b = [q["interval"] for q in recovered.values()]
    comparison = {}
    for tag in turns["reports"]:
        p, w = [q["motions"][tag] for q in recovered.values()]
        assert abs(p["volume"] + w["volume"]) < p["volume_radius"] + w["volume_radius"]
        diff = np.asarray(p["positions"]) - np.asarray(w["positions"]) * [1, 1, -1]
        comparison[tag] = float(np.max(np.linalg.norm(diff, axis=1)))
    return {
        "manifest_sha256": raw["manifest_sha256"],
        "input": digest(RAW),
        "plan": digest(plan.PLAN),
        "turns": digest(TURNS),
        "prior_routes": digest(EARLIER),
        "key": code,
        "homes": recovered,
        "B_per_A": [b[0] / a[1], b[1] / a[0]],
        "max_position_residual": comparison,
    }


if __name__ == "__main__":
    print(json.dumps(make(), separators=(",", ":")))
