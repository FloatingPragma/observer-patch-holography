"""Disjoint observer clocks on the two-cut Level 202 aperture."""

from collections import Counter, deque
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, permutations
import json
from pathlib import Path
from types import SimpleNamespace
import os

import numpy as np
from scipy.sparse import csr_matrix

from ....electric import CHARGE_THIRDS, swap_term
from ...row_27.charged_wave_ranging import clock_reader as hand
from ..quantum_words import measure as old, survey

HERE = Path(__file__).resolve().parent
LDC = Path(os.environ.get("OPH_COLLIDER", old.LDC))
STAMPS = 129
REPEATS = 16
WAIT = 8
SEED = 2812174
TOTAL = 7 * 6 * 3 * STAMPS * 2
PULSE = F(3)


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def aperture():
    src = survey.HERE / "ports.json"
    ref = json.loads((survey.HERE / "readings.json").read_text())
    assert digest(src) == ref["survey_sha256"]
    owners = dict(json.loads(src.read_text())["rows"])
    cols, corners, depth = survey.restore()
    edges = sorted(set().union(*cols))
    C = np.array([[face.get(e, 0) for face in cols] for e in edges])
    assert len(owners) == 378 and len(cols) == 95 and survey.DEPTH == 4
    ports = [
        i
        for i, row in enumerate(C)
        if np.count_nonzero(row) == 2
        and max(depth[j] for j in np.flatnonzero(row)) <= 2
    ]
    assert len(ports) == 81
    for i in ports:
        assert sum(C[i]) == 0
    return owners, edges, cols, corners, ports


def transfer(edges, cols, corners, ports):
    # Apply the exact rational difference equation to independent pulses.
    # Compare to the implementation used on the registered face chart.
    mod = LDC / "science/sphere_light/light.py"
    ref = json.loads((survey.HERE / "readings.json").read_text())
    assert digest(mod) == ref["engines"]["sphere_light/light.py"]
    light = old.load(mod)
    C = csr_matrix([[face.get(e, 0) for face in cols] for e in edges])
    step = light.Stepper(SimpleNamespace(C=C, area=lambda _: np.array(corners) / 6))
    assert step.h == 1 / 3 and step.bound <= 12 + 1e-12
    rows = [[(edges.index(e), k) for e, k in face.items()] for face in cols]
    logs = {}
    for i in ports:
        e = [F(0)] * len(edges)
        e[i] = PULSE
        b = [F(0)] * len(cols)
        calls = []
        for _ in range(5):
            calls.append([e[j] for j in ports])
            for j, terms in enumerate(rows):
                b[j] -= 2 * sum((e[r] * s for r, s in terms), F(0)) / corners[j]
            for j, terms in enumerate(rows):
                if b[j]:
                    for r, s in terms:
                        e[r] += s * b[j] / 3
        logs[i] = {j: [row[pos] for row in calls] for pos, j in enumerate(ports)}
    # Both pulse orientations in the actual stepping engine.
    electric = np.eye(len(edges))[:, ports] * 3
    electric = np.hstack((electric, -electric, np.zeros((len(edges), 1))))
    magnetic = np.zeros((len(cols), electric.shape[1]))
    for t in range(5):
        expected = np.array([[float(logs[i][j][t]) for i in ports] for j in ports])
        np.testing.assert_allclose(
            electric[ports],
            np.column_stack((expected, -expected, np.zeros(len(ports)))),
            rtol=0,
            atol=1e-12,
        )
        step.step(electric, magnetic)
    for i, j in combinations(ports, 2):
        assert logs[i][j] == logs[j][i]
    return logs, digest(mod)


def choose(edges, ports, logs):
    # Zero/nonzero search was exploratory, including both pole checks.
    times = {
        i: {j: next((t for t, x in enumerate(r) if x), 5) for j, r in row.items()}
        for i, row in logs.items()
    }
    allowed = {
        i: {j for j in ports if set(edges[i]).isdisjoint(edges[j])} for i in ports
    }
    near = {i: {j for j in allowed[i] if times[i][j] == 2} for i in ports}
    far = {i: {j for j in allowed[i] if times[i][j] == 3} for i in ports}
    counts = Counter()
    seen = []
    for a in ports:
        if survey.START not in edges[a]:
            continue
        for b in near[a]:
            for e in near[a] & far[b]:
                if e < b:
                    continue
                for c in near[b] & far[a] & far[e]:
                    for d in near[c] & near[e] & far[a] & far[b]:
                        for p in near[a] & near[b] & near[c] & allowed[d] & allowed[e]:
                            seen.append((a, b, c, d, e, p))
                            counts[f"{times[p][d]},{times[p][e]}"] += 1
    selected = min(seen)
    seventh = min(i for i in ports if all(i in allowed[j] for j in selected))
    assert len(seen) == 3959 and counts["2,2"] == 975
    assert selected == (174, 0, 320, 84, 73, 65) and seventh == 6
    return list(selected) + [seventh], dict(sorted(counts.items()))


def prepare(owners, contacts, side):
    # Each spike uses a dressed exchange. Balance the columns with nearby
    # colours along actual enrolled paths. Idle arms have the same pedestal.
    roles = set().union(*contacts)
    stock = dict.fromkeys(owners, 4)
    current = Counter()
    paths = []
    for pair in contacts:
        home = pair[side]
        stock[home] = 5
        seen = {home}
        todo = deque([(home,)])
        used = 0
        while todo and used < 3:
            route = todo.popleft()
            u = route[-1]
            if u not in roles and stock[u] == 4:
                stock[u] = 1
                used += 1
                paths.append(route)
                for a, b in zip(route, route[1:]):
                    current[tuple(sorted((a, b)))] += 1 if a > b else -1
            for v, _, flag in owners[u]:
                if flag != 3 and v in owners and v not in seen:
                    todo.append(route + (v,))
                    seen.add(v)
        assert used == 3

    def gauss():
        div = Counter()
        for (x, y), v in current.items():
            div[x] += v
            div[y] -= v
        assert all(div[u] == CHARGE_THIRDS[f] for u, f in stock.items())

    gauss()
    for pair in contacts:
        u, v = pair
        old = current[pair]
        for sign in (1, -1):
            t = swap_term(stock[u], stock[v], current[pair])
            assert t.amplitude == 1 and t.flux - t.prior_flux == 3 * sign * (
                1 - 2 * side
            )
            stock[u], stock[v], current[pair] = t.left, t.right, t.flux
            gauss()
        assert old == current[pair]
    return paths


def pulse_time(samples, threshold):
    # Signed change relative to the parked arm at a 10^-8 division.
    return next((i for i, value in enumerate(samples) if abs(value) > threshold), None)


def clocks(keys, times):
    rng = np.random.default_rng(SEED)

    def panel(span):
        return hand.hand_counts(
            0, REPEATS * span, 1.0, rng.uniform(-3, 3), STAMPS, rng
        )["moved_and_quarter_turned"]

    record = {}
    for a, b in permutations(range(len(keys)), 2):
        t = times[a][b]
        record[str(a) + str(b)] = [panel(2 * t), panel(2 * t + WAIT), panel(WAIT)]
    return record


def read_clock(data, times):
    worst = 0
    relative = 0
    for a, b in permutations(range(len(times)), 2):
        stamps = []
        for bank, truth in zip(
            data[str(a) + str(b)],
            (2 * times[a][b], 2 * times[a][b] + WAIT, WAIT),
            strict=True,
        ):
            assert len(bank) == STAMPS
            hand_values, rad = hand.read_hand(bank, TOTAL)
            length = (hand_values[-1] - hand_values[0]) / REPEATS
            interval = [length - 2 * rad / REPEATS, length + 2 * rad / REPEATS]
            assert interval[0] <= truth <= interval[1]
            worst = max(worst, truth - interval[0], interval[1] - truth)
            stamps.append(interval)
        ratio = hand.divide_positive(hand.subtract(stamps[1], stamps[0]), stamps[2])
        relative = max(relative, 1 - ratio[0], ratio[1] - 1)
    assert worst < 0.001 and relative < 0.0004
    return dict(
        absolute_error_ceiling=0.001,
        relative_wait_ratio_error_ceiling=0.0004,
        trials_per_quadrature=hand.SHOTS,
        quadratures=TOTAL,
        clock_copies=REPEATS,
        simultaneous_coverage=0.99,
        delay=WAIT,
        seed=SEED,
    )


def run():
    owners, edges, cols, corners, ports = aperture()
    logs, engine = transfer(edges, cols, corners, ports)
    keys, counts = choose(edges, ports, logs)
    contacts = [edges[j] for j in keys]
    assert len(set().union(*contacts)) == 14
    paths = [prepare(owners, contacts, i) for i in (0, 1)]
    traces = {}
    times = [[0] * 7 for _ in keys]
    for i, j in combinations(range(7), 2):
        raw = logs[keys[i]][keys[j]]
        marks = [round(x * 10**8) for x in raw]
        t = next(n for n, v in enumerate(raw) if v)
        assert t in range(1, 5)
        assert all(pulse_time(marks, h) == t for h in (5000, 10000, 20000))
        assert pulse_time([0] * 5, 5000) is None
        times[i][j] = times[j][i] = t
        traces[f"{i}{j}"] = marks
    bank = clocks(keys, times)
    calibration = read_clock(bank, times)
    ref = json.loads((survey.HERE / "ports.json").read_text())
    return dict(
        release="20261203-electric-seams-v1",
        manifests=ref["manifests"],
        survey_sha256=digest(survey.HERE / "ports.json"),
        engine_sha256=engine,
        ports=keys,
        owners=contacts,
        calibration_paths=paths,
        pole_orders=counts,
        signal_times=times,
        forward_minus_parked_1e8=traces,
        exchange_hands=calibration,
    ), bank


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions")
    import argparse

    p = argparse.ArgumentParser()
    p.add_argument("--save", action="store_true")
    result, hands = run()
    save = p.parse_args().save
    for name, raw in (
        ("readings.json", json.dumps(result, indent=2)),
        ("hands.json", json.dumps(hands, separators=(",", ":"))),
    ):
        dest = HERE / name
        if save:
            with dest.open("x") as out:
                out.write(raw + "\n")
        assert raw + "\n" == dest.read_text()
    print(result["signal_times"])
