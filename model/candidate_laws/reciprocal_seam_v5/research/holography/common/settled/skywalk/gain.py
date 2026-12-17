"""Action, clock susceptibility and a minimum-cost angular read on fork 204."""

import argparse
import json
from fractions import Fraction as F
from hashlib import sha256
from math import comb, log, sqrt
from pathlib import Path

import numpy as np

from ..scatter import echo, path, phase, radii
from . import kernel

HERE = Path(__file__).parent
SEED = 202612171415
CONTACTS = 1 << 26
RUNS = 1 << 23
STEP = 1 / 16
TILT = 1 / 4
BANKS = (echo.LEFT, echo.RIGHT)
PINS = {
    "clockmatch/receipt.json": "6ded79815c7a04581db83f0b62f5e0a624a522e9969591297f52f54fc0bb9ba6",
    "scatter/redistribution.json": "7a470e531463073ba9f1966dbe84bf03f0bfa9f390c52a6934f9c30929ad4f26",
}


def pinned(info, file):
    raw = (HERE.parent / file).read_bytes()
    assert sha256(raw).hexdigest() == PINS[file]
    data = json.loads(raw)
    assert all(info[k] == data[k] for k in ("manifest", "extract"))
    return data


def eq(a, b):
    np.testing.assert_allclose(a, b, atol=2e-11, rtol=0)


def arm(side):
    # Any hit outside the queried side counts as absence. Only the four
    # opposite vacancies are used as helpers on the no-outside-hit branch.
    projected = np.diag([int(2 * (i // 2) in side) for i in range(8)])
    other = next(v for v in BANKS if v != side)
    seq = ()
    odd = []
    for a, b in zip(side, other, strict=True):
        row = (a, a + 1, b, b + 1)
        word, _, minus = path.sky.analysis(0, "X")
        for t in word:
            seq += path.visit(row[t], row[t + 1])
        odd.extend(row[i] for i in minus)
    w = phase.raw(seq) @ projected
    e = w[odd].conj().T @ w[odd]
    h = phase.gen(side) - phase.E * phase.I
    eq(e * 2 * phase.K, h)
    return np.stack([e, projected - e, phase.I - projected]), len(seq)


def check_codes():
    code = echo.basis(echo.COMPLEMENT)
    result = {}
    effects = [arm(b) for b in BANKS]
    for name, program in radii.BALANCED.items():
        at = echo.strip(program) @ code
        prices, last = echo.budget(BANKS, at)
        eq(prices, 2 * echo.ACTIVE)
        eq(last, at @ np.diag([-1j, -1j, 1]))
        partitions = {}
        for mask in range(1, 15, 2):
            slots = [i for i in range(8) if mask & (1 << (i // 2))]
            gram = at[slots].conj().T @ at[slots]
            eig = np.linalg.eigvalsh(gram)
            partitions[str(mask)] = eig.tolist()
        result[name] = partitions
        for side, (ops, _) in zip(BANKS, effects, strict=True):
            local = phase.gen(side) - phase.E * phase.I
            eq(at.conj().T @ local @ at, phase.K * echo.ACTIVE)
            compressed = last.conj().T @ ops @ last
            eq(
                compressed,
                np.stack([echo.ACTIVE, np.eye(3) - echo.ACTIVE, np.eye(3)]) / 2,
            )
            # Intervening position read destroys both parity responses.
            read = np.stack([np.diag(np.diag(e)) for e in ops])
            eq(
                last.conj().T @ read @ last,
                np.stack([np.eye(3), np.eye(3), 2 * np.eye(3)]) / 4,
            )
    valid = [
        mask
        for mask in result["centre"]
        if all(np.ptp(row[mask]) < 1e-10 for row in result.values())
    ]
    assert valid == ["3"]
    return {
        "squared_singular_values": result,
        "joint_splits": valid,
        "readback_pulses": [v[1] for v in effects],
    }


def fixed_limit(n):
    # E|sum steps| for n fair one-bank reports including absences.
    return F(n * comb(2 * n, n), 4**n)


def exit_law(d, p):
    # Solve the finite chain with hold, independently of the stopping formula.
    q = np.eye(2 * d - 1) / 2
    i = np.arange(2 * d - 2)
    q[i, i + 1] = p / 2
    q[i + 1, i] = (1 - p) / 2
    visits = np.linalg.inv(np.eye(2 * d - 1) - q)[d - 1]
    return visits[-1] * p / 2, visits.sum()


def walk(rng, d, p):
    # Follow every live trial, batching equal positions. Price every hold.
    live = np.zeros(2 * d - 1, dtype=np.int64)
    live[d - 1] = RUNS
    up = down = wait = cost = 0
    steps = 0
    while live.sum():
        steps += 1
        cost += int(live.sum())
        present = rng.binomial(live, 0.5)
        forward = rng.binomial(present, p)
        backward = present - forward
        up += int(forward[-1])
        down += int(backward[0])
        wait += int((live - present).sum())
        live = live - present
        live[1:] += forward[:-1]
        live[:-1] += backward[1:]
    assert up + down == RUNS
    exact, expected = exit_law(d, p)
    eq(exact, p**d / (p**d + (1 - p) ** d))
    assert abs(up / RUNS - exact) < 0.001 and abs(cost / RUNS - expected) < 0.1
    return {
        "opened": up,
        "closed": down,
        "offers": cost,
        "absences": wait,
        "longest": steps,
        "mean_offers": cost / RUNS,
        "theory": exact,
        "mean_theory": expected,
    }


def wait_ticks(rng, h):
    # Given n failures, the next failed draw gives a fresh record with
    # probability 1/(n+1), independently across ranks. No preset log delay.
    pending = RUNS
    count = miss = rounds = 0
    while pending:
        rounds += 1
        pending -= int(rng.binomial(pending, h))
        miss += pending
        count += int(rng.binomial(pending, 1 / rounds))
    return {"ticks": count, "misses": miss, "max_shots": rounds}


def angular(rng, opens, N):
    # Keep an exit with the previously calibrated clock probability, else
    # take an independent fair answer. Signs use a separate transverse probe.
    passed = int(rng.binomial(opens, N))
    rejected = RUNS - passed - int(rng.binomial(RUNS - opens, N))
    admitted = passed + int(rng.binomial(rejected, 0.5))
    counts = []
    for x in (-TILT, TILT):
        hit = int(rng.binomial(admitted, (1 + x) / 2))
        counts.append([hit, admitted - hit, RUNS - admitted])
    q = admitted / RUNS
    score = sum(row[0] - row[1] for row in counts) / (2 * RUNS)
    slope = (counts[1][0] - counts[0][0]) / (TILT * RUNS)
    fisher = q * slope**2 / (q**2 - score**2)
    return {
        "admit": admitted,
        "joint_counts": counts,
        "measured_fisher": fisher,
        "q": q,
    }


def experiment(rng, name, index, tape, rate):
    phi = tape["cells"][name]["stops"]["both"]["phase_principal"][index]
    assert abs(phi - 2 * phase.K) < tape["phase_error"]
    rows = []
    for s in (-1, 0, 1):
        p = 0.5 + s * STEP
        counts = rng.multinomial(CONTACTS, [p / 2, (1 - p) / 2, 0.5])
        hot, cold, _ = counts / CONTACTS
        share = hot + cold
        # A=phi*odd. Condition only in the covariance projection.
        var = phi**2 * hot * (1 - hot)
        residual = var - (phi * hot * (1 - share)) ** 2 / (share * (1 - share))
        delta = sqrt(log(1000 / 1e-6) / (2 * CONTACTS))
        intervals = [
            sum(1 / (r + e * delta) for r in (hot, cold))
            / (phi + e * tape["phase_error"])
            for e in (1, -1)
        ]
        odd = wait_ticks(rng, p / 2)
        even = wait_ticks(rng, (1 - p) / 2)
        trials = {}
        for d in (1, 3, 4, 5) if name == "centre" and index == 0 else (1, 4):
            seq = walk(rng, d, p)
            seq.update(angular(rng, seq["opened"], rate))
            trials[str(d)] = seq
        rows.append(
            {
                "change": p - 0.5,
                "active_even_absent": counts.tolist(),
                "bank_action": phi * hot,
                "presence": share,
                "floating_prediction": 1 / (3 - 2 * p),
                "susceptibility": phi / residual,
                "bracket": intervals,
                "floating_susceptibility": phi / var,
                "odd_first_hit": odd,
                "even_first_hit": even,
                "log_contrast": (even["ticks"] - odd["ticks"]) / RUNS,
                "gates": trials,
            }
        )
    a, b = rows[0], rows[-1]
    delta = b["bank_action"] - a["bank_action"]
    diff = b["log_contrast"] - a["log_contrast"]
    controls = {}
    for key in a["gates"]:
        d = int(key)
        first, last = a["gates"][key], b["gates"][key]
        ratio = 0.5 * log(last["measured_fisher"] / first["measured_fisher"])
        fromclock = np.arctanh(rate * np.tanh(d * diff / 4))
        controls[key] = {
            "length_contrast": ratio,
            "length_secant": ratio / delta,
            "predicted_contrast": fromclock,
            "admission_contrast": 0.5 * log(last["q"] / first["q"]),
        }
    return {
        "program": name,
        "side": index,
        "local_phase": phi,
        "gate": rate,
        "readings": rows,
        "action_change": delta,
        "log_change": diff,
        "clock_secant": diff / delta,
        "thermal_secant": 2 * np.arctanh(2 * STEP) / (phase.K * STEP),
        "comparisons": controls,
    }


def transverse():
    # Odd rays from a heralded high-bit pole. Verify physical X/Z readouts
    # before sampling mixtures with signed transverse means ±1/4.
    start = path.prepare()
    mix = path.move(0, 2)
    words = (mix + path.phase(2), mix + path.phase(2) * 3, (), mix * 2)
    labels = phase.I[:, 0]
    eq(abs(labels @ start), 1 / sqrt(2))
    columns = np.array([phase.raw(w) @ start for w in words]).T
    signs = []
    for axis in path.sky.AXES:
        out = phase.raw(path.analyze(axis)) @ columns
        signs.append(2 * (abs(out[:4]) ** 2).sum(axis=0) - 1)
    eq(signs, [[1, -1, 0, 0], [0] * 4, [0, 0, 1, -1]])
    for x in (-TILT, TILT):
        for r in (0.0, 1 / sqrt(2)):
            weights = np.array(
                [max(0, x), max(0, -x), (1 - TILT + r) / 2, (1 - TILT - r) / 2]
            )
            assert (weights >= 0).all()
            eq(np.array(signs) @ weights, [x, 0.0, r])
    return np.array(signs).tolist()


def transfer(rng, tape):
    # Put the same one-mark contrast through two independent inlet standards.
    # No spatial Green function or fitted response enters the count.
    phi = tape["cells"]["centre"]["stops"]["both"]["phase_principal"][0]
    c = 0.25
    output = {}
    for unit, b in (("incidence", c), ("action", 2 * c / phi)):
        rows = []
        for sign in (-1, 1):
            p = 0.5 + b * sign * STEP
            odds = rng.multinomial(CONTACTS, [p / 2, (1 - p) / 2, 0.5])
            angular_bank = walk(rng, 4, p)
            read = angular(rng, angular_bank["opened"], 1.0)
            rows.append({"entry": odds.tolist(), "exit": angular_bank, "probe": read})
        contrast = 0.5 * log(rows[1]["probe"]["q"] / rows[0]["probe"]["q"])
        output[unit] = {
            "retention": b,
            "record": rows,
            "log_length": contrast,
            "expected": 4 * np.arctanh(2 * b * STEP),
            "action_change": phi
            * (rows[1]["entry"][0] - rows[0]["entry"][0])
            / CONTACTS,
            "expected_action_change": 2 * phase.K * b * STEP,
        }
    return output


def run():
    info = phase.setup()
    tape = pinned(info, "clockmatch/receipt.json")
    survey = pinned(info, "scatter/redistribution.json")
    centre, plus = [r["local"][1] for r in survey["clocks"]["cells"]]
    rng = np.random.default_rng(SEED)
    return {
        "registration": info,
        "pins": PINS,
        "seed": SEED,
        "shots": CONTACTS,
        "paths": RUNS,
        "codes": check_codes(),
        "transverse": transverse(),
        "control": transfer(np.random.default_rng(SEED + 1), tape),
        "fixed_max": [float(fixed_limit(j)) for j in (50, 51)],
        "calibration": [
            experiment(rng, name, index, tape, rate)
            for name, rate in (("centre", 1.0), ("plus", plus / centre))
            for index in (0, 1)
        ],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    parsed = parser.parse_args()
    data = kernel.stable(run())
    out = HERE / "gain.json"
    if parsed.write:
        out.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    else:
        assert data == json.loads(out.read_text())
    print(
        "Verified split uniqueness, local activation price, odds clocks and four exit thresholds."
    )
