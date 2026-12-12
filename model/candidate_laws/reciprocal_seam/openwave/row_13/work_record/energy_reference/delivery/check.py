"""A finite battery with exactly matched transitions and no final selection."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from math import comb, factorial, isqrt
from pathlib import Path

import numpy as np

from .. import check as c

OUT = Path(__file__).with_name("receipt.json")
S = c.S
N = 14
PAD = 73
TOP = F(5078, 1000)
GAP = c.BOTTOM
PI = F(22, 7)
WIDTH = 128
R = F(1677914341, 10**12)
MU0 = R**2 / 36
TAIL0 = MU0 ** (N + 1) / factorial(N + 1)
TAIL = F(1, 5) ** (N + 1) / factorial(N + 1)


def root(x):
    return F(1 + isqrt((x * 10**36) // 1), 10**18)


VECTOR_ERROR = 12 * root(TAIL)
WORK_ERROR = 2 * PAD * VECTOR_ERROR + (1 + 6 * (N + 1)) * TAIL


def transverse(E, B, C, k, gradient, steps):
    square = F(c.norm6(E, B, C, k), 6 * S * S) - 18 * gradient
    # The central propagation starts from a rounded gradient. To remove
    # the exact longitudinal piece, first project off every gradient.
    error = F(11 + 30 * steps, S)
    # The squared norm of the residual can be bounded directly from the
    # full square and the exact gradient, with its rounding allowance.
    upper = square + 2 * root(18 * gradient) * error + error * error
    return root(max(F(0), upper)) + error


def ladder_error(x, delta):
    # x bounds the mean radiative work. Clock phases do not change it.
    mu = x / GAP
    variance = TOP * x
    bias = max(abs(delta), abs(x - delta))
    return root(variance + bias * bias + mu + mu * mu)


def profiles(data, g, m):
    (E, B, C, k), (_, _, edges, end, owners, _, words, T) = c.arms.controls()
    start = data["positive"]["sites"]
    launches = list(c.sharp_words(1))
    routes = json.loads(c.arms.SRC.read_bytes())["positive"]["assignments"]
    jumps = {}
    phases = {}
    rows = []
    maxcost = F(-1)
    for n, (i, j, first, last) in enumerate(routes):
        c.require(owners[i] == j and i == list(words)[n], "route order")
        slots = start[:]
        q = launches[j]
        initial = c.floor(m, start, q)
        initial_v = m.exact[:, start] @ np.array(q, dtype=object)
        impulse = np.array(
            [(initial_v[a] - initial_v[b]) * S // m.den for a, b in edges]
        )
        cap = []
        for step, block in enumerate((first, last)):
            for a, b in block:
                old = dict(zip(slots, q, strict=True))
                if not step:
                    impulse[edges.index((a, b))] += S * (old.get(b, 0) - old.get(a, 0))
                slots = [b if z == a else a if z == b else z for z in slots]
            final = c.floor(m, slots, q)
            for value in [initial, final]:
                c.require(
                    0 <= value < 1 and (value * 18 * m.den).denominator == 1,
                    "work ladder",
                )
            rad = (
                transverse(E[n] + S * T[n], B[n], C, k, final, 2108)
                if step
                else transverse(impulse, B[n] * 0, C, k, final, 0)
            )
            x = (rad + R) ** 2 / 18
            c.require(x / GAP < F(1, 5), "uniform Poisson mean")
            delta = initial - final
            cost = (final + x + WORK_ERROR) / (1 - TAIL0) - initial
            c.require(cost <= F(1, 10**6), "mean field allowance")
            cap.append([int(-(-cost * S // 1)), int(-(-x * S // 1))])
            maxcost = max(cost, maxcost)
        c.require(
            dict(zip(slots, q, strict=True)) == dict(zip(end, words[i], strict=True)),
            "arrival",
        )
        jumps[i] = ladder_error(x, delta)
        phases[i] = (final - initial) * 18 * m.den
        rows.append([i, j, *cap])
    return rows, jumps, maxcost, phases


def score(length, jumps, record):
    weights = dict(record["weights"])
    norm = sum(v * v for v in weights.values())
    graph = c.adjacency(list(c.sharp_words(1)))
    ideal_distance = root(2 * (1 - F(record["visibility_lower"])))
    entry = ladder_error(R**2 / 18, 0)
    errors = {i: PI * (entry + r) / length + VECTOR_ERROR for i, r in jumps.items()}
    total = F(0)
    pairs = 0
    for i, v in weights.items():
        for h in graph[i]:
            if h not in weights:
                continue
            distance = ideal_distance + errors[i] + errors[h]
            total += F(v * weights[h], norm) * (1 - TAIL0 - distance**2 / 2)
            pairs += 1
    c.require(pairs == 432, "ordered pair count")
    return total, max(errors.values())


def run(archive=False):
    data, g = c.source(archive)
    m = c.Meter(g)
    _, digest = c.energy_lines(g, m)
    last = json.loads((c.pairs.HERE / "lines.json").read_bytes())[-1][0]
    upper = F(last, S) + F(1, 10**8)
    c.require(4 * upper * (1 - upper / 36) < TOP**2 and 1 + TOP * N < PAD, "padding")
    c.require(
        F(data["positive"]["residual_radius"]) == R and c.kernel() == 36, "launch"
    )
    raw = c.DETECTOR.read_bytes()
    rec = json.loads(raw)
    c.require(
        sha256(raw).hexdigest() == c.DETECTOR_HASH
        and c.arms.steps() == rec["sharp_sha256"],
        "packet",
    )
    rows, jumps, maxcost, phases = profiles(data, g, m)
    lower, err = score(WIDTH, jumps, rec)
    c.require(lower > 7, "selected score")
    p = F(rec["given_herald"])
    ceiling = F(rec["score_upper"])
    control = (OUT.parents[3] / "contrast_floor/readings.json").read_bytes()
    intact = json.loads(control)
    c.require(
        sha256(control).hexdigest() == data["inputs"]["contrast_floor/readings.json"],
        "intact control",
    )
    stay = 8 - F(intact["positive"]["deficit_upper"]["value"])
    c.require(
        stay > F(7999999, 1000000) and p * ceiling < F(316405, 10**6),
        "inclusive controls",
    )
    d = 18 * m.den
    # Exact integer steps from the lower certified frequency endpoints.
    # The remaining energies are small and positive. The controller still
    # needs to match the actual spectrum, including those remainders.
    quantum_steps = []
    for raw_line, *_ in json.loads((c.pairs.HERE / "lines.json").read_bytes()):
        lo = F(raw_line, S) - F(1, 10**8)
        hi = lo + F(2, 10**8)
        step = isqrt((d * d * 4 * lo * (1 - lo / 36)) // 1)
        c.require(
            (F(step, d) + F(1, 10**7)) ** 2 > 4 * hi * (1 - hi / 36), "ladder residue"
        )
        quantum_steps.append(str(step))
    capacity = F(WIDTH + PAD) + F(26 * (WIDTH + N), 10**7)
    dim = (d * (WIDTH + 2 * PAD) + 1) * (WIDTH + 2 * N + 1) ** 26

    # Synthetic battery ladder spacings use exact eigenvalues, never
    # decimal rounded quantum energies.
    def interval(lo, hi):
        return [lo * 10**12 // 1, -(-hi * 10**12 // 1)]

    return dict(
        release=data["release"],
        manifest_sha256=c.MANIFEST,
        detector_sha256=c.DETECTOR_HASH,
        lines_sha256=digest,
        cutoff=N,
        kept_field_basis_size=comb(N + 26, 26),
        L=WIDTH,
        padding=PAD,
        inverse_gradient_spacing=str(d),
        frequency_steps=quantum_steps,
        external_basis_size=str(dim),
        initial_capacity_upper=str(capacity),
        failed_guard_probability_upper=str(TAIL0),
        tail_bound=str(TAIL),
        vector_error_upper=str(VECTOR_ERROR),
        field_expectation_error_upper=str(WORK_ERROR),
        largest_branch_norm_error_upper=str(err),
        price_scale=S,
        maximum_cost_upper=-(-maxcost * S // 1),
        output_launch_and_each_stop_price_rise_radiation_upper=rows,
        gradient_steps_by_output=[[i, str(s)] for i, s in phases.items()],
        probability_and_score_scale=10**12,
        split_given_herald=interval(p * (1 - TAIL0), p),
        split_including_herald=interval(p * (1 - TAIL0) / 108, p / 108),
        conditional_score=interval(lower, ceiling / (1 - TAIL0)),
        contribution_per_herald=interval(p * lower, ceiling * p),
        contribution_per_prepared=interval(p * lower / 108, ceiling * p / 108),
        intact_sha256=sha256(control).hexdigest(),
        intact_chosen_control_lower=stay * 10**12 // 1,
        route_copy_score=rec["route_tape"],
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--create", action="store_true")
    parser.add_argument("--archive", action="store_true")
    args = parser.parse_args()
    result = run(args.archive)
    text = json.dumps(result, indent=2) + "\n"
    if args.create:
        with OUT.open("x") as f:
            f.write(text)
    else:
        c.require(OUT.read_text() == text, "receipt changed")
    print(result["conditional_score"], result["contribution_per_herald"])
