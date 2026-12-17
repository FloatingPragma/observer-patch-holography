"""First-hit bins on a remote clock and a withheld direct answer at the sender."""

import json
from fractions import Fraction as F
from itertools import combinations
from math import atanh, log2, sin
from pathlib import Path

import numpy as np

from ..journey import electric as e

HERE = Path(__file__).resolve().parent
ETA = F(61, 100000)
SCHEDULE = e.CONTACTS
PASSIVE = (2, 10)
TAG = np.array([i for i, _ in e.STATES])


def gates(fields):
    """The same 280 sharp possibilities on every visit, including untapped charges."""
    _, swap, hops, active, _, _ = e.process(fields)
    table = {}
    for t, j in enumerate(SCHEDULE):
        ids = slice(t * e.WIDTH, (t + 1) * e.WIDTH)
        perm = swap[ids] % e.WIDTH
        assert np.array_equal(perm[perm], np.arange(e.WIDTH))
        rate = hops[ids]
        if j not in PASSIVE:
            assert np.array_equal(rate, rate[perm])
            assert (
                int(abs(2 * rate - e.DEN).max()) + 2
            ) * ETA.denominator < e.DEN * ETA.numerator
        table[j] = (active[ids], perm, rate / e.DEN)
    return table


def act(gate, mass):
    _, perm, p = gate
    return (1 - p) * mass + p * mass[..., perm]


def visits(x):
    k = SCHEDULE.index(x)
    return SCHEDULE[k:] + SCHEDULE[:k]


def qualify(table, x):
    """Only the two direct initial paths, without restarting the charged neighbours."""
    k = 5 if x in (3, 5) else 7
    v = np.zeros(e.WIDTH)
    v[e.INDEX[k, e.PLUS]] = 1
    if x != k:
        for j in (*visits(k), *visits(k)):
            active = table[j][0]
            if j == x and v[active].sum():
                assert not v[~active].any()
                break
            v = act(table[j], v)
            if (j == k or j == (x + k) // 2) and v[active].sum():
                v[TAG != j + int(x > k)] = 0
        else:
            raise AssertionError("no delivery")
    return v / v.sum(), float(v.sum())


def first_pair(hist):
    start = next(i for i, p in enumerate(hist) if p > 0)
    return start, hist[start : start + 2]


def record(table, start, x, a, b):
    """Two paths after the first hit, only one clock is needed per histogram."""
    v = start.copy()
    back = np.zeros((2, e.WIDTH))
    first = [[], []]
    echoes = [[], []]
    for _ in range(10):
        for j in visits(x):
            gate = table[j]
            active = gate[0]
            if j == x:
                for h, dist in zip(echoes, back, strict=True):
                    h.append(float(dist[active].sum()))
                back[:, active] = 0
            if j in (a, b):
                side = int(j == b)
                first[side].append(float(v[active].sum()))
                back[side, active] += v[active]
                v[active] = 0
            v = act(gate, v)
            back = act(gate, back)
            if j != x and j not in PASSIVE:
                back[:, active & (TAG != (j + int(j < x)))] = 0

    rows = []
    for firsts, acks in zip(first, echoes, strict=True):
        t, p = first_pair(firsts)
        j, q = first_pair(acks)
        assert len(p) == len(q) == 2
        rows.append(
            {
                "receiver_first_index": t + 1,
                "first": p,
                "ratio": 4 * p[1] / p[0],
                "sender_answer_index": j,
                "answer": q,
            }
        )
    return rows


def candidates(ratios):
    """Unknown arm lengths in [1,7]. Inputs exclude all sender answers and positions."""
    a, b = (round(r) for r in ratios)
    assert all(abs(round(r) - r) < 0.5 for r in ratios)
    return [
        (u, v)
        for u in range(1, 8)
        for v in range(1, 9 - u)
        if (u - int(v == 1), v - int(u == 1)) == (a, b)
    ]


def optical(alpha):
    f = lambda x: atanh(sin(x * alpha))
    rho = f(2) / f(1) - 1
    return {
        "H_step": alpha,
        "outer_over_inner": rho,
        "min_error": (rho - 1) / (rho + 2),
    }


def run():
    raw = e.archive()
    table = gates(raw["fields_right"])
    assert raw["manifest"] == e.s.stream.PIN
    output = {}
    ambiguous = 0
    maximum = 0
    back_max = 0
    for x in (5, 7, 3, 9):
        v, p = qualify(table, x)
        trials = {}
        for a, b in combinations(range(2, 11), 2):
            if not a < x < b:
                continue
            rows = record(table, v, x, a, b)
            ratios = [row["ratio"] for row in rows]
            opts = candidates(ratios)
            assert opts
            ambiguous += len(opts) > 1
            maximum = max(maximum, max(abs(t - round(t)) for t in ratios))
            trials[f"{a}-{b}"] = {"detectors": rows, "local_options": opts}
        # The same passive endpoint appears in every cut for these launches.
        shared = 0 if x == 3 else 1 if x == 9 else None
        if shared is not None:
            match = set.intersection(
                *[
                    {pair[shared] for pair in r["local_options"]}
                    for r in trials.values()
                ]
            )
            assert len(match) == 1
        for cut, trial in trials.items():
            a, b = map(int, cut.split("-"))
            opts = trial["local_options"]
            if len(opts) > 1:
                if shared is None:
                    # Same left receiver in a non-ambiguous cut. Never use its rate.
                    agree = set.intersection(
                        *[
                            {pair[0] for pair in r["local_options"]}
                            for key, r in trials.items()
                            if key.split("-")[0] == str(a)
                        ]
                    )
                    opts = [t for t in opts if t[0] in agree]
                else:
                    opts = [t for t in opts if t[shared] in match]
            assert len(opts) == 1
            trial["predicted"] = opts[0]
            got = tuple(r["sender_answer_index"] for r in trial["detectors"])
            assert opts[0] == got == (x - a, b - x)
            for edge, row in zip((a, b), trial["detectors"], strict=True):
                q0, q1 = row["answer"]
                repeat = 4 * q1 / q0
                m = -log2(q0 / row["first"][0])
                assert round(repeat) == round(row["ratio"])
                assert round(m) == row["sender_answer_index"] - int(edge in PASSIVE)
                back_max = max(back_max, abs(repeat - round(repeat)))
                row["answer_ratio"] = repeat
                row["effective_reverse_choices"] = m
        output[x] = {"selection": p, "cuts": trials}

    def deviation(d, k):
        upper = (1 + ETA) ** (k + 2) / (1 - ETA) ** k
        lower = (1 - ETA) ** (k + 2) / (1 + ETA) ** k
        assert 1 - lower <= upper - 1
        return d * (upper - 1)

    bound = max(deviation(d, d) for d in range(1, 8))
    answer_bound = max(deviation(d, 2 * d) for d in range(1, 8))
    assert back_max < float(answer_bound) < 0.13
    assert maximum < float(bound) < 0.07
    panel = {
        x: [
            output[x]["cuts"][f"2-{y}" if x == 3 else f"{y}-10"]["detectors"][
                int(x == 3)
            ]["sender_answer_index"]
            for y in range(4, 9)
        ]
        for x in (3, 9)
    }
    return {
        "archive": raw,
        "max_ratio_shift": maximum,
        "bound": float(bound),
        "max_answer_ratio_shift": back_max,
        "answer_bound": float(answer_bound),
        "local_ambiguities": ambiguous,
        "panel": panel,
        "optical": [optical(a) for a in (0.1, 0.2, 0.3)],
        "results": output,
    }


if __name__ == "__main__":
    (HERE / "readings.json").write_text(json.dumps(run(), indent=2) + "\n")
