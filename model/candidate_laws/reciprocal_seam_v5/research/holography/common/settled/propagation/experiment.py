"""Sharp branches of twelve resolved release paths and the neutral fork on matched copies."""

import json
from hashlib import sha256
from math import cos, hypot, log, pi, sin, sqrt
from pathlib import Path

import numpy as np

from ......openwave.row_04 import field_sites
from ......openwave.world import fork
from . import local as t

HERE = Path(__file__).resolve().parent
FORK_EDGES = tuple(tuple(fork.HOMES[i] for i in e) for e in fork.EDGES)
SHOTS = 1 << 28
SEED = 2026121711


def path(case, colour=1):
    keys = case["keys"]
    steps = sorted(
        (rank, x, y)
        for i, x in enumerate(keys)
        for rank, y in zip(case["slots"][i], case["peers"][i], strict=True)
        if rank and y in keys and x < y
    )
    tag = {1: colour, -3: 5, 0: 4}[case["tag_charge"]]
    labels = dict.fromkeys(keys, 4 if case["bg"] == 0 else 5)
    labels[case["tag"]] = tag
    return t.law.Sector([(i, j) for _, i, j in steps], labels, [0] * len(steps)), tag


def panel(k):
    labels = {h: 0 for h in fork.HOMES}
    labels[fork.HOMES[k]] = 4
    labels[fork.HOMES[-1]] = 5
    return t.law.Sector(FORK_EDGES, labels, [0] * 4)


def generators(f, g, alpha, remove=None, schedule=None):
    """Use only opening labels, the oriented tree, priority and basis enumeration."""
    n = len(f.words)
    index = {w: i for i, w in enumerate(f.words)}
    costs = []
    edges = [(f.owners.index(u), f.owners.index(v)) for u, v in f.edges]
    changes = np.array(
        [
            [t.law.Q[x] - t.law.Q[y] for x, y in zip(w, f.initial, strict=True)]
            for w in f.words
        ]
    )
    for k, (a, b) in enumerate(edges):
        # Gauss fixes the signed link by the change on the whole near component.
        cut = {a}
        for _ in edges:
            for j, edge in enumerate(edges):
                if k != j and cut.intersection(edge):
                    cut.update(edge)
        assert b not in cut
        costs.append(alpha * changes[:, sorted(cut)].sum(axis=1) ** 2)
    for layer in f.layers if schedule is None else schedule:
        inactive = sum(
            (costs[k] for k in range(len(edges)) if k not in layer), np.zeros(n)
        )
        turn = np.diag(np.exp(-1j * inactive))
        for k in layer:
            u, v = edges[k]
            block = np.zeros((n, n), complex)
            for col, w in enumerate(f.words):
                swapped = list(w)
                swapped[u], swapped[v] = w[v], w[u]
                row = index[tuple(swapped)]
                D = costs[k][col]
                if row == col:
                    block[col, col] = np.exp(-1j * D)
                    continue
                E = costs[k][row]
                d = (E - D) / 2
                omega = hypot(g, d)
                ref = (
                    0
                    if remove == "all"
                    or (remove == "neutral" and {w[u], w[v]} == {0, 4})
                    else g
                )
                factor = np.exp(-1j * ((E + D) / 2 + ref))
                block[col, col] = factor * (cos(omega) + 1j * d * sin(omega) / omega)
                block[row, col] = factor * 1j * g * sin(omega) / omega
            turn = block @ turn
        yield turn


def monitor(f, tag, g, alpha, n=8):
    fields = t.pulses(f)
    model = list(generators(f, g, alpha))
    control = list(
        generators(f, g, alpha, "neutral" if tag == 5 and len(f.words) == 20 else "all")
    )
    at = np.array([[int(w[i] == tag) for w in f.words] for i in range(len(f.owners))])
    v = f.launch()
    a, b, c = v.copy(), v.copy(), abs(v) ** 2
    readings = []
    for sweep in range(1, n + 1):
        for u, x, y in zip(fields, model, control, strict=True):
            assert np.max(abs(abs(u) ** 2 - abs(y) ** 2)) < 1e-13
            v, a, b, c = u @ v, x @ a, y @ b, (abs(u) ** 2) @ c
        target = at @ (abs(v) ** 2)
        assert np.max(abs(target - at @ (abs(a) ** 2))) < 2e-13
        if sweep == 1:
            assert np.max(abs(target - at @ c)) < 1e-13
        for i, h in enumerate(f.owners):
            degree = sum(h in pair for pair in f.edges)
            readings.append(
                (h, sweep * degree, target[i], at[i] @ (abs(b) ** 2), at[i] @ c)
            )

    def control_row(j):
        x = max(readings, key=lambda row: abs(row[2] - row[j]))
        return [int(x[0]), int(x[1]), round(float(x[2]), 12), round(float(x[j]), 12)]

    end = max(f.owners)
    fixed = next(
        row
        for row in readings
        if row[0] == end and row[1] == 8 * sum(end in e for e in f.edges)
    )
    return {
        "samples": len(readings),
        "offset": control_row(3),
        "sharp": control_row(4),
        "last_highest_key": [*fixed[:2], *[round(float(x), 12) for x in fixed[2:]]],
    }


def action(f, g, alpha):
    M = [t.scopes(f, k, g, alpha) for k in range(len(f.edges))]
    ev = np.array(f.electric)
    v = f.launch()
    rows = []
    for sweep in range(1, 4):
        for layer, u in zip(f.layers, t.pulses(f), strict=True):
            final = u @ v
            bill = ev @ (abs(final) ** 2 - abs(v) ** 2)
            for k in layer:
                h, current, unequal, _ = M[k]
                bill += g * (t.observe(h, final) - t.observe(h, v))
                rows.append(
                    (
                        sweep,
                        k,
                        t.observe(h, v),
                        t.observe(current, v),
                        t.observe(unequal, v),
                    )
                )
            assert abs(bill) < 5e-12
            v = final
    return rows


def sample(f, g, alpha, rng):
    # Reserve the second AC entry. E, AB, BD/AC, E, AB have finished.
    target = 3
    v = f.evolve(5)
    action, flow, unequal, settings = t.scopes(f, target, g, alpha)
    logs = []
    scores = []
    outcome_order = [list(f.words[ids[0]]) for ids, *_ in settings]
    estimate = 0.0
    sensitivity = 0.0
    for row in range(4):
        probs = []
        score = []
        for ids, effects, coef, clear in settings:
            assert not clear
            vec = v[ids]
            mass = t.observe(effects[0], vec)
            contrast = t.observe(effects[row], vec)
            if row == 0:
                probs.append(mass)
                score.append(1.0)
            else:
                # The third-site question can leave the neutral at that site.
                # A zero contribution is a real outcome, never a deleted shot.
                amt = mass
                if row == 3 and {
                    f.words[ids[0]][f.owners.index(h)] for h in f.edges[target]
                } == {0, 4}:
                    # Target AC. The neighbouring probe EA or AB always precedes AC.
                    amt = mass - 0.5 * abs(vec[0]) ** 2
                probs.extend([(amt + contrast) / 2, (amt - contrast) / 2])
                score.extend([coef[0, row], -coef[0, row]])
        assert min(probs) > -1e-12 and sum(probs) <= 1 + 1e-12
        prob = np.maximum(0.0, np.array([*probs, 1 - sum(probs)]))
        counts = rng.multinomial(SHOTS, prob / prob.sum())
        estimate += counts[:-1] @ score / SHOTS
        logs.append(counts.tolist())
        scores.append([*score, 0.0])
        sensitivity += max(abs(x) for x in score) ** 2
    u = t.observe(action, v)
    error = sqrt(2 * sensitivity * log(4e6) / SHOTS)
    assert abs(u - estimate) < error
    return {
        "estimated": estimate,
        "exact": u,
        "current": t.observe(flow, v),
        "unequal": t.observe(unequal, v),
        "bound": error,
        "counts": logs,
        "weights": scores,
        "blocks": outcome_order,
        "owners": f.owners,
    }


def run():
    cases = field_sites.cases()
    assert (
        len(cases) == 12
        and sha256(field_sites.FILE.read_bytes()).hexdigest()
        == "bb3841f1140ba8716c9a9c11f859d34520c817075dc7b9c9cbe4a4543ca05f63"
    )
    meta = fork.registration()
    fork.primary()
    f, _ = path(cases[1])
    cal, g, alpha = t.calibrate()
    assert abs(g - pi / 4) < 1e-14 and abs(alpha - 1 / 108) < 1e-14
    edge = next(e for e in f.edges if cases[1]["tag"] in e)
    assert edge == (1573534086, 1573534092) and f.initial == (5, 5, 1)
    results = {
        "manifest": meta["manifest"],
        "field_sha256": sha256(field_sites.FILE.read_bytes()).hexdigest(),
        "fork_sha256": fork.DIGEST,
        "calibration": {"edge": edge, "p": cal, "g": g, "alpha": alpha},
    }
    worlds = []
    for case in cases:
        f, tag = path(case)
        rows = action(f, g, alpha)
        worlds.append(
            {"tag": case["tag"], "checks": len(rows), **monitor(f, tag, g, alpha)}
        )
    results["paths"] = worlds
    tests = {}
    for i, letter in enumerate("ABCD"):
        f = panel(i)
        rows = action(f, g, alpha)
        tests[letter] = {
            "sweep2_action_current_unequal": [
                [round(z, 12) for z in r[2:]] for r in rows if r[0] == 2
            ],
            **monitor(f, 5, g, alpha),
        }
    results["fork"] = tests
    rng = np.random.default_rng(SEED)
    observed = {
        letter: sample(panel(i), g, alpha, rng) for i, letter in ((0, "A"), (2, "C"))
    }
    results["second_AC"] = {"seed": SEED, "shots_per_setting": SHOTS, **observed}
    a, c = observed.values()
    assert a["exact"] - c["exact"] > 0.066 and a["unequal"] - c["unequal"] < -0.249
    assert a["estimated"] - c["estimated"] > a["bound"] + c["bound"]
    return results


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
