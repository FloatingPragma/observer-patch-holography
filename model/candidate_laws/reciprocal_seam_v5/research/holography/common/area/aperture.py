"""Flux and dwell at observer 0's radius-two cut of the field-complete v5 tree."""

import json
import sys
from collections import Counter, defaultdict
from itertools import combinations
from math import exp
from pathlib import Path

import networkx as nx
import numpy as np
from flint import arb, arb_mat, ctx
from scipy.linalg import expm

from ..consensus import history, native, response
from ..echo import solve

HERE = Path(__file__).resolve().parent
ROOT = 1118
CUT = (7, 11, 13, 14, 15)
# Positive sign means smaller-home to larger-home when moving out of the ball.
SIGNS = (1, 1, -1, -1, -1)
LABELS = {4: (5, 1), -4: (1, 5), 3: (5, 4), -3: (4, 5), 0: (2, 1)}
N = 2**46
EPS = 6.0e-7
SEED = 202612170934
CENSOR = 256


def opening():
    reg, words, matched = response.load()
    tree = response.tree(reg)
    g = nx.Graph(reg["order"][k][1:] for k in tree["trees"][0])
    dist = nx.single_source_shortest_path_length(g, ROOT)
    inside = sorted(x for x, d in dist.items() if d <= 2)
    outside = sorted(set(reg["sites"]) - set(inside))
    cuts = {
        k: 1 if x in inside else -1
        for k in tree["trees"][0]
        for _, x, y in [reg["order"][k]]
        if (x in inside) != (y in inside)
    }
    assert cuts == dict(zip(CUT, SIGNS, strict=True)) and len(inside) == 8
    # Use each named sender's own count, including at the outside detector 796.
    rates = json.loads((response.HERE / "rates.json").read_text())
    counts = json.loads((response.HERE / "counts.json").read_text())
    observed = {}
    for s, col in counts["senders"].items():
        records = [native.decode(counts["n"], n, rates[s]) for n in col["counts"]]
        assert records == [[i] for i in range(len(words))]
        if int(s) in (796, ROOT):
            observed[s] = [[k, col["counts"][k]] for k in (matched, 350, 380)]
    assert set(map(int, counts["senders"])) == set(reg["sites"])
    cc = json.loads((response.HERE.parent / "stationarity/ceiling.json").read_text())
    cell = [words.index(tuple(v["fields"])) for v in cc["variants"]]
    assert cell == [347, 346, 341, 340] and matched == cell[-1]
    summary = {
        "manifest": reg["sha256"],
        "catalogue": reg["records"],
        "inside": inside,
        "outside": outside,
        "cut": CUT,
        "outward_signs": SIGNS,
        "archive": matched,
        "cell": cell,
        "consensus_count_denominator": counts["n"],
        "consensus_examples": observed,
    }
    return tree, words, summary


def exterior(reg, words, summary):
    """Retain peer loads from every incident primary, including the two parked links."""
    groups, observed, raw = history.histories()
    inputs = json.loads((response.HERE / "public.json").read_text())
    outside = set(summary["outside"])
    slots = [
        2 * k + i
        for k, (_, x, y) in enumerate(reg["order"])
        if x in outside or y in outside
        for i in range(2)
    ]
    slots.extend(i + 32 for i, x in enumerate(reg["sites"]) if x in outside)
    readings = {}
    uniform = defaultdict(list)
    for n, f in enumerate(words):
        data = groups[f]
        assert {"".join(map(str, s)): p for s, p in data.items()} == {
            s[0]: s[1] for s in inputs[n].values()
        }
        ext = Counter()
        for r, p in data.items():
            ext[tuple(r[k] for k in slots)] += p
        readings[n] = sorted(ext.values())
        if n in summary["cell"]:
            plus = slots + [32 + reg["sites"].index(ROOT)]
            assert len({tuple(r[k] for k in plus) for r in data}) == len(data)
        if len(ext) == len(data) and len(set(data.values())) == 1:
            uniform[tuple(f[k] for k in CUT), next(iter(data.values()))].append(n)
    assert raw == 1536 and sum(map(len, groups.values())) == 1150
    assert observed in groups[words[summary["archive"]]]
    twins = []
    for indices in uniform.values():
        for i, j in combinations(indices, 2):
            changes = [k for k in range(16) if words[i][k] != words[j][k]]
            if len(changes) == 1 and len(readings[i]) != len(readings[j]):
                assert changes == [9]
                twins.append([i, j, len(readings[i]), len(readings[j])])
    assert len(twins) == 12 and [350, 380, 2, 1] in twins
    assert [readings[i] for i in summary["cell"]] == [
        [4, 4, 8],
        [4, 4, 8],
        [4, 8],
        [4, 8],
    ]
    assert readings[350] == [8, 8] and readings[380] == [8]
    # One outside home 796 distinguishes all three when it also uses its field count.
    table = [
        [i, r[12], r[13], p] for i in (350, 380) for r, p in groups[words[i]].items()
    ]
    assert len({(i, x, y) for i, x, y, p in table}) == 3
    return {
        "archive_cell_external_masses": [readings[i] for i in summary["cell"]],
        "injective_fields": sum(
            len(readings[n]) == len(groups[f]) for n, f in enumerate(words)
        ),
        "one_internal_link_pairs": sorted(twins),
        "outside_796_edge6": sorted(table),
    }


def theory(field, j):
    with ctx.workprec(160):
        p = [
            solve.probability(j, sign * field[k])
            for k, sign in zip(CUT, SIGNS, strict=True)
        ]
        x, y, a, b, z = p
        total = x + y + a + b - a * b + z
        assert all(0 < r < 1 for r in p)
        return float(total), [float(r) for r in p]


def transfer(reg, field, j):
    """Read one v5 release list from a common sector based at observer 0."""
    sites = reg["sites"]
    keys = reg["trees"][0]
    edges = [tuple(sites.index(x) for x in reg["order"][k][1:]) for k in keys]
    label, bg = LABELS[j]
    word = [bg] * len(sites)
    word[sites.index(ROOT)] = label
    assert native.law.Q[bg] - native.law.Q[label] == j
    links = tuple(field[k] for k in keys)
    [((w, f, tape), z)] = native.law.primary(word, edges, links).items()
    assert z == 1 and w == tuple(word) and f == links and len(tape) == 14
    sector = native.law.Sector(edges, dict(enumerate(w)), f)
    ids = np.argsort([x.index(label) for x in sector.words])
    u = np.eye(len(sites), dtype=complex)
    for layer in sector.layers:
        gate = expm(-1j * sector._generator(layer))[ids][:, ids]
        u = gate @ u
    assert np.max(abs(u.conj().T @ u - np.eye(len(sites)))) < 1e-12
    return u


def interval_kernel(reg, field, j, inside):
    """A tree uses each edge once per list, so every source-destination path is unique."""
    signs = {k: s for _, _, k, s in response.topology(reg, ROOT)[1]}
    with ctx.workprec(160):
        m = [[arb(int(i == b)) for b in range(15)] for i in range(15)]
        for k in reg["trees"][0]:
            x, y = (reg["sites"].index(i) for i in reg["order"][k][1:])
            p = solve.probability(j, signs[k] * field[k])
            assert arb("0.4") < p < arb("0.6")
            for b in range(15):
                a, c = m[x][b], m[y][b]
                m[x][b], m[y][b] = (1 - p) * a + p * c, p * a + (1 - p) * c
        k = arb_mat([[m[i][b] for b in inside] for i in inside])
        rem = k**CENSOR
        assert sum(rem[i, b] for i in range(8) for b in range(8)) < arb("1e-10")
        return np.array([[float(a) for a in row] for row in m])


def passage(u, p, inside, outside, start, rng):
    """Measure accepted entries and censored residence on the fully monitored experiment."""
    assert np.max(abs(abs(u) ** 2 - p)) < 1e-12
    inject = p[np.ix_(inside, outside)]
    k = p[np.ix_(inside, inside)]
    # Sharp postselection in C's sector. An unrestricted input with the tag moved
    # and links unchanged would generally be a different sector.
    launch = np.eye(len(u))[:, start]
    access = []
    for _ in range(10):
        launch = u @ launch
        access.append(abs(launch[outside]) ** 2)
    access = np.array(access)
    choices = access.argmax(axis=0)
    lower = float(access.max(axis=0).min())
    assert lower > 1e-6
    flux = float(inject.sum())
    assert np.max(abs((np.eye(8) - k) @ np.ones(8) - inject.sum(axis=1))) < 1e-12
    # Tails are densities per exterior injection, before conditioning on entry.
    tail = inject.copy()
    survival = []
    for _ in range(CENSOR):
        survival.append(tail.sum(axis=0))
        tail = k @ tail
    sums = np.array(survival)
    # The exact omitted mean, summed over entrances, is 1^T K^CENSOR 1.
    missing = np.linalg.matrix_power(k, CENSOR).sum()
    assert abs(8 - missing - sums.sum()) < 1e-10 and missing < 1e-10
    # One multinomial per exterior preparation, outcomes zero to CENSOR.
    law = -np.diff(
        np.vstack([np.ones(len(outside)), sums, np.zeros(len(outside))]), axis=0
    )
    samples = []
    for col in law.T:
        weights = np.round(col, decimals=12)
        weights[0] += 1 - weights.sum()
        assert weights.min() >= 0 and np.sum(abs(weights - col)) < 1e-9
        samples.append(rng.multinomial(N, weights))
    samples = np.array(samples)
    n = N - samples[:, 0]
    duration = samples @ np.arange(1 + CENSOR)
    assert np.max(abs(n / N - sums[0])) < EPS
    assert np.max(abs(duration / N / CENSOR - sums.sum(axis=0) / CENSOR)) < EPS
    volume = float(duration.sum() / N)
    hit = float(n.sum() / N)
    assert abs(volume - 8) < len(outside) * CENSOR * EPS + 1e-6
    assert abs(hit - flux) < len(outside) * EPS
    return {
        "access_turns": (choices + 1).tolist(),
        "min_postselection": round(lower, 8),
        "first_success": n.tolist(),
        "duration_total": duration.tolist(),
        "estimated_volume": round(volume, 9),
        "estimated_flux": round(hit, 10),
        "estimated_dwell": round(volume / hit, 9),
        "exact_dwell": round(8 / flux, 10),
        "cut_tail": round(float(missing), 12),
    }


def read_guard(trials, counts):
    """Calibration on B=0 alone. Predict reserved primary guard frequencies."""
    zero, one = (trials[i]["estimated_flux"] for i in (0, 2))
    assert zero - one > 0.00497
    p = (zero - sum(counts) / N) / (zero - one)
    return np.array([(1 - p) / 4, 1 / 4 + p / 12])


def blind_readings(rng, probes, trials):
    """Test independent primary single loads without using the field decoder."""
    source = json.loads(
        (response.HERE.parent / "stationarity/ceiling.json").read_text()
    )["survey"]
    q = np.array([4, 4, 3, 3]) / 14
    z = np.array([1, -1, -1, 1])
    w = np.array([-7, -9, 16, 0]) / 16
    a, b, d = source["interval_check"]["fixed_return"]["shift"]
    x = (w + ((a + b) / (2 * d)) * z) / 4
    cohorts = {}
    for name, variation in zip(
        (
            "reference",
            "plus",
            "minus",
            "same_work_plus",
            "same_work_minus",
            "same_return_plus",
            "same_return_minus",
        ),
        (0 * z, z, -z, w, -w, x, -x),
        strict=True,
    ):
        r = q + variation / 16
        rate = r @ np.array(probes[:4])
        hits = rng.binomial(N, rate)
        assert np.max(abs(hits / N - rate)) < EPS
        predicted = read_guard(trials, hits.tolist())
        held = (
            np.array(source["cohorts"][name]["held_singles_796_1118"])
            / source["trials"]
        )
        assert np.max(abs(predicted - held)) < 0.00043
        cohorts[name] = {
            "entrances": hits.tolist(),
            "predicted": predicted.round(11).tolist(),
            "held": held.round(11).tolist(),
        }
    return cohorts


def study():
    reg, words, out = opening()
    out["public"] = exterior(reg, words, out)
    out.update(seed=SEED, samples=N, epsilon=EPS, censor=CENSOR)
    inside = [reg["sites"].index(k) for k in out["inside"]]
    outside = [reg["sites"].index(k) for k in out["outside"]]
    start = reg["sites"].index(ROOT)
    rng = np.random.default_rng(SEED)
    tables = {}
    minus = []
    examples = out["cell"] + [350, 380]
    for j in LABELS:
        bank = []
        for i in examples:
            field = words[i]
            flux, p = theory(field, j)
            u = transfer(reg, field, j)
            transmitted = u[np.ix_(inside, outside)]
            observed = np.linalg.svd(transmitted, compute_uv=False) ** 2
            x, y, a, b, z = p
            expected = sorted([x, y, a + b - a * b, z, 0, 0, 0], reverse=True)
            assert np.max(abs(observed - expected)) < 1e-12
            if j == -4:
                minus.append(np.sum(abs(transmitted) ** 2, axis=0).round(13))
            record = passage(
                u, interval_kernel(reg, field, j, inside), inside, outside, start, rng
            )
            bank.append({"field": i, "flux": round(flux, 13), **record})
        assert bank[-1]["flux"] == bank[-2]["flux"]
        tables[str(j)] = bank
    out["trials"] = tables
    out["mixtures"] = blind_readings(rng, minus, tables["-4"])
    beta = {}
    for j in (4, -4, 3, -3, 0):
        f = [theory(words[i], j)[0] for i in out["cell"]]
        assert abs(f[0] + f[3] - f[1] - f[2]) < 1e-12
        beta[str(j)] = np.array([f[0], f[2] - f[0], f[1] - f[0]])
    beta["opposite_charge_average"] = (beta["4"] + beta["-4"]) / 2
    out["intercept_J_B"] = {k: v.round(14).tolist() for k, v in beta.items()}
    out["union_risk"] = (
        2
        * (len(LABELS) * len(examples) * 7 * 2 + 7 * 7)
        * exp(-2 * N * (EPS - 1e-9) ** 2)
    )
    assert out["union_risk"] < 1e-17
    return json.loads(json.dumps(out))


if __name__ == "__main__":
    path = HERE / "aperture.json"
    record = study()
    if sys.argv[1:] == ["--write"]:
        path.write_text(json.dumps(record, separators=(",", ":")) + "\n")
    else:
        assert len(sys.argv) == 1 and record == json.loads(path.read_text())
    print(record["public"])
    for name, trial in record["trials"].items():
        print(name, [x["flux"] for x in trial])
