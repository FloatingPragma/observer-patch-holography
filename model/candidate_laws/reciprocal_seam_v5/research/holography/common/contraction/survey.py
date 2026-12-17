"""Transmission and two independent readings of finite-depth volume."""

import json
from collections import Counter, defaultdict
from math import log, sqrt
from pathlib import Path

import networkx as nx
import numpy as np
from flint import arb, ctx
from scipy.linalg import expm

from ..consensus import response
from ..consensus.native import law
from ..echo.solve import probability

HERE = Path(__file__).resolve().parent
STOPS = (1, 2, 3, 4, 8, 16, 32)
TRIALS = 2**46
SEED = 202612170936
EPS = sqrt(26 / (2 * TRIALS)) + 1e-11
SETTINGS = (
    ("calibration", (0, 3), 1113, 1, 1113),
    ("enlarged", (0, 6), 1113, 1, 1113),
    ("central_reference", (0, 6), 1113, 1, 1118),
    ("observer_0", (0, 6), 1118, 2, 1118),
)
LABELS = {
    -4: (1, 5),
    -3: (4, 5),
    -1: (1, 4),
    0: (2, 1),
    1: (4, 1),
    3: (5, 4),
    4: (5, 1),
}


def region(reg, setting):
    _name, omitted, c, radius, origin = setting
    guide = response.tree(reg, omitted)
    sites = reg["sites"]
    edges = [reg["order"][k][1:] for k in guide["trees"][0]]
    graph = nx.Graph(edges)
    dist = nx.single_source_shortest_path_length(graph, c)
    box = sorted(x for x in dist if dist[x] <= radius)
    inner = [sites.index(x) for x in box]
    outer = [sites.index(x) for x in sites if x not in box]
    _, route, layers, _ = response.topology(guide, origin)
    signs = {k: sign for x, y, k, sign in route}
    assert signs[11] == 1 and signs[15] == -1 and 790 in box and 796 not in box
    return guide, origin, box, inner, outer, signs, layers


def transition(info, f, j):
    """Prediction from independent one-contact probabilities. Columns are launches."""
    guide, _, _, _inside, _outside, signs, _ = info
    sites = guide["sites"]
    w = np.eye(len(sites))
    for k in guide["trees"][0]:
        x, y = map(sites.index, guide["order"][k][1:])
        p = float(probability(j, signs[k] * f[k]))
        assert 0 < p < 1
        w[x], w[y] = (1 - p) * w[x] + p * w[y], p * w[x] + (1 - p) * w[y]
    return w


def physical(info, f, j):
    """Actual matched v5 contact gates. Keep all field records in the same sector."""
    guide, origin, _, _inside, _outside, _, layers = info
    sites = guide["sites"]
    indices = guide["trees"][0]
    edges = [tuple(map(sites.index, guide["order"][k][1:])) for k in indices]
    tag, bg = LABELS[j]
    word = [bg] * len(sites)
    word[sites.index(origin)] = tag
    assert law.Q[bg] - law.Q[tag] == j
    field = [f[k] for k in indices]
    [((w, l, t), z)] = law.primary(word, edges, field).items()
    assert list(w) == word and list(l) == field and len(t) == 14 and z == 1
    sector = law.Sector(edges, dict(enumerate(w)), l)
    assert len(sector.layers) == len(layers)
    u = np.eye(len(sites))
    for layer in sector.layers:
        u = expm(-1j * sector._generator(layer)) @ u
    idx = np.argsort([r.index(tag) for r in sector.words])
    return u[np.ix_(idx, idx)]


def volume(k, n):
    return len(k) - float(np.linalg.matrix_power(k, n).sum())


def sample(info, f, rng):
    """Independent simulated copies. Never feed one estimate to the other estimator."""
    _, _, _, inside, outside, _, _ = info
    d = len(inside)
    w = transition(info, f, -4)
    prop = physical(info, f, -4)
    actual = abs(prop) ** 2
    assert np.max(abs(actual - w)) < 1e-12
    pred = w[np.ix_(inside, inside)]
    k = actual[np.ix_(inside, inside)]
    incoming = actual[np.ix_(inside, outside)]
    assert np.linalg.matrix_power(pred, d).sum(axis=0).max() < 1 - 1e-7
    direct = np.ones(d) / d
    entry = incoming.sum(axis=1) / len(outside)
    tail = []
    exits = []
    for n in range(1, max(STOPS) + 1):
        direct = k @ direct
        exits.append(1 - float(direct.sum()))
        tail.append(float(entry.sum()))
        entry = k @ entry
    # One histogram of the outside cohort, including refused entries.
    freqs = -np.diff([1.0, *tail, 0.0])
    assert min(freqs) > -1e-14
    dwell = rng.multinomial(TRIALS, np.maximum(freqs, 0))
    rows = []
    for n in STOPS:
        yes = int(rng.binomial(TRIALS, exits[n - 1]))
        observed = d * yes / TRIALS
        durations = int(dwell @ np.minimum(np.arange(len(dwell)), n))
        surveyed = len(outside) * durations / TRIALS
        v = volume(pred, n)
        assert (
            abs(observed - v) < d * EPS and abs(surveyed - v) < len(outside) * n * EPS
        )
        rows.append([n, v, yes, durations])
    return pred, {
        "histogram": dwell.tolist(),
        "depths": rows,
        "mean_residence": d / rows[0][1],
    }


def support(reg, words):
    logged = json.loads((response.HERE / "public.json").read_text())
    grouped = defaultdict(dict)
    for i, f in enumerate(words):
        grouped[f[:11] + f[12:]][f[11]] = i
    pairs = []
    for row in grouped.values():
        if len(row) < 2:
            continue
        x, y = row[0], row[-3]
        u, v = logged[x], logged[y]
        assert (
            len(u) == len(v) + 1
            and len({r[1] for a in (u, v) for r in a.values()}) == 1
        )
        # 796 independently reads the single that is no longer available.
        assert reg["order"][11][2] == 796
        i = 2 * 11 + 1  # incoming at contact 11 before its own update
        assert sum(r[0][i] == "1" for r in u.values()) == 1
        assert not any(r[0][i] == "1" for r in v.values())
        pairs.append([x, y, len(u)])
    return logged, pairs


def check_rims(info, words, logged, pairs, delta):
    _guide, _, box, inside, outside, _signs, _ = info
    # Only final outside loads here. No answer from an interior monitor.
    channels = [32 + k for k in outside]
    certificates = []
    visibility = Counter()
    for x, y, d in pairs:
        visible = []
        for i in (x, y):
            receipts = {tuple(r[0][k] for k in channels) for r in logged[i].values()}
            visible.append(len(receipts))
        assert words[x][:11] + words[x][12:] == words[y][:11] + words[y][12:]
        ok = visible == [d, d - 1]
        visibility[f"{d}/{d - 1}" + ("/complete" if ok else "/partial")] += 1
        m, n = [transition(info, words[i], -4)[np.ix_(inside, inside)] for i in (x, y)]
        diff = n - m
        row = box.index(790)
        assert np.max(abs(np.delete(diff, row, axis=0))) < 1e-14
        assert np.min(diff) >= -1e-14 and diff[row, row] > 0
        assert abs(diff.sum() - delta) < 1e-14
        assert volume(m, 2) > volume(n, 2)
        certificates.append([x, y, d, *visible, volume(m, 2) - volume(n, 2)])
    return dict(visibility), certificates


def survey():
    reg, words, matched = response.load()
    rng = np.random.default_rng(SEED)
    logged, pairs = support(reg, words)
    cohorts = json.loads(
        (response.HERE.parent / "stationarity" / "ceiling.json").read_text()
    )
    levels = [words.index(tuple(v["fields"])) for v in cohorts["variants"]]
    assert levels == [347, 346, 341, 340] and matched == levels[3]
    delta = probability(-4, 0) - probability(-4, -3)
    assert arb("0.00498348227683") < delta < arb("0.00498348227684")
    eta = (arb(4) / 3).log() / delta
    report = {
        "manifest": reg["sha256"],
        "catalogue": reg["records"],
        "cell": levels,
        "trials": TRIALS,
        "seed": SEED,
        "eps": EPS,
        "delta": str(delta),
        "gain": str(eta),
        "pairs": len(pairs),
        "ratios": dict(Counter(str(d) for x, y, d in pairs)),
        "settings": {},
    }
    for setting in SETTINGS:
        name, omit, c, r, s = setting
        info = region(reg, setting)
        _, _, homes, inner, outer, _signs, layers = info
        visibility, cases = check_rims(info, words, logged, pairs, float(delta))
        matrices = []
        data = []
        for index in levels:
            k, obs = sample(info, words[index], rng)
            matrices.append(k)
            data.append(obs)
        assert np.array_equal(matrices[0], matrices[1])
        assert np.array_equal(matrices[2], matrices[3])
        a, b = matrices[0], matrices[2]
        assert (
            np.all(b >= a)
            and b[homes.index(790), homes.index(790)]
            > a[homes.index(790), homes.index(790)]
        )
        assert abs((b - a).sum() - float(delta)) < 1e-14
        probes = {}
        if name == "observer_0":
            for j in LABELS:
                areas = []
                for i in levels:
                    w = transition(info, words[i], j)
                    assert (
                        np.max(abs(w - abs(physical(info, words[i], j)) ** 2)) < 1e-12
                    )
                    areas.append(float(w[np.ix_(inner, outer)].sum()))
                probes[str(j)] = areas
            success = [
                j
                for j, (a0, a1, b0, b1) in probes.items()
                if abs(a0 - a1) + abs(b0 - b1) < 1e-12 and a0 - b0 > 1e-5
            ]
            assert success == ["-4"]
        effects = []
        for l in STOPS:
            beta = volume(a, l) - volume(b, l)
            assert beta > 0
            effects.append(
                [
                    l,
                    beta,
                    beta / log(4 / 3),
                    beta > 2 * len(homes) * EPS,
                    beta > 2 * len(outer) * l * EPS,
                ]
            )
        report["settings"][name] = {
            "omit": list(omit),
            "centre": c,
            "radius": r,
            "sector_root": s,
            "inside": homes,
            "layers": len(layers),
            "visibility": visibility,
            "cases": cases,
            "observations": data,
            "effects": effects,
            "controls": probes,
        }
    return report


def evaluate():
    with ctx.workprec(160):
        return survey()


if __name__ == "__main__":
    answer = evaluate()
    (HERE / "result.json").write_text(json.dumps(answer, indent=2) + "\n")
    print(answer["delta"], answer["gain"], answer["ratios"])
    for name, row in answer["settings"].items():
        print(name, row["visibility"], row["effects"][1])
