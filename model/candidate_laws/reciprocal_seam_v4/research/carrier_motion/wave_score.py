"""Open the other instruments after freezing the two remote predictions.

The extra age test uses only launch-standard readings for the dictionary
and excludes the reference station at both ends of every test passage.
"""

import json
from fractions import Fraction as Q
from itertools import combinations, permutations

import numpy as np

from . import compass_motion
from . import wave_map as wm
from .home_clock import LOCAL
from .registration import HERE, digest


def timestamp(data, t, names):
    def sample(i, j, n):
        if i == j:
            return 0
        table = data["signals"]
        k, sgn = (i + j, 1) if i + j in table else (j + i, -1)
        return sgn * round(Q(table[k][t][n - 1]) * data["bin_scale"])

    rng = range(1, 5)
    standards = {n: {i: sample("P", i, n) for i in names} for n in rng}
    levels = {
        (n, i + j): d[j] - d[i]
        for n, d in standards.items()
        for i, j in permutations(names, 2)
    }

    def read(x):
        return {tag for tag, num in levels.items() if abs(num - x) <= 3}

    estimates = []
    for n in rng:
        test = [
            (i, j, sample(i, j, n)) for i, j in permutations(names.replace("P", ""), 2)
        ]
        choices = [read(x) for i, j, x in test]
        assert all((n, i + j) in s for (i, j, _), s in zip(test, choices, strict=True))
        assert all({k for k, _ in s} == {n} for s in choices)
        estimates.append(
            {
                "unique": sum(
                    len(z) == 1 and x != 0
                    for (_, _, x), z in zip(test, choices, strict=True)
                ),
                "silent": sum(x == 0 for _, _, x in test),
            }
        )
    usable = []
    for i in rng:
        values = sorted([0] + [v for (j, _), v in levels.items() if j >= i])
        gap = int(min(np.diff(values)))
        if gap > 6:
            usable.append([i, gap])
    return {"pairs_each": len(test), "ages": estimates, "separable_from": usable}


def euclidean(lab):
    # Allow an arbitrary number of Euclidean dimensions and no lattice.
    # Set the first point at zero. Bound every squared residual off
    # the measured span via a candidate expansion in three arms.
    root = LOCAL[0]

    def d(a, b):
        return 0.0 if a == b else lab["measured"][wm.key(a, b)]

    base = lab["base"]
    G = np.array(lab["gram"])
    rhs = np.array(
        [[(d(i, root) + d(j, root) - d(i, j)) / 2 for j in LOCAL] for i in base]
    )
    coeff = np.linalg.solve(G, rhs).T
    residual = []
    for i, v in zip(LOCAL, coeff, strict=True):
        naive = d(root, i) - v @ G @ v
        radius = wm.D2 + wm.DG * (2 * sum(abs(v)) + sum(abs(v)) ** 2)
        assert naive >= -radius
        residual.append(float(naive + radius))
    # A dot product against each measured base column is small for each residual.
    # Expand the square of each difference including these cross terms.
    err = []
    for i, j in lab["held"]:
        a, b = map(LOCAL.index, [i, j])
        x, y = coeff[a], coeff[b]
        v = x - y
        length = v @ G @ v
        cross = 2 * wm.DG * sum(abs(v)) * (2 + sum(abs(x)) + sum(abs(y)))
        limit = (
            wm.DG * sum(abs(v)) ** 2
            + cross
            + (residual[a] ** 0.5 + residual[b] ** 0.5) ** 2
        )
        err.append(abs(lab["squares"][i + j] - length) + limit)
    return {"max_off_plane": max(residual) ** 0.5, "any_dimension_held_error": max(err)}


def score(lab, t, data, recorded, direct, compass):
    check = data["checks"][t]
    stations = data["stations"]
    names = check["names"]
    name = str.maketrans(names, LOCAL)
    labels = str.maketrans(LOCAL, names)

    def test(ij, raw):
        x = wm.square(lab["levels"], lab["clocks"], raw)
        return x - lab["squares"][wm.key(*ij)]

    spare = {k: test(k, v) for k, v in check["held"].items()}
    wrong = {k: test(k.translate(name), v) for k, v in check["departure"].items()}
    assert all(abs(v) < wm.D2 + lab["errors"][k] for k, v in spare.items())
    # The stock-and-port instrument, local clock and direct colour signs
    # did not participate in fitting either map.
    colour = stock = clock = 0.0
    for u, v in combinations(stations, 2):
        k = wm.key(*(u + v).translate(name))
        i, j = map(stations.index, [u, v])
        value = lab["squares"][k]
        for row in compass["surveys"].values():
            r = abs(value - row["squares"][i][j])
            assert r <= lab["errors"][k] + row["bounds"][i][j]
            stock = max(stock, r)
            for e in (u + v, v + u):
                if e in row["clock"] and k in lab["clocks"]:
                    a, b = lab["clocks"][k], row["clock"][e]
                    assert max(a["bounds"][0], b["bounds"][0]) < min(
                        a["bounds"][1], b["bounds"][1]
                    )
                    clock = max(clock, abs(a["interval"] - b["interval"]))
        (rec,) = [
            r for tag, r in direct["routes"]["X"].items() if tag[0] + tag[-1] == u + v
        ]
        for rule in compass_motion.RULES:
            r = abs(value - compass_motion.square(rec[rule]))
            assert r <= lab["errors"][k] + compass_motion.DS
            colour = max(colour, r)
    # Compare decoded moves BEFORE the open material labels are used.
    selected = []
    silent = 0
    for k, word in zip(recorded, data["opened"], strict=True):
        ij = (word[0] + word[-1]).translate(name)
        if k == ".":
            assert ij[0] == ij[1]
            silent += 1
        else:
            assert ij == k
            selected.append(k.translate(labels))
    # Every monitored word has at most one admissible history over
    # contacts involving the current holder. Idle layers are excluded.
    watched = terminal = 0.0
    seen = set()
    for i, paths in data["watched"].items():
        assert sum(paths.values()) == wm.N
        for word, count in paths.items():
            j = word[-1]
            tag = (i + j).translate(name)
            assert tag not in seen
            seen.add(tag)
            forecast = lab["paths"][tag]
            hist = forecast["history"].translate(labels)
            assert "".join(dict.fromkeys(word)) == "".join(dict.fromkeys(hist))
            p = forecast["probability"]
            watched = max(watched, abs(count / wm.N - p))
            terminal = max(
                terminal, abs(data["terminal"][i][stations.index(j)] / wm.N - p)
            )
    assert seen == set(lab["paths"])
    return {
        "moves": selected,
        "silent": silent,
        "ages": timestamp(data, t, names),
        **euclidean(lab),
        "held": spare,
        "departure": wrong,
        "colour_error": colour,
        "stock_error": stock,
        "clock_gap": clock,
        "monitored_gap": watched,
        "terminal_gap": terminal,
    }


def make():
    files = [
        HERE / (k + ".json")
        for k in ("wave_map", "wave_tests", "compass_ranges", "compass_forecast")
    ]
    maps, checks, direct, compass = [json.loads(f.read_bytes()) for f in files]
    assert checks["prediction"] == digest(files[0]) and maps["input"] == digest(wm.RAW)
    assert len({r["manifest_sha256"] for r in (maps, checks, direct, compass)}) == 1
    assert checks["trials"] == wm.N
    a = maps["receivers"]
    reads = {
        t: [wm.decode(a[t]["levels"], v) for v in col]
        for t, col in zip("AB", zip(*checks["field"], strict=True), strict=True)
    }
    tr = str.maketrans(LOCAL, maps["agreement"]["match"])
    assert [s.translate(tr) for s in reads["A"]] == reads["B"]
    labs = {t: score(a[t], t, checks, reads[t], direct, compass) for t in "AB"}
    moves = labs["A"].pop("moves")
    assert moves == labs["B"].pop("moves")
    return {
        "manifest_sha256": maps["manifest_sha256"],
        "inputs": {p.name: digest(p) for p in files},
        "aligned_passages": len(moves),
        "different_moves": len(set(moves)),
        "twice_gap": float(abs(np.diff(checks["twice"], axis=0)).max() / wm.N),
        "receivers": labs,
    }


if __name__ == "__main__":
    print(json.dumps(make(), separators=(",", ":")))
