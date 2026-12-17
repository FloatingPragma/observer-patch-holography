"""Three coloured endpoint comparisons per home. No path marks or port chart."""

import json
from itertools import combinations, permutations, product
from math import exp

import networkx as nx
import numpy as np

from . import compass_map as cm
from .registration import HERE, digest

INPUT = HERE / "local_axes_signs.json"
ECHO = HERE / "echo_map.json"
NAMES = HERE / "echo_checks.json"
PULSE = HERE / "joint_passage.json"
N = 2**48
EPS = 4e-7
S = range(3)
T = range(2)


def key(*x):
    return "".join(sorted(x))


def read(path):
    return json.loads(path.read_bytes())


def sign(row):
    z = np.array(row, dtype=float) / N
    assert z.sum() == 1 and z.min() >= 0
    h = 1 - z[0]
    if h < 0.05:
        raise ValueError("No resolved arrival")
    w = z[1:].reshape(-1, 3).sum(axis=0)
    return float((w[0] - w[1]) / h)


def match(panel):
    # A negative reading identifies an opposite. Infer the complete
    # permutation with two source settings and two receiving settings.
    q = np.array([[sign(panel[i][j]) for j in T] for i in T])
    if np.min(abs(q)) < 0.4:
        raise ValueError("Unresolved local polarity")
    choices = [
        p
        for p in permutations(S)
        if all((q[i, j] < 0) == (p[i] == j) for i, j in product(T, repeat=2))
    ]
    if len(choices) != 1:
        raise ValueError("No unique arm match")
    return choices[0], q


def reconstruct(h, team):
    stars = {x: cm.stock(t["counts"], t["channels"]) for x, t in team["stocks"].items()}
    gram = np.array(stars[h]["gram"])
    tree = nx.Graph()
    for r in team["contacts"]:
        a, b = r["launch"], r["responds"]
        perm, sub = match(r["bins"])
        tree.add_edge(a, b, source=a, slot=r["slot"], perm=perm, sub=sub)
    if not nx.is_tree(tree) or set(stars) != set(tree):
        raise ValueError("Incomplete local survey")
    frames = {h: np.eye(3, dtype=int)}
    words = {h: np.zeros(3, dtype=int)}
    for a, b in nx.bfs_edges(tree, h):
        row = tree[a][b]
        p = np.array(row["perm"])
        enc = row["source"] == a
        frames[b] = -frames[a][np.argsort(p) if enc else p]
        i = row["slot"]
        step = frames[a][i] if enc else -frames[b][i]
        words[b] = words[a] + step
    assert np.linalg.matrix_rank(list(words.values())) == 3
    errs = {
        x: float(np.max(abs(F @ gram @ F.T - np.array(stars[x]["gram"]))))
        for x, F in frames.items()
    }
    assert max(errs.values()) < 2 * cm.GRAM
    squares = {}
    errors = {}
    for x, y in combinations(sorted(words), 2):
        step = words[x] - words[y]
        squares[x + y] = float(step @ gram @ step)
        errors[x + y] = float(cm.GRAM * np.sum(abs(step)) ** 2)
    unit = [
        e
        for e, d in squares.items()
        if abs(d - 1) <= errors[e] and not tree.has_edge(*e)
    ]
    base = np.linalg.cholesky(gram)
    report = {
        "origin": h,
        "rank": stars[h]["rank"],
        "gap": stars[h]["gap"],
        "least": stars[h]["least"],
        "gram": gram.tolist(),
        "gram_error": cm.GRAM,
        "max_transported_gram_error": max(errs.values()),
        "basis": base.tolist(),
        "frames": {x: F.tolist() for x, F in frames.items()},
        "words": {x: w.tolist() for x, w in words.items()},
        "positions": {x: (w @ base).tolist() for x, w in words.items()},
        "squares": squares,
        "square_errors": errors,
        "remaining_unit": unit,
        "permutations": {
            a + b: list(p["perm"])
            for a, b, p in [
                (r["launch"], r["responds"], tree[r["launch"]][r["responds"]])
                for r in team["contacts"]
            ]
        },
    }
    return report, tree, frames, words


def make():
    raw = read(INPUT)
    assert (
        raw["manifest_sha256"]
        == "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47"
    )
    assert raw["trials"] == N
    scans = {h: reconstruct(h, t) for h, t in raw["labs"].items()}
    homes = {h: scan[0] for h, scan in scans.items()}
    p, w = homes["P"], homes["W"]
    # Match the three contacts of P from named arrivals alone.
    neighbors = sorted(scans["P"][1]["P"])
    a = np.array([scans["W"][3][x] - scans["W"][3]["P"] for x in neighbors])
    b = np.array([scans["P"][3][x] for x in neighbors])
    trans = np.rint(np.linalg.solve(a, b)).astype(int)
    assert np.array_equal(trans @ trans.T, np.eye(3))
    assert all(
        np.array_equal(scans["W"][3][x] @ trans + scans["P"][3]["W"], v)
        for x, v in scans["P"][3].items()
    )
    return {
        **{
            k: raw[k]
            for k in (
                "manifest_sha256",
                "names",
                "release",
                "run",
                "seed",
                "registration_sha256",
                "support",
                "trials",
            )
        },
        "input": digest(INPUT),
        "homes": homes,
        "W_to_P": trans.tolist(),
        "max_square_gap": max(
            abs(v - w["squares"][k]) for k, v in p["squares"].items()
        ),
    }


# Validation uses only reserved readings after the geometry has been built.
def alphabet(x):
    # The exact booked positive filters give these four responses.
    d = 1 / np.sqrt(5)
    found = [j for j in [-1, -d, d, 1] if abs(j - x) < 0.000003]
    if len(found) != 1:
        raise ValueError("Uncalibrated terminal filter")
    return found[0]


def orbit_reconstruction(h, team):
    # Independent of the four-setting inversion. Compare all received
    # fingerprints through each common neighbour's local triad.
    posts = team["contacts"] + team["reverse"]
    arrivals = {}
    slots = {}
    equivalence = nx.Graph()
    edges = nx.Graph()
    for x in team["stocks"]:
        equivalence.add_nodes_from((x, i) for i in S)
    least = 1.0
    for r in posts:
        a, b = r["launch"], r["responds"]
        slots[a, b] = r["slot"]
        edges.add_edge(a, b)
        table = []
        for i, row in enumerate(r["bins"]):
            descriptor = tuple(alphabet(sign(v)) for v in row)
            arrivals.setdefault((b, descriptor), []).append((a, i))
            table.append(descriptor)
        least = min(least, abs(float(np.linalg.det(table))))
    for group in arrivals.values():
        equivalence.add_edges_from(combinations(group, 2))
    components = sorted([sorted(c) for c in nx.connected_components(equivalence)])
    ix = {v: i for i, c in enumerate(components) for v in c}
    negative = {}
    pairs = {}
    for (a, b), i in slots.items():
        left, right = ix[a, i], ix[b, slots[b, a]]
        if left == right or negative.setdefault(left, right) != right:
            raise ValueError("Contradictory measured reversal")
        pairs.setdefault(tuple(sorted((left, right))), set()).add(key(a, b))
    if len(components) != 6 or len(negative) != 6 or len(pairs) != 3:
        raise ValueError("Reversals did not fix all three directions")
    names = {}
    for i in S:
        j = ix[h, i]
        names[j] = np.eye(3, dtype=int)[i]
        names[negative[j]] = -names[j]
    if len(names) != 6:
        raise ValueError("Home missing a direction")
    axes = {x: np.array([names[ix[x, i]] for i in S]) for x in edges}
    coords = {h: np.zeros(3, dtype=int)}
    for a, b in nx.bfs_edges(edges, h):
        coords[b] = coords[a] + axes[a][slots[a, b]]
    return (
        axes,
        coords,
        {
            "components": [[list(v) for v in group] for group in components],
            "opposite_witnesses": [sorted(q) for q in pairs.values()],
            "min_abs_determinant": least,
            "distinct_arrival_profiles": len(arrivals),
        },
    )


def constants(team, frames):
    # The data determine every entry of the cross-star table. Use
    # only settings already used for the local permutation.
    offset = np.zeros((3, 3))
    n = np.zeros((3, 3), int)
    for r in team["contacts"]:
        a, b = r["launch"], r["responds"]
        left, right = abs(frames[a][:2]), abs(frames[b][:2])
        _, q = match(r["bins"])
        n += left.T @ np.ones((2, 2), int) @ right
        offset += left.T @ q @ right
    assert np.all(n > 0)
    return np.clip(offset / n, -1, 1), n


def direct_angles(h, team, report):
    # No stock enters the first step. Two exactly antipodal columns
    # determine every off-diagonal entry at the launch site because
    # every pair contains at least one of these two indices.
    outgoing = team["contacts"] + team["reverse"]
    radius = 3 * EPS / 0.49
    largest = 0.0
    panels = {}
    for r in outgoing:
        a, b = r["launch"], r["responds"]
        assert max(row[0] / N for rows in r["bins"] for row in rows) < 0.51
        d = np.array([[sign(row) for row in rows] for rows in r["bins"]])
        exact = np.array([[alphabet(x) for x in row] for row in d])
        antipodes = {i: j for i, j in product(S, repeat=2) if exact[i, j] == -1}
        assert len(antipodes) == 2
        g = np.eye(3)
        for i, j in combinations(S, 2):
            u, v = (i, j) if i in antipodes else (j, i)
            g[i, j] = g[j, i] = -d[v, antipodes[u]]
        f = np.asarray(report["frames"][a])
        stock = f @ np.array(report["gram"]) @ f.T
        largest = max(largest, float(np.max(abs(stock - g))))
        panels[a + b] = g
    assert largest < cm.GRAM + radius
    direct = np.mean([g for k, g in panels.items() if k[0] == h], axis=0)
    gap = 0.0
    maximum = 0.0
    for pair, z in report["squares"].items():
        a, b = pair
        w = np.array(report["words"][a]) - report["words"][b]
        err = radius * (np.sum(abs(w)) ** 2 - w @ w)
        measured = w @ direct @ w
        assert abs(measured - z) < err + report["square_errors"][pair]
        maximum = max(maximum, float(err))
        gap = max(gap, abs(float(measured) - z))
    return {
        "home_gram": direct.tolist(),
        "off_diagonal_radius": radius,
        "panels": len(panels),
        "max_abs_stock_gap": largest,
        "max_square_radius": maximum,
        "max_square_stock_gap": gap,
    }


def check_panels(team, frames, pulse):
    d, n = constants(team, frames)
    calibration = 3 * EPS / 0.49
    reverse = {}
    data = {"template": d.tolist(), "populations": n.tolist()}
    for section in ("contacts", "reverse", "reserve"):
        errors = []
        gaps = []
        least = 1
        checked = 0
        wrong = []
        if section == "reserve":
            rows = [
                {"launch": k[0], "responds": k[1], "bins": v}
                for k, v in team[section].items()
            ]
        else:
            rows = team[section]
        for r in rows:
            a, b = r["launch"], r["responds"]
            if section != "reserve":
                if section == "contacts":
                    reverse[b + a] = match(r["bins"])[0][r["slot"]]
                else:
                    assert reverse[a + b] == r["slot"]
            prediction = abs(frames[a]) @ d @ abs(frames[b]).T
            for i, j in product(S, repeat=2):
                if section == "contacts" and i in T and j in T:
                    assert 1 - r["bins"][i][j][0] / N > 0.49
                    continue
                q = prediction[i, j]
                raw = r["bins"][i][j]
                value = sign(raw)
                least = min(least, abs(value))
                if q * value <= 0:
                    raise ValueError("Failed polarity prediction")
                err = abs(value - q)
                errors.append(float(err))
                assert err < calibration + (9 if section == "reserve" else 3) * EPS / (
                    1 - raw[0] / N
                )
                if section == "reserve":
                    measured = np.array(raw) / N
                    # Pr(+, -, unresolved) for the circular preparation.
                    z = np.array([(1 + q) ** 2 / 4, (1 - q) ** 2 / 4, (1 - q * q) / 2])
                    terminal = np.array(pulse[a + b][1]) / N
                    pred = np.r_[terminal[0], np.outer(terminal[1:], z).ravel()]
                    discrepancy = float(np.max(abs(pred - measured)))
                    assert discrepancy < 2 * EPS + calibration
                    gaps.append(discrepancy)
                    checked += len(pred)
                if q < 0:
                    wrong.append(abs(value + 1))
        data[section] = {
            "settings": len(errors),
            "min_abs_contrast": least,
            "max_error": max(errors),
            "raw_antipodal_max_error": max(wrong),
            "joint_bins": checked,
            "max_bin_error": max(gaps, default=None),
        }
    return data


def alternatives(h, team, report, tree):
    # Knowing both active slots leaves the two spare arms interchangeable.
    slots = {
        (r["launch"], r["responds"]): r["slot"]
        for r in team["contacts"] + team["reverse"]
    }
    order = list(nx.bfs_edges(tree, h))
    choices = [
        [p for p in permutations(S) if p[slots[a, b]] == slots[b, a]] for a, b in order
    ]
    assert all(len(u) == 2 for u in choices)
    maps = set()
    simple = set()
    close = set()
    allowed = 0
    for opts in product(*choices):
        frames = {h: np.eye(3, dtype=int)}
        points = {h: np.zeros(3, dtype=int)}
        passes = True
        for (a, b), p in zip(order, opts, strict=True):
            frames[b] = -frames[a][np.argsort(p)]
            points[b] = points[a] + frames[a][slots[a, b]]
            target = tree[a][b]
            perm = p if target["source"] == a else np.argsort(p)
            if tuple(perm) != tuple(target["perm"]):
                passes = False
        allowed += int(passes)
        sig = tuple(tuple(points[x]) for x in sorted(points))
        maps.add(sig)
        if len(set(sig)) == len(points):
            simple.add(sig)
            dy = points["Y"] - points["T"]
            unit_word = sum(abs(dy)) == 1
            unit_square = (
                abs(dy @ np.asarray(report["gram"]) @ dy - 1)
                <= report["gram_error"] * sum(abs(dy)) ** 2
            )
            assert unit_word == unit_square
            if unit_word:
                close.add(sig)
    return {
        "alignments": int(np.prod([len(p) for p in choices])),
        "word_maps": len(maps),
        "injective_maps": len(simple),
        "injective_with_TY_unit_word": len(close),
        "passing_signs": allowed,
    }


def external(h, report):
    t = {"P": "A", "W": "B"}[h]
    names = read(NAMES)["opened"][t]["names"]
    earlier = read(ECHO)["surveys"][t]["absence"]
    bad = 0
    worst = 0
    for pair, z in report["squares"].items():
        i, j = map(names.index, pair)
        error = abs(earlier["distances"][i][j] ** 2 - z)
        worst = max(error, worst)
        bad += int(
            error > report["square_errors"][pair] + earlier["squared_error"][i][j]
        )
    other = read(cm.RAW)["teams"]["P"]["visits"]["Y"]
    tree_edges = {key(*pair) for pair in report["permutations"]}
    observed = {
        key(x, y)
        for x, r in other.items()
        for y, n in zip(cm.M, r, strict=True)
        if x != y and n
    }
    extra = sorted(observed - tree_edges)
    assert extra == report["remaining_unit"] and not bad
    return {
        "echo_squares": len(report["squares"]),
        "max_square_disagreement": worst,
        "incompatible": bad,
        "extra_contacts": extra,
        "T_to_Y": other["T"][cm.M.index("Y")],
        "Y_to_T": other["Y"][cm.M.index("T")],
        "attempts": sum(other["T"]),
    }


def checks():
    raw = read(INPUT)
    output = HERE / "local_axes.json"
    assert make() == read(output)
    paths = [INPUT, output, ECHO, NAMES, PULSE, cm.RAW]
    assert all(
        read(path)["manifest_sha256"] == raw["manifest_sha256"] for path in paths
    )
    pulse = read(PULSE)["reserve"]["fields"]
    audits = {}
    for h, team in raw["labs"].items():
        result, tree, frames, words = reconstruct(h, team)
        axes, points, classes = orbit_reconstruction(h, team)
        assert all(
            np.array_equal(axes[i], frames[i]) and np.array_equal(points[i], words[i])
            for i in frames
        )
        audits[h] = {
            "held": check_panels(team, frames, pulse),
            "direct_angles": direct_angles(h, team, result),
            "independent_recovery": classes,
            "alternatives": alternatives(h, team, result, tree),
            "unmarked_surveys": external(h, result),
        }
    count = 2 * (9 * 144 + 16 * 9 * 4 + 2 * 9 * 13) + 2 * 5
    return {
        "manifest_sha256": raw["manifest_sha256"],
        "inputs": {p.name: digest(p) for p in paths},
        "labs": audits,
        "entry_tolerance": EPS,
        "entries": count,
        "sampling_bound": 2 * count * exp(-2 * N * (EPS - 1e-12) ** 2),
    }


if __name__ == "__main__":
    import sys

    print(
        json.dumps(
            checks() if "--checks" in sys.argv else make(), indent=2, allow_nan=False
        )
    )
