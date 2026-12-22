"""Independent two-cap checks. Forecast from prior packets before opening replies.

The optional full audit checks all raw versions, physical deliveries, constrained
opening draws and later offer coupling. Seeds are used only for custody.
"""

from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path
import json
import sys

import numpy as np

from ...chime import ports, sphere
from ...unison_loom import reader
from .. import law
from ..first_move.settings import isolated
from . import packet

HERE = Path(__file__).parent
ARMS = ("pp", "pm", "mp", "mm")
TESTS = ((47, 46, 45), (11, 9, 10))
FACES = sphere.sphere(1)
GRAPH = sphere.adjacency(FACES)
INCIDENCE = defaultdict(list)
for home, face in enumerate(FACES):
    for i, c in enumerate(face):
        INCIDENCE[tuple(sorted([c, face[i - 1]]))].append(home)
EDGES = np.array([INCIDENCE[k] for k in sorted(INCIDENCE)])
LOOKUP = {tuple(e): i for i, e in enumerate(EDGES)}
A, B = EDGES.T
CAPS = np.stack([(FACES == j).any(1).astype(int) for j in (4, 7)])
CUT = CAPS[:, A] - CAPS[:, B]
SIDE = np.flatnonzero(CUT.any(0))
D = np.eye(80)[A] - np.eye(80)[B]
E, V = np.linalg.eigh(D.T @ D)
MODES = D @ V[:, 1:4] / np.sqrt(E[1:4])
AXIS = (CUT[0] - CUT[1]) @ MODES
AXIS /= np.linalg.norm(AXIS)


def edge(i, j):
    return LOOKUP[tuple(sorted((i, j)))]


def design(q, arm):
    strict = np.array([1 if t == "p" else -1 for t in arm]) @ CUT
    initial = 1 - D.T @ strict
    donor = np.zeros(len(EDGES))
    for (h, d, b), sgn in zip(TESTS, (q, -q), strict=True):
        if d not in GRAPH[h] or b not in GRAPH[h]:
            raise ValueError("wrong probe")
        initial[d] += sgn
        donor[edge(h, d)] = sgn * (1 if h < d else -1)
    return initial.astype(int), strict, donor


def before(data, q, arm):
    start, strict, donor = design(q, arm)
    np.testing.assert_array_equal(start, data["initial"])
    ballot = data["ballot"].tolist()
    order = sorted(
        LOOKUP,
        key=lambda e: tuple(sorted((ballot[i] for i in e), reverse=True)),
        reverse=True,
    )
    expected = np.array(
        [sorted(row, key=ballot.__getitem__, reverse=True) for row in GRAPH]
    )
    np.testing.assert_array_equal(expected, data["lab"])
    # Every cut edge is a strict repair in the first slot at both ends.
    a, b = EDGES[SIDE].T
    np.testing.assert_array_equal(expected[a, 0], b)
    np.testing.assert_array_equal(expected[b, 0], a)
    if len(set(EDGES[SIDE].flat)) != 20 or not np.all(abs(start[a] - start[b]) == 2):
        raise ValueError("wrong cuts")
    words = data["words"].astype(int)
    flows = np.empty(len(EDGES), int)
    for i, j in LOOKUP:
        c = words[i, expected[i].tolist().index(j)]
        flows[edge(i, j)] = (c // 3) % 3 - c // 27
    np.testing.assert_array_equal(flows, strict + donor)
    loads = (words[:, 2] // 3) % 3
    np.testing.assert_array_equal(loads, start + D.T @ flows)
    if isolated(loads, GRAPH, order) != [11, 47]:
        raise ValueError("foreign influence")
    # Enumerate all fair signs by permanent edge address. On an isolated
    # first departure the peer entering the deciding contact must be single.
    preferences = []
    for (h, d, b), sgn in zip(TESTS, (q, -q), strict=True):
        if loads[h] != 1 + sgn or not np.all(loads[GRAPH[h]] == 1):
            raise ValueError("incorrect release")
        incident = sorted(edge(h, j) for j in GRAPH[h])
        ranking = sorted(
            incident,
            key=lambda e: (loads[A[e]] - loads[B[e]]) * data["close"][e],
            reverse=True,
        )
        destinations = []
        for mask in range(8):
            choice = h
            for e in ranking:
                winner = A[e] if mask & (1 << incident.index(e)) else B[e]
                if (winner == h) == (sgn < 0):
                    choice = int(A[e] + B[e] - h)
                    break
            destinations.append(choice)
        preferences.append(destinations)
    return np.array(
        [(preferences[0][mask % 8], preferences[1][mask // 8]) for mask in range(64)]
    )


def locked(section):
    prior = packet.read(section)
    forecasts = {}
    for name, settings in prior.items():
        seed, sign, arm, *extra = name.split("_")
        key = (int(seed), int(sign), arm)
        forecast = before(settings, int(sign), arm)
        if key in forecasts:
            np.testing.assert_array_equal(forecast, forecasts[key])
        forecasts[key] = forecast
    return forecasts, prior


def numerator(forecasts, seed, q):
    a, b, c, d = (forecasts[seed, q, k] for k in ARMS)
    for u, v, h in ((a, b, 0), (c, d, 0), (a, c, 1), (b, d, 1)):
        np.testing.assert_array_equal(u[:, h], v[:, h])

    def entries(items):
        return int(np.all(items == [45, 10], axis=1).sum())

    return entries(b) + entries(c) - entries(a) - entries(d)


def choose(forecasts):
    # Freeze the prediction from the 24 prior histories, before replies.
    seeds = list(range(1591001, 1591025))
    values = {
        q: {seed: numerator(forecasts, seed, q) for seed in seeds} for q in (1, -1)
    }
    ties = {
        q: [seed for seed in seeds if abs(g[seed]) == max(map(abs, g.values()))]
        for q, g in values.items()
    }
    chosen = {q: min(v) for q, v in ties.items()}
    f = json.loads((HERE / "forecast.json").read_bytes())
    for q, g in values.items():
        if f["selected"][str(q)] != chosen[q] or any(
            f["numerator"][str(q)][str(k)] != -v for k, v in g.items()
        ):
            raise ValueError("changed selection")
    for (seed, q, arm), p in forecasts.items():
        ref = f["rows"][f"{seed}_{q}_{arm}"]
        for i, (h, _, b) in enumerate(TESTS):
            counts = Counter(p[:, i])
            if (
                sorted(GRAPH[h], key=counts.get, reverse=True) != ref[i]["order"]
                or counts[b] != 8 * ref[i]["entry"]
            ):
                raise ValueError("wrong rank")
    return chosen, {
        str(q): dict(
            seed=seed,
            tied=ties[q],
            positive_backgrounds=sum(x > 0 for x in values[q].values()),
            numerator=values[q][seed],
            reversed_same_background=values[-q][seed],
        )
        for q, seed in chosen.items()
    }


def observed(reply):
    destinations = []
    mask = 0
    for j, (h, d, b) in enumerate(TESTS):
        for k, e in enumerate(sorted(edge(h, i) for i in GRAPH[h])):
            if reply["lo"][e] > reply["hi"][e]:
                mask += 1 << (3 * j + k)
        recipient = h
        for i, c in zip(reply["lab"][h], reply["words"][h], strict=True):
            if c in (68, 12):
                recipient = int(i)
                word = reply["words"][i, reply["lab"][i].tolist().index(h)]
                if word != (52 if c == 68 else 28):
                    raise ValueError("missing endpoint")
                break
            if c not in (10, 70):
                raise ValueError("loss before decision")
        destinations.append(recipient)
    return mask, tuple(destinations)


def review(section, forecasts, chosen, results):
    replies = packet.read(section, True)
    free = replies if section == "free" else packet.read("free", True)
    masks = defaultdict(list)
    table = defaultdict(Counter)
    packets = defaultdict(list)
    pairs = defaultdict(list)
    for name, reply in replies.items():
        seed, sign, arm, *extra = name.split("_")
        q = int(sign)
        seed = int(seed)
        k = (seed, q, arm)
        index, out = observed(reply)
        if section != "free":
            ref = free[name.rsplit("_", 1)[0]]
            # Assignment only sorts the pair of measured values on each edge.
            np.testing.assert_array_equal(
                np.sort([reply["lo"], reply["hi"]], axis=0),
                np.sort([ref["lo"], ref["hi"]], axis=0),
            )
        if section != "free" and (
            seed != chosen[-q if section == "reverse" else q]
            or extra != [f"{index:02d}"]
        ):
            raise ValueError("wrong assigned bits")
        np.testing.assert_array_equal(forecasts[k][index], out)
        masks[k].append(index)
        table[k][out] += 1
        pairs[(seed, q, tuple(extra))].append(index)
        _, strict, donor = design(q, arm)
        received = ((reply["lo"] + reply["hi"]) / 2 - donor) @ MODES
        packets[k].append(
            [
                strict @ MODES @ AXIS,
                received @ AXIS,
                np.linalg.norm(strict @ MODES) ** 2 / 12,
                np.linalg.norm((strict + donor) @ MODES) ** 2 / 12,
            ]
        )
    if any(len(v) != 4 or len(set(v)) != 1 for v in pairs.values()):
        raise ValueError("uncoupled quartet")
    for key, prob in forecasts.items():
        if section != "free":
            if sorted(masks[key]) != list(range(64)) or table[key] != Counter(
                map(tuple, prob)
            ):
                raise ValueError("not exhaustive")
    summary = {}
    for q in (1, -1):
        joint = []
        mismatch = []
        counts = []
        section_result = results[section]["summary"][str(q)]
        for arm in ARMS:
            sets = [key for key in forecasts if key[1:] == (q, arm)]
            outcomes = [x for k in sets for x in table[k].elements()]
            X, Y = (np.array(outcomes) == [45, 10]).T
            observed_values = np.mean([X, Y, X & Y, X ^ Y], axis=1)
            joint.append(int((X & Y).sum()))
            mismatch.append(int((X ^ Y).sum()))
            counts.append(len(outcomes))
            U, W = (np.vstack([forecasts[k] for k in sets]) == [45, 10]).T
            prior = np.mean([U, W, U & W, U ^ W], axis=1)
            if section != "free":
                np.testing.assert_array_equal(prior, observed_values)
            np.testing.assert_allclose(
                [prior, observed_values],
                section_result["arms"][arm],
                rtol=0,
                atol=1e-13,
            )
            unit = np.mean([packets[k][0] for k in sets], axis=0)
            np.testing.assert_allclose(
                unit, section_result["cost"][arm], rtol=0, atol=1e-10
            )
        summary[str(q)] = dict(
            n_per_arm=counts,
            joint=joint,
            only_one=mismatch,
            same=joint[0] + joint[3],
            opposite=joint[1] + joint[2],
        )
    return summary


def custody(seed, q, arm, assigned, info, tape):
    """Reproduce stream positions only as a post-forecast archive check."""
    rng = np.random.default_rng(seed)
    rng.integers(7, size=80)
    raw = rng.permutation(80)
    endpoints = set(EDGES[SIDE].ravel())
    inside = set(np.flatnonzero(CAPS.any(0)))
    remaining = set(range(80))
    groups = [
        {47, 11},
        endpoints - inside,
        {45, 10},
        inside,
        {46, 44, 9, 8},
        remaining.copy(),
    ]
    ranking = []
    for group in groups:
        ranking.extend(sorted(group & remaining, key=raw.__getitem__, reverse=True))
        remaining -= group
    np.testing.assert_array_equal(np.argsort(info["ballots"])[::-1], ranking)
    mesh = reader.layout(info)
    np.testing.assert_array_equal(mesh.pair, EDGES)
    _, strict, donor = design(q, arm)
    max_error = 0
    for t in range(info["passes"]):
        draw = rng.normal(size=(2, len(EDGES))) * np.sqrt(6)
        loop = rng.normal(size=(42, 4)) * np.sqrt(3)
        err = rng.normal(size=len(EDGES)) * np.sqrt(3)
        if t == 0 or (t == 1 and assigned is not None):
            for j, (h, d, b) in enumerate(TESTS):
                for i, e in enumerate(sorted(edge(h, k) for k in GRAPH[h])):
                    if t == 0:
                        if e == edge(h, b):
                            continue
                        large = (q if j == 0 else -q) > 0
                        lower_larger = large == (h == A[e])
                    else:
                        lower_larger = bool(assigned & (1 << (3 * j + i)))
                    sorted_pair = sorted(draw[:, e], reverse=lower_larger)
                    draw[:, e] = sorted_pair
        observed = np.array([tape["lo"][t], tape["hi"][t]])
        error = max(abs((observed[0] - observed[1]) - (draw[0] - draw[1])))
        max_error = max(max_error, float(error))
        if t == 0:
            np.testing.assert_array_equal(observed, draw)
            pulse = reader.pulses(ports.H[mesh.port], (draw[0] - draw[1]) / np.sqrt(12))
            traces, gradient = reader.loops_and_gradient(mesh, pulse)
            electrical = (
                strict
                + donor
                - np.trace(gradient[:, :3, :3], axis1=1, axis2=2).imag / 3
            )
            np.testing.assert_allclose(
                traces + loop, tape["rate"][0], atol=1e-11, rtol=0
            )
            np.testing.assert_allclose(
                electrical + err, tape["close"][0], atol=1e-11, rtol=0
            )
        if t == 1:
            np.testing.assert_allclose(observed, electrical + draw, atol=1e-11, rtol=0)
    if max_error > 1e-11:
        raise ValueError("changed offer stream")
    return max_error


def raw(root, section):
    folder = root / section
    pin = (folder / "manifest.json").read_bytes()
    if pin != (HERE / "view" / section / "manifest.json").read_bytes():
        raise ValueError("different booking")
    cases = json.loads(pin)["cases"]
    head = packet.read(section)
    answers = packet.read(section, True)
    error = 0
    writes = 0
    for key, trial in cases.items():
        p = folder / key
        for name, digest in trial["files"].items():
            if sha256((p / name).read_bytes()).hexdigest() != digest:
                raise ValueError("corrupt trial")
        seed, q, arm, *bits = key.split("_")
        info = json.loads((p / "home.json").read_bytes())
        if (
            info["level"] != 1
            or info["seed"] != int(seed)
            or info["passes"] != trial["writes"]
            or info["strict_repairs"] != 11
        ):
            raise ValueError("wrong preparation")
        with np.load(p / "pass.npz") as m, np.load(p / "versions.npz") as v:
            tape, book = dict(m), dict(v)
        law.audit(info, tape, book)
        for h, label in zip((0, 79, 47, 11), trial["seals"], strict=True):
            log, measured, _, receipt = law.deliver(info, tape, book, h)
            if receipt != label or receipt["receiver"] != h or "seed" in log:
                raise ValueError("wrong receiver")
            words = sphere._codes(log).reshape(80, -1, 3)
            for k, expected in enumerate((head[key], answers[key])):
                np.testing.assert_array_equal(expected["words"], words[:, k])
                for col in ("lab", "close") if k == 0 else ("lab", "lo", "hi"):
                    np.testing.assert_array_equal(expected[col], measured[col][k])
            np.testing.assert_array_equal(head[key]["ballot"], log["ballots"])
            np.testing.assert_array_equal(head[key]["initial"], log["initial_loads"])
        error = max(
            error,
            custody(
                int(seed), int(q), arm, int(bits[0]) if bits else None, log, measured
            ),
        )
        writes += log["passes"]
    return dict(
        sha256=sha256(pin).hexdigest(),
        trials=len(cases),
        active_writes=writes,
        receivers=[0, 79, 47, 11],
        max_offer_contrast_error=error,
    )


def report(root=None):
    original = (HERE / "results.json").read_bytes()
    results = json.loads(original)
    reverse = (HERE / "reverse.json").read_bytes()
    results["reverse"] = json.loads(reverse)
    forecasts, settings = locked("free")
    chosen, selection = choose(forecasts)
    panels = {"free": forecasts}
    for section in ("all", "reverse"):
        full, assigned = locked(section)
        for key, u in assigned.items():
            reference = settings[key.rsplit("_", 1)[0]]
            for name, data in u.items():
                np.testing.assert_array_equal(reference[name], data)
        for k, data in full.items():
            np.testing.assert_array_equal(data, forecasts[k])
        panels[section] = full
    out = dict(
        results=sha256(original).hexdigest(),
        reverse_results=sha256(reverse).hexdigest(),
        arm_order=ARMS,
        selection=selection,
    )
    for section, pred in panels.items():
        out[section] = review(section, pred, chosen, results)
    if root is not None:
        out["custody"] = {section: raw(root, section) for section in panels}
    return out


if __name__ == "__main__":
    print(
        json.dumps(
            report(Path(sys.argv[1]) if len(sys.argv) > 1 else None),
            indent=1,
            allow_nan=False,
        )
    )
