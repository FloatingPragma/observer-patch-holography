"""Independent material timing and retained heat at the same twelve enrolled addresses."""

import argparse
from itertools import combinations
import math

import numpy as np

from laboratory import HERE, candidate, cp, digest, registrations, save

N = 2**22
ROOT = 2 ** (1 / 3)
FAMILY = 2 * 2 * 2 * 30 * 2 + 48


def native_seams():
    return sorted(candidate.LABELLING)


def faces():
    edges = set(native_seams())
    return [
        t
        for t in combinations(range(12), 3)
        if all(k in edges for k in combinations(t, 2))
    ]


def species(a, w, modes):
    if a in (0, 5):
        s = ([0, 0, 1, 1] if a == 0 else [1, 2, 1, 2])[w]
        return np.r_[modes[:, s], np.zeros(3)]
    p = candidate.port_vectors()[0][a]
    return np.r_[np.zeros(3), p / np.linalg.norm(p)]


def choose_geometry(prob, intervals):
    result = []
    for vertex in range(12):
        total = 0.0
        upper = 0.0
        for face in faces():
            if vertex not in face:
                continue
            b, c = (x for x in face if x != vertex)
            edges = [
                tuple(sorted((vertex, b))),
                tuple(sorted((vertex, c))),
                tuple(sorted((b, c))),
            ]
            a, b, c = [1 / (2 * prob[i]) for i in edges]
            total += math.acos((a * a + b * b - c * c) / (2 * a * b))
            (l1, u1), (l2, u2), (l3, u3) = [
                [1 / (2 * intervals[i][1]), 1 / (2 * intervals[i][0])] for i in edges
            ]
            assert l1 + l2 > u3 and l1 + l3 > u2 and l2 + l3 > u1
            num = l1 * l1 + l2 * l2 - u3 * u3
            lower = min(num / (2 * x * y) for x in (l1, u1) for y in (l2, u2))
            upper += math.acos(max(-1, min(1, lower)))
        result.append([2 * math.pi - total, 2 * math.pi - upper])
    return result


def geometry_counts(seed, arm, setting, modes):
    rng = np.random.default_rng([seed, arm, setting])
    t = (-1, 1)[arm] / 24
    weights = np.array([4, 2, 2, 1]) / 9 + t * np.array([1, -1, -1, 1])
    switch = (0, 1 - 1 / ROOT)[setting]
    swap = np.eye(36).reshape(6, 6, 36).swapaxes(0, 1).reshape(36, 36)
    neg = (np.eye(36) - swap) / 2
    records = []
    prob = [{}, {}]
    intervals = [{}, {}]
    coupled = None
    for edge in native_seams():
        i, j = edge
        panel = np.zeros((4, 2, 2, 2))
        truth = []
        for w, weight in enumerate(weights):
            left, right = species(i, w, modes), species(j, w, modes)
            v = np.kron(left, right)
            dup = np.kron(left, left)
            q = candidate.probability(np.outer(v, v.conj()), neg)
            q = min(0.5, max(0, q))
            d = candidate.probability(np.outer(dup, dup.conj()), neg)
            assert abs(d) < 2e-14
            truth.append(q)
            for z, pz in enumerate((1 - switch, switch)):
                event = q * (1 - z)
                panel[w, z] = weight * pz * np.outer([1 - event, event], [1 - q, q])
        if edge == (0, 5):
            # Same prepared pair provides both range records and actual separate
            # retained cold receivers. Same ordinary clock as the two Gibbs lines.
            dist = np.zeros((4, 2, 2, 2, 3, 3))
            for w in range(4):
                a, b = ([0, 0, 1, 1][w], [1, 2, 1, 2][w])
                ga = np.eye(3)[0]
                pa = (ga + np.eye(3)[a]) / 2
                pb = (ga + np.eye(3)[b]) / 2
                dist[w] = panel[w, :, :, :, None, None] * np.outer(pa, pb)
            table = rng.multinomial(N, dist.ravel() / dist.sum()).reshape(dist.shape)
            coupled = table.tolist()
            counts = table.sum(axis=(-2, -1))
        else:
            counts = rng.multinomial(N, panel.ravel() / panel.sum()).reshape(4, 2, 2, 2)
        sums = counts.sum(axis=(0, 1))
        for k, hits in enumerate((sums[1].sum(), sums[:, 1].sum())):
            prob[k][edge] = hits / N
            intervals[k][edge] = cp(hits, N, FAMILY)
            expected = np.dot(weights, truth) * (1 - switch if k == 0 else 1)
            assert intervals[k][edge][0] < expected < intervals[k][edge][1]
        records.append(
            {"edge": list(edge), "word_switch_comparison_reference": counts.tolist()}
        )
    defects = [choose_geometry(p, ci) for p, ci in zip(prob, intervals)]
    for p in defects:
        assert min(x[1] for x in p) > 0
    return {
        "edges": records,
        "source_edge_joint_word_switch_signs_sink_levels": coupled,
        "angular_deficits_and_simultaneous_lower": defects,
    }, intervals


def run():
    _, m, _ = registrations()
    labs = []
    for seed in (19190505, 19190506):
        raw = []
        summary = []
        for arm in range(2):
            a, p = geometry_counts(seed, arm, 0, m)
            b, q = geometry_counts(seed, arm, 1, m)
            ratios = []
            for j in (0, 1):
                bounds = [
                    (p[j][e][0] / q[j][e][1], p[j][e][1] / q[j][e][0])
                    for e in native_seams()
                ]
                lower = max(x[0] for x in bounds)
                upper = min(x[1] for x in bounds)
                assert lower < (ROOT if j == 0 else 1) < upper
                ratios.append(
                    {
                        "common_edge_ratio": [lower, upper],
                        "homothetic_volume_ratio": [lower**3, upper**3],
                    }
                )
            raw.append([a, b])
            summary.append(ratios)
        labs.append({"seed": seed, "arms": raw, "relative_geometry_by_arm": summary})
    return {
        "design_sha256": digest(HERE / "DESIGN.md"),
        "opportunities_per_edge": N,
        "duplicate_probability": 1 - 1 / ROOT,
        "risk_family": FAMILY,
        "independent_readers": ["material_window", "unchanged_reference"],
        "labs": labs,
    }


if __name__ == "__main__":
    c = argparse.ArgumentParser(description=__doc__)
    c.add_argument("--write", action="store_true")
    r = run()
    save("geometry-and-energy.json", r, c.parse_args().write)
    for lab in r["labs"]:
        print(lab["seed"], lab["relative_geometry_by_arm"])
