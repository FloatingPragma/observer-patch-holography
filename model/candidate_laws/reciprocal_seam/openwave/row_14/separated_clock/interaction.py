"""Same seats, same singlet opening, complementary assignments for the charged return."""

import argparse
from fractions import Fraction as F
from math import lcm
from itertools import combinations
import json

import numpy as np

from . import compare as c
from ..triple_balance.measure import contract

CUTS = list(combinations(range(6), 3))


def complement(cut):
    return tuple(i for i in range(6) if i not in cut)


def epsilon(t):
    if len(set(t)) != 3:
        return 0
    return (-1) ** sum(x > y for x, y in combinations(t, 2))


def colour():
    shapes = set()
    for p in (0, 1):
        words, _, v, active, *_ = contract(p)
        cols = {}
        for z in active:
            w = words[z][:9]
            i = w.index(4 + p) // 3
            key = (i, tuple(j for j, x in enumerate(w) if x >= 4))
            cols.setdefault(key, {})[tuple(x for x in w if x < 4)] = int(v[z, i])
        assert len(cols) == 81
        for ray in cols.values():
            first = ray[min(ray)]
            assert len(ray) == 48 and abs(first) == 1
            shapes.add(tuple(sorted((w, a * first) for w, a in ray.items())))
    assert len(shapes) == 1
    ray = shapes.pop()
    result = {}
    for cut in CUTS:
        s = sum(
            a * epsilon([w[i] for i in cut]) * epsilon([w[j] for j in complement(cut)])
            for w, a in ray
        )
        result[cut] = F(s * s, 48 * 36)
        assert result[cut] == (0 if len({i // 2 for i in cut}) == 3 else F(1, 3))
    return result


def assignments(q, cut):
    # Pair the companion side with the final majority in the N word.
    # That is the lower actually moved to 78 in compare.route.
    a = np.zeros_like(q)
    for k, w in enumerate(q):
        a[k, np.flatnonzero(w == 1)[list(cut)]] = 1
        a[k, np.flatnonzero(w == -3)[-1]] = -3
    b = q - a
    assert not np.any(a * b) and not np.any(a.sum(axis=1)) and not np.any(b.sum(axis=1))
    return a, b


def run():
    _, meter = c.input_sphere()
    sites = list(c.PATH) + [c.PROBE]
    g = meter.exact[np.ix_(sites, sites)]
    d = 18 * meter.den
    probs = colour()
    answers = []
    charge = [c.records(p) for p in (0, 1)]
    for duty in (2, 1):
        w = c.weight(duty)
        den = lcm(*(x.denominator for x in w.values()))
        weights = np.array([int(den * w[k]) for k in c.KEYS], dtype=object)

        def energy(q, r):
            m = (q.T * weights) @ r
            return F(sum((g * m).ravel()), d * den)

        total = [energy(q, q) for q in charge]
        rows = []
        for cut in CUTS:
            mutual = []
            for p, q in enumerate(charge):
                a, b = assignments(q, cut)
                t = 2 * energy(a, b)
                assert total[p] - t == energy(a, a) + energy(b, b)
                mutual.append(t)
            corrected = total[0] - total[1] - mutual[0] + mutual[1]
            rows.append(
                dict(
                    return_colours=cut,
                    two_singlets=str(probs[cut]),
                    mixed_N_P_x1e9=list(map(c.rounded, mutual)),
                    excess_x1e9=c.rounded(corrected),
                )
            )
        assert rows[0]["excess_x1e9"][0] > 0 > rows[-1]["excess_x1e9"][1]
        answers.append(
            dict(duty_x2=duty, whole_x1e9=c.rounded(total[0] - total[1]), cuts=rows)
        )
    return dict(manifest_sha256=c.sphere.MANIFESTS["level1"], measurements=answers)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    path = c.HERE / "interaction.json"
    text = json.dumps(run(), indent=2) + "\n"
    if parser.parse_args().write:
        path.write_text(text)
    assert path.read_text() == text
    print("All 20 colour assignments, both duties checked.")
