"""Decode sharp charge assignments and simultaneous exchanges from exterior records."""

import argparse
import json
from fractions import Fraction as F
from itertools import combinations, product
from math import pi, sin, sqrt

import numpy as np
import sympy as sy

from ... import dynamics
from .rail_collar import HERE, LABELS, SCALE, Cut, digest

ALPHABET = (0, 1, -3)
CHANGES = tuple(sorted({y - x for x in ALPHABET for y in ALPHABET}))
LEAVES = (6, 8)
REPEATS = 11


def alphabet():
    return np.array(list(product(ALPHABET, repeat=11)), dtype=np.int64)


def digits(a):
    return [int(t) for t in a]


def key_count(rows):
    return len(np.unique(rows, axis=0))


class Reader:
    def __init__(self, cut):
        self.cut = cut
        assert tuple(dict.fromkeys(dynamics.CHARGE_THIRDS[:6])) == ALPHABET
        K = cut.lap
        det = K.det(method="domain-ge")
        cofactor = K.inv(method="DM")[:, 0] * det
        factor = sy.igcd(det, *cofactor)
        self.d = int(det / factor)
        self.w = cofactor / factor
        assert self.w.T * K == self.d * sy.eye(17)[0, :]
        self.edge = digits(cut.inc.T * self.w)
        self.home = digits(cut.paths * sy.Matrix(self.edge))
        assert 3 * sum(abs(w) for w in self.home) < 2**63
        self.priority = ix = sorted(range(10), key=lambda i: cut.tree[i][-1])
        self.groups = [
            tuple(ix[k] for k in row)
            for row in dynamics._layers([cut.edges[i] for i in ix])
        ]
        self.charts = {}
        for group in self.groups:
            lookup = {}
            for changes in product(CHANGES, repeat=len(group)):
                delta = (
                    sum(self.edge[i] * x for i, x in zip(group, changes, strict=True))
                    % self.d
                )
                if delta in lookup:
                    raise ValueError("Aliased change under the registered matching")
                lookup[delta] = changes
            self.charts[group] = lookup

    def name(self, i):
        return "".join(LABELS[j] for j in self.cut.tree[i][:2])

    def residue(self, m):
        if m.shape != (17, 1) or any(t.is_Integer is not True for t in m):
            raise ValueError("Integer terminal curls required")
        return int(self.w.dot(m)) % self.d

    def changes(self, before, after, matching):
        v = (after - before) % self.d
        if v not in self.charts[matching]:
            raise ValueError("Change outside the specified matching")
        return self.charts[matching][v]

    def moves(self, baseline, samples):
        """Infer the two signed differences from independent first-stop copies."""
        g = self.groups[0]
        shifts = [self.changes(baseline, x, g) for x in samples]
        diffs = []
        for e in LEAVES:
            possible = {row[g.index(e)] for row in shifts} - {0}
            if len(possible) > 1:
                raise ValueError("Incompatible first-release contrasts")
            diffs.append(next(iter(possible), 0))
        return tuple(diffs)

    def survey(self):
        a = alphabet()
        ends = np.asarray(self.cut.tree)[:, :2]
        gradients = a[:, ends[:, 1]] - a[:, ends[:, 0]]
        p = np.c_[a.sum(axis=1), a @ np.array(self.home, dtype=np.int64) % self.d]
        binary = (a != -3).all(axis=1)
        assert key_count(p[binary]) == int(binary.sum()) == 2048
        _, mult = np.unique(p, axis=0, return_counts=True)
        # The modular key is a function of the full unmasked curl vector.
        unmasked = a @ np.asarray(self.cut.paths * self.cut.inc.T, dtype=np.int64)
        full = key_count(np.c_[p[:, 0], unmasked[:, :6]])
        assert not unmasked[:, 6:].any() and full == len(mult)
        classes = {}
        for size in range(1, 4):
            for choice in combinations(self.groups[0], size):
                name = " ".join(self.name(i) for i in choice)
                classes[name] = key_count(np.c_[p, gradients[:, choice]])
        assert [name for name, v in classes.items() if v == len(a)] == [
            "AJ DL",
            "AJ DL BC",
        ]
        return {
            "words": len(a),
            "binary": int(binary.sum()),
            "baseline_classes": len(mult),
            "unmasked_curl_classes": full,
            "singletons": int((mult == 1).sum()),
            "maximum_class": int(mult.max()),
            "classes_with_contrasts": classes,
        }

    def solve(self, total, m, contrasts):
        """Return charges and terminal turns, checking the entire observed curl vector."""
        a = alphabet()
        keep = (a.sum(axis=1) == total) & ((a @ self.home) % self.d == self.residue(m))
        for e, d in zip(LEAVES, contrasts, strict=True):
            i, j = self.cut.tree[e][:2]
            keep &= a[:, j] - a[:, i] == d
        if keep.sum() != 1:
            raise ValueError("No unique sharp word with those readings")
        word = sy.Matrix(a[keep][0])
        turns = self.cut.lap.inv(method="DM") * (
            m - self.cut.inc * self.cut.paths.T * word
        )
        if any(x.is_Integer is not True for x in turns):
            raise ValueError("Outside the seventeen integer turns")
        return word, turns


def chances(reader):
    """Bound and independently compute unequal-charge exchange rates on both leaves."""
    assert dynamics.RATE == pi / 4 and dynamics.PHASE_DENOMINATOR == 108
    labels = dynamics.CHARGE_THIRDS
    rows = []
    z = F(355, 452) ** 2 + F(1, 24) ** 2
    assert 0 < z < 1
    lower = (F(314159, 400000) * (1 - z / 6 + z**2 / 120 - z**3 / 5040)) ** 2
    assert lower > F(499, 1000)
    for e in LEAVES:
        i, j = reader.cut.tree[e][:2]
        assert abs(sum(reader.cut.paths[:, e])) == 1
        for a, b in product(range(6), repeat=2):
            x, y = labels[a], labels[b]
            s = dynamics.Sector([(i, j)], {i: a, j: b}, [-y])
            w = s.swaps[0, 0]
            assert s.fluxes[w][0] == -x
            if x == y:
                continue
            freq = sqrt((pi / 4) ** 2 + F(x * x - y * y, 216) ** 2)
            rate = (pi / 4 * sin(freq) / freq) ** 2
            observed = abs(s.evolve(1)[w]) ** 2
            assert abs(observed - rate) < 1e-14 and observed >= float(lower)
            rows.append(float(observed))
    risk = 2 * F(501, 1000) ** REPEATS
    assert risk < F(1, 1000)
    return {
        "unequal_label_trials": len(rows),
        "minimum_rate": min(rows),
        "maximum_rate": max(rows),
        "rational_lower": str(lower),
        "copies": REPEATS,
        "miss_upper": str(risk),
        "miss_decimal": float(risk),
    }


def pulse(reader, word, seed):
    c = reader.cut
    turns = sy.Matrix([((j + 7) * (seed + 3)) % 37 - 18 for j in range(17)])
    trace = c.follow(c.opening(word, turns))
    data = c.surface(trace[:3], SCALE)
    curls = [p.invert(data[name], round_curls=True) for name, p in c.views.items()]
    assert curls[0] == curls[1]
    return reader.residue(curls[0]), curls[0], turns


def first_trial(reader):
    """Test the full one-matching sector against the local product law and the exterior reader."""
    c = reader.cut
    active = reader.groups[0]
    order = reader.priority
    q = [int(i in (1, 2, 4)) for i in range(11)]
    flux = c.paths.T * sy.Matrix(q)
    sector = dynamics.Sector(
        [c.edges[i] for i in order],
        dict(zip(c.homes, q, strict=True)),
        [int(flux[i]) for i in order],
    )
    assert tuple(order[i] for i in sector.layers[0]) == active
    baseline, m, turns = pulse(reader, q, 0)
    trial = []
    draws = []
    for ix, prob in enumerate(abs(sector.evolve(1)) ** 2):
        if prob < 1e-15:
            continue
        word = [sector.words[ix][sector.owners.index(h)] for h in c.homes]
        final, _, _ = pulse(reader, word, ix + 1)
        delta = reader.changes(baseline, final, active)
        assert (
            tuple(int(sector.fluxes[ix][order.index(e)] - flux[e]) for e in active)
            == delta
        )
        product_prob = 1.0
        for e, y in zip(active, delta, strict=True):
            i, j = c.tree[e][:2]
            edge = dynamics.Sector([(i, j)], {i: q[i], j: q[j]}, [int(flux[e])])
            product_prob *= abs(edge.evolve(1)[int(y != 0)]) ** 2
        assert abs(prob - product_prob) < 1e-13
        draws.append(final)
        trial.append(
            {"change": list(delta), "residue": final, "probability": float(prob)}
        )
    assert (
        len(draws) == len(set(draws)) == 8
        and abs(sum(r["probability"] for r in trial) - 1) < 1e-13
    )
    restored, mask = reader.solve(sum(q), m, reader.moves(baseline, draws))
    assert restored == sy.Matrix(q) and mask == turns
    return {
        "initial": q,
        "baseline": baseline,
        "initial_curls": digits(m),
        "mask": digits(turns),
        "outcomes": trial,
    }


def invisible(reader):
    c = reader.cut
    star = [1, -3, 1, 0, 0, 0, 0, 1, 0, 0, 0]
    assert sum(star) == 0
    e = c.opening(star)
    assert any(e[d] for d in c.edges)
    assert not any(e[d] for d in c.read_edges)
    assert not any(c.follow(e)[1][1])
    for j, q in enumerate([star, [0] * 11]):
        start, curls, mask = pulse(reader, q, j + 11)
        after = q.copy()
        after[1], after[7] = after[7], after[1]
        end, _, _ = pulse(reader, after, j + 13)
        decoded, turns = reader.solve(0, curls, reader.moves(start, [end]))
        assert decoded == sy.Matrix(q) and turns == mask
        assert reader.changes(start, end, reader.groups[0]) == (
            (4, 0, 0) if j == 0 else (0, 0, 0)
        )
    return star


def make(mount=False):
    c = Cut(mount)
    r = Reader(c)
    c.meta["inputs"]["rail_collar.json"] = digest(HERE / "rail_collar.json")
    c.meta["inputs"]["dynamics.py"] = digest(HERE.parents[1] / "dynamics.py")
    return {
        "scope": "2a. Integer turns added only after stopping. Repeated sharp preparations on a fixed guide with known total. No neutral identity claim.",
        "source": c.meta,
        "order": LABELS,
        "coordinate_order": [r.name(i) for i in range(10)],
        "determinant": int(c.lap.det(method="domain-ge")),
        "modulus": r.d,
        "dual": digits(r.w),
        "edges": r.edge,
        "homes": r.home,
        "matching_sizes": {
            " ".join(r.name(i) for i in g): len(r.charts[g]) for g in r.groups
        },
        "inventory": r.survey(),
        "probability": chances(r),
        "equal_to_empty": invisible(r),
        "first_matching": first_trial(r),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify-mount", action="store_true")
    print(json.dumps(make(parser.parse_args().verify_mount), indent=2))
