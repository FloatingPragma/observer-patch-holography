"""Can disjoint observer comparisons recover the joint colour signal?"""

from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, permutations, product
from pathlib import Path
import argparse
import json

import networkx as nx
import numpy as np

from ..field_tags import study as old

HERE = Path(__file__).resolve().parent
WORDS = tuple(product(range(1, 4), repeat=6))
DET = {k: int(v) for k, v in old.colour_arms()[0].items()}


def matchings(sites):
    if not sites:
        yield ()
        return
    i, *rest = sites
    for j in rest:
        for others in matchings([k for k in rest if k != j]):
            yield ((i, j),) + others


def layout(t, tips):
    # Only pairs of enrolled colour holders. No source flags enter.
    g = nx.Graph(t.seams)
    pairs = tuple(
        (i, j) for i, j in combinations(range(6), 2) if g.has_edge(tips[i], tips[j])
    )
    found = [m for m in matchings(range(6)) if set(m) <= set(pairs)]
    assert len(found) == 1

    def labels(v):
        return [[tips[i], tips[j]] for i, j in v]

    return {"contacts": labels(pairs), "selected": labels(found[0])}, found[0]


def contacts(t):
    _, pairs = layout(t, old.TIPS)
    assert pairs == ((0, 1), (2, 3), (4, 5))
    for x, y in product(range(1, 4), repeat=2):
        col = old.swap_term(x, y)
        assert (col.left, col.right, col.flux, col.amplitude) == (y, x, 0, 1)
    return pairs


def images(pairs):
    out = []
    for b in range(8):
        slots = list(range(6))
        for n, (i, j) in enumerate(pairs):
            if b >> n & 1:
                slots[i], slots[j] = slots[j], slots[i]
        out.append([tuple(w[i] for i in slots) for w in WORDS])
    return out


def monomial(edges):
    return tuple(sorted(tuple(sorted(pair)) for pair in edges))


def check_polynomial(source, maps):
    """Compare all coefficients before normalisation, including the zeros."""
    terms = Counter()
    for index, w in enumerate(WORDS):
        key = monomial((w[i], w[j]) for i, j in source)
        for b, m in enumerate(maps):
            terms[m[index], key] += (-1) ** b.bit_count()
    actual = {k: v for k, v in terms.items() if v}
    if not actual:
        return 0
    determinant = Counter()
    for p in permutations((1, 2, 3)):
        inversions = sum(i > j for i, j in combinations(p, 2))
        determinant[monomial(zip((1, 2, 3), p))] += (-1) ** inversions
    rhs = {(w, m): v * k for w, v in DET.items() for m, k in determinant.items()}
    for sign in (1, -1):
        if actual == {k: sign * v for k, v in rhs.items()}:
            return sign
    raise AssertionError("the six-colour amplitudes disagree")


def norm(coeff):
    # A + B*w + C*w^2 with w a primitive third root.
    a, b, c = coeff
    return a * a + b * b + c * c - a * b - b * c - c * a


def flags(source, maps, drift):
    """Raw Bell emissions. Keep all eight sign records, even on failed trials."""
    active = [n for n, w in enumerate(WORDS) if all(w[i] == w[j] for i, j in source)]
    table = {}
    for signs in product("EO", repeat=3):
        vals = {}
        for b, m in enumerate(maps):
            s = (-1) ** sum(v == "O" and (b >> i & 1) for i, v in enumerate(signs))
            for n in active:
                phase = (WORDS[n][source[0][0]] - 1) * drift
                vals.setdefault(m[n], [0] * 3)[phase] += s
        table["".join(signs)] = F(sum(map(norm, vals.values())), 64 * 27)
    assert sum(table.values()) == 1
    return table, {k: v for k, v in vals.items() if norm(v)}


def check_bases(vals):
    """Independent copies in a common chart and its three-point Fourier basis."""
    assert set(vals) == set(DET)
    total = sum(map(norm, vals.values()))
    assert total == 48
    inner = [sum(DET[k] * v[i] for k, v in vals.items()) for i in range(3)]
    fourier = 0
    for y in DET:
        out = [0] * 3
        for x, v in vals.items():
            j = sum((s - 1) * (t - 1) for s, t in zip(x, y, strict=True)) % 3
            for i, z in enumerate(v):
                out[(i + j) % 3] += z
        fourier += norm(out)
    return {
        "common": "1",
        "fourier": str(F(fourier, total * 729)),
        "overlap": str(F(norm(inner), 48 * total)),
    }


def selection(pairs):
    maps = images(pairs)
    rows = []
    counts = Counter()
    for source in matchings(range(6)):
        sign = check_polynomial(source, maps)
        hit = len(set(source) & set(pairs))
        assert bool(sign) == (hit == 0)
        clean, yes = flags(source, maps, 0)
        drift, bad = flags(source, maps, 1)
        assert drift["OOO"] == clean["OOO"] == F(abs(sign), 36)
        counts.update(clean)
        row = {
            "pairs": [[old.TIPS[i], old.TIPS[j]] for i, j in source],
            "shared": hit,
            "sign": sign,
            "flags": {k: str(v) for k, v in clean.items()},
            "drift_flags": {k: str(v) for k, v in drift.items()},
        }
        if sign:
            assert clean == drift
            row.update(clean=check_bases(yes), drift=check_bases(bad))
        rows.append(row)
    assert len(rows) == 15 and counts["OOO"] / 15 == F(2, 135)
    return {
        "contacts": [[old.TIPS[i], old.TIPS[j]] for i, j in pairs],
        "cases": rows,
        "crossed": sum(bool(r["sign"]) for r in rows),
        "pooled": {k: str(v / 15) for k, v in counts.items()},
        "reject": str(1 - counts["OOO"] / 15),
        "mixed_flags": "1/27",
        "mixed_overlap": "1/27",
        "independent_bound": "1/6",
    }


def run(mounted=False):
    from .references.study import run as reference_test

    t, c, _, div, _, sha = old.loc.src.chart(1, mounted)
    prev = (old.HERE / "result.json").read_bytes()
    data = json.loads(prev)
    assert (
        data["archive_sha256"] == sha and data["manifest_sha256"] == old.loc.src.PINS[0]
    )
    result = selection(contacts(t))
    # Recheck the two ordinary repairs on this same graph and gradient.
    m = old.Meter(nx.Graph(t.seams))
    q = np.zeros(80, object)
    q[list(old.TIPS)] = 1
    q[[32, 17]] = -3
    d = div.toarray().astype(int)
    f = d.T @ (m.exact @ q)
    assert not (c.toarray().astype(int).T @ f).any() and np.array_equal(
        d @ f, m.den * q
    )
    reports, counts, roles = old.services(t, d, f, m)
    assert roles == data["tags"] and counts == data["counts"]
    branches = {}
    for name, (charges, _) in sorted(reports.items()):
        cuts = [sum(charges[i] for i in group) for group in roles["groups"]]
        assert cuts == data["branches"][name]["cuts"]
        assert sum(cuts) == -charges[roles["probe"]]
        branches[name] = {
            "cuts": cuts,
            "companion": -sum(cuts),
            "per_attempt": str(
                F(result["pooled"]["OOO"]) * counts[name] / sum(counts.values())
            ),
        }
    from ...row_14.ordinary_mass import study as mass

    transfer = []
    for start in (46, 69):
        tips = (start, 49, 52, 56, 53, 55)
        rec, pairs = layout(t, tips)
        assert pairs == contacts(t)
        groups, _, _, mass_reports = mass.records(
            tips, t.seams, nx.Graph(t.seams), d, m
        )
        assert sorted(mass_reports) == sorted(branches)
        transfer.append({**rec, "groups": groups})
    return {
        "mass_layouts": transfer,
        "release": data["release"],
        "manifest_sha256": data["manifest_sha256"],
        "archive_sha256": sha,
        "previous_sha256": sha256(prev).hexdigest(),
        "selection": result,
        "groups": roles["groups"],
        "branches": branches,
        "references": reference_test(),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mounted", action="store_true")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    out = json.dumps(run(args.mounted), indent=2, ensure_ascii=False) + "\n"
    path = HERE / "result.json"
    if args.write:
        path.write_text(out)
    assert path.read_text() == out
    print("Checked 15 colour sources, all signs and all four charge readings.")
