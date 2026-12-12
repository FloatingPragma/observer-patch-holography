"""Rebuild the modular monopole controls without their entropy or release estimators."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction as Q
import json
from math import prod
from pathlib import Path

import mpmath as mp

from ....electric import repair_terms, swap_term
from .measure import HERE, sphere, compensation_tree, load, initial_field
from .translations import opening

EXPERIMENTS = HERE.parent.parent / "experiments"


def verify_masks(read, archive):
    row = sphere.mounted_rows(archive, 3000)
    at = sphere.services(row)
    roles, slots, words, charges, _ = opening(row, archive, "level202-r3000")
    tree, donors = compensation_tree(
        at, sorted(roles), {tuple(sorted((a, b))) for a in roles for b in at(a)}
    )
    outside = set(tree) - set(roles)
    outside_edges = sorted({tuple(sorted((u, v))) for u in outside for v in at(u)})
    traces = {}
    sectors = defaultdict(dict)
    for word, q in zip(words, charges):
        paths = [(word, ())]
        for t, (a, b) in enumerate([*slots, slots[0], slots[0]]):
            nextpaths = []
            for stocks, h in paths:
                for term in (
                    repair_terms(stocks[a], stocks[b])
                    if t < 5
                    else [swap_term(stocks[a], stocks[b])]
                ):
                    updated = list(stocks)
                    updated[a], updated[b] = term.left, term.right
                    assert (
                        Q(term.amplitude) ** 2 == Q(1, 4)
                        if t in (2, 4)
                        else Q(term.amplitude) ** 2 == 1
                    )
                    nextpaths.append(
                        (
                            tuple(updated),
                            h + ((tuple(updated), (term.flux, term.collar), (a, b)),),
                        )
                    )
            paths = nextpaths
        assert len(paths) == 16
        traces[word] = [h for s, h in paths]
        sectors[q][word[2], word[5]] = word
    squares = []
    for q, cells in sectors.items():
        first, second = map(set, zip(*cells))
        for a in first - {min(first)}:
            for b in second - {min(second)}:
                squares.append(
                    (
                        cells[a, b],
                        cells[min(first), min(second)],
                        cells[a, min(second)],
                        cells[min(first), b],
                    )
                )
    assert len(squares) == 30
    check_count = 0
    for evidence in read["source"]["menus"]:
        idx = [roles.index(read["owners"][k]) for k in evidence["group"]]
        group = {roles[k] for k in idx}
        edges = sorted({tuple(sorted((u, v))) for u in group for v in at(u)})
        projected = {}
        counts = Counter()
        ext_determined = {}
        oneprice = {}
        for word, charge in zip(words, charges):

            def view(w):
                return tuple(w[k] for k in idx)

            paths = traces[word]
            initial = initial_field(charge, roles, donors, tree, group, edges)
            full = initial_field(charge, roles, donors, tree, outside, outside_edges)
            hist = [
                (
                    initial,
                    view(word),
                    tuple(
                        (view(w), term if any(a in idx for a in edge) else ())
                        for w, term, edge in h
                    ),
                )
                for h in paths
            ]
            for h in hist:
                if 2 in idx and (5 in idx or 0 in idx):
                    assert ext_determined.setdefault(h, full) == full
            if not (2 in idx and (5 in idx or 0 in idx)):
                key = (charge, word[2] if 2 in idx else word[5])
                assert oneprice.setdefault(key, (Counter(hist), full)) == (
                    Counter(hist),
                    full,
                )
            projected[word] = hist
            counts.update(hist)
        assert len(counts) == evidence["histories"]
        sense = 2 in idx and 5 in idx and 0 not in idx and 1 not in idx
        assert sense == evidence["sees_charge"]
        z = {w: prod(counts[h] for h in hist) for w, hist in projected.items()}

        def D(w):
            return int(load(w[2]) != 1 or load(w[5]) != 1) if sense else 0

        for a, b, c, d in squares:
            assert Q(z[a] * z[b], z[c] * z[d]) == Q(2) ** (
                16 * (D(c) + D(d) - D(a) - D(b))
            )
            check_count += 1
    assert check_count == 1920


def witness(mu, radius, age):
    """Invert the exact proper-time integral for a particle released at rest."""
    if not mu:
        return radius
    sine, cosine = (mp.sin, mp.cos) if mu > 0 else (mp.sinh, mp.cosh)
    u = age * mp.sqrt(2 * abs(mu) / radius**3)
    angle = mp.findroot(lambda x: x + sine(2 * x) / 2 - u, u / 2)
    return radius * cosine(angle) ** 2


def verify_dust(out):
    base = json.loads(
        (EXPERIMENTS / "shared_source_closure/gravity-chain.json").read_text()
    )
    source = base["spherical_dust_control"]
    with mp.workdps(65):
        tick = mp.mpf(source["radius_tick"])
        assert len(out["endpoints"]) == 18
        for y in out["endpoints"]:
            arm = y["arm"]
            r, t = mp.mpf(y["radius"]), mp.mpf(y["age"])
            mu = sum(map(mp.mpf, source["source_counts"][arm])) * mp.mpf(
                source["supplied_gain"]
            )
            a, b = map(mp.mpf, out["mass_lengths"][arm])
            assert a <= mu <= b
            assert int(mp.nint(witness(mu, r, t) / tick)) == y["ticks"]
            lo, hi = y["forecast_ticks"]
            for value in (a, b):
                assert lo <= int(mp.nint(witness(value, r, t) / tick)) <= hi


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, default=sphere.DEFAULT)
    data = json.loads((EXPERIMENTS / "modular_monopole/readings.json").read_bytes())
    verify_masks(data, cli.parse_args().archive)
    verify_dust(data["distinct_dust_control"])
    print("Verified 1,920 rectangle identities and 18 releases at both mass limits")
