"""Simulated pooled sign banks, binary occupation, field meters and withheld clocks."""

from collections import defaultdict

import numpy as np

from ... import records, replay
from .. import branches, guides, observe, trees
from . import inverse

SEED = 32700511


def draw(rng, probability):
    if np.min(probability) < -1e-8 or np.max(probability) > 1+1e-8:
        raise ArithmeticError("invalid frequency")
    return rng.binomial(inverse.COPIES, np.round(np.clip(probability, 0, 1), 8)).tolist()


def minus(table, pairs):
    """Probability of the antisymmetric outcome of each whole exchange.

    Rows follow the charge, columns the vacancy. A swap permutes both axes
    and carries the links fixed by their common exterior.
    """
    i, j = pairs
    rows = (abs(table[i]-table[j])**2).sum(axis=1)
    cols = (abs(table[:, i]-table[:, j])**2).sum(axis=0)
    # At the two shared placements subtract the double count, retaining
    # precisely the squared difference between their orientations.
    return (rows+cols-abs(table[i, j]+table[j, i])**2)/2


def snapshots(tree, source, mark, stops):
    model = tree.release(source, mark=mark)
    n = len(tree.homes)
    x, y = guides.placements(n)
    v = trees.launch(tree)
    table = np.zeros((n, n, 2), complex)
    table[x, y] = v
    gates = model.gates(tree)
    pairs = np.array(tree.edges).T
    signs = np.zeros((2, n-1, 2))
    for t in range(1, max(stops)+1):
        for group, g in zip(tree.groups, gates, strict=True):
            ids = list(group)
            active = pairs[:, ids]
            signs[0, ids] += minus(table, active)
            v = g @ v
            table[x, y] = v
            signs[1, ids] += minus(table, active)
        if t in stops:
            p = (abs(table)**2).sum(axis=1)
            assert np.max(abs(p.sum(axis=0)-1)) < 1e-8
            yield t, signs/t, p, model.flux


def tails(tree, probabilities):
    result = probabilities.copy()
    for j in range(len(tree.homes)-1, 0, -1):
        result[tree.parents[j-1]] += result[j]
    return result[1:]


def register(rng, tree):
    n = len(tree.homes)
    short = tree.path.level == 202
    sender = 8 if short else 40
    stops = (5, 11) if short else (30, 60)
    p0 = np.zeros((n, 2))
    np.add.at(p0, guides.placements(n)[0], abs(trees.launch(tree))**2)
    a = tails(tree, p0)
    cases = defaultdict(dict)
    for mark in (5, 1):
        for source in branches.SOURCES:
            for t, signs, p, flux in snapshots(tree, source, mark, stops):
                z = tails(tree, p)
                # Independent copies report the total squared-field price through
                # a randomized binary question. Keep this instrument with the key.
                price = np.sum(flux**2, axis=1)
                span = int(max(price)-min(price))
                meter = (price-min(price))/max(1, span)
                for launch in range(2):
                    bank = dict(reference=flux[0].tolist(),
                                start=draw(rng, a[:, launch]),
                                local=draw(rng, z[:sender-1, launch]),
                                before=draw(rng, signs[0, :, launch]),
                                after=draw(rng, signs[1, :, launch]))
                    final = dict(home=draw(rng, p[:, launch]), span=span,
                                 price=draw(rng, meter @ np.stack((p0[:, launch], p[:, launch]), axis=1)))
                    cases[mark, t, launch][source] = bank, final
    out, held = [], []
    for mark, t, launch in rng.permutation(list(cases)).tolist():
        case = cases[mark, t, launch]
        out.append({s: pair[0] for s, pair in case.items()})
        answers = dict(charge=(1 if mark == 1 else -3), lists=t, launch=launch,
                       results={s: pair[1] for s, pair in case.items()})
        held.append(answers)
    return dict(homes=list(tree.homes), parents=list(tree.parents), cases=out), held


def simulate():
    rng = np.random.default_rng(SEED)
    inputs, answers = [], []
    for outer in trees.trees():
        stops = (5, 11) if outer.path.level == 202 else (30, 60)
        panels, _, tags = observe.clocks(rng, outer.path, stops)
        for h in (outer.line(), outer):
            data, held = register(rng, h)
            for record in held:
                if not h.leaves:
                    record["clock"] = panels[tags.index(record["lists"])]
            inputs.append(data)
            answers.append(held)
    return dict(commit=replay.VERSION, copies=inverse.COPIES,
                manifest=guides.route.lens.stream.PIN, inputs=inputs), answers


if __name__ == "__main__":
    inputs, key = simulate()
    records.save("dimer/work/meters.json", inputs)
    records.save("dimer/work/held.json", key)
