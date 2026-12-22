"""Recover all incident turn types, allowing different answers at both ends."""

from copy import deepcopy
from itertools import product, combinations
import json
from math import ceil, log

import numpy as np
from flint import acb, arb, ctx

from ... import candidate as law
from ...quantum.instrument import Branch, event, pair_branches
from ..frames import survey
from . import forced, registration as reg, tetrahedron

HOMES = list(range(20))
PATTERN = (0, 1, 0, 1, 2)


def oriented(links, faces):
    """A matching with complement 10+5+5, selected without any port information."""
    for f, g in combinations(sorted(tuple(sorted(x)) for x in faces), 2):
        if set(f) & set(g):
            continue
        inner = set(f + g)
        outer = set(HOMES) - inner
        cross = sorted((i, j) for i in outer for j in links[i] if j in inner)
        if len(cross) != 10 or set(sum(cross, ())) != set(HOMES):
            continue
        ring = []
        for region in (set(f), set(g), outer):
            start = min(region)
            cycle = [start]
            while True:
                fresh = set(links[cycle[-1]]) & region - set(cycle)
                if not fresh:
                    break
                cycle.append(min(fresh))
            if len(cycle) != len(region) or start not in links[cycle[-1]]:
                break
            ring.append(cycle)
        if len(ring) == 3:
            break
    else:
        raise AssertionError("Missing matching")
    rounds = [[] for _ in range(3)]
    for loop in ring:
        for k, i in enumerate(loop):
            rounds[PATTERN[k % 5]].append((i, loop[(k + 1) % len(loop)]))
    assert all(len(set(sum(layer, ()))) == 2 * len(layer) for layer in rounds)
    assert len({reg.edge(i, j) for i, j in sum(rounds, []) + cross}) == 30
    return ring, rounds, cross


def schedule(rounds, cross, skip):
    for number, layer in enumerate(rounds):
        if number != skip:
            for x, y in layer:
                for _ in range(5):
                    yield x, y, False
    for x, y in cross:
        yield x, y, True


def certified_rates():
    """Enclose tag-4 rates directly from the upper projectors, independent of the fit."""
    with ctx.workprec(160):
        g = (1 - arb(5).sqrt()) / 2
        d = (1 + g * g).sqrt()
        # Calibration order 0–1, 0–4, 0–6. Supply e4 at both ends.
        axes = ((1, g, 0), (g, 0, 1), (0, 1, g))

        def column(p, sign, n):
            x, y, z = axes[p]
            f = acb((1 if n == 1 else -1) * arb(3).sqrt(), -sign) / 2 - 1
            return f * acb(x, -y) / (2 * d), 1 + f * (1 - z / d) / 2

        rates = {}
        for b, a, t, s in product(range(3), range(3), (-1, 1), (-1, 1)):
            u, v = column(a, s, 5)
            w, z = column(b, -t, 1)
            rates[b, a, t, s] = abs(w.conjugate() * u + z.conjugate() * v) ** 2

        for t in (-1, 1):
            predictions = [
                (rates[b, a, t, 1], rates[b, c, t, -1])
                for a, b, c in product(range(3), repeat=3)
            ]
            for (x, y), (u, v) in combinations(predictions, 2):
                assert abs(x - u) > arb(".03081") or abs(y - v) > arb(".03081")
        return {k: float(v) for k, v in rates.items()}


def forecast(rounds, cross, cal, reverse=False):
    """Three local incident slots, all 27 triples per home, no agreement assumed."""
    x, y, actions = cal
    partners = [[] for _ in HOMES]
    sense = [[] for _ in HOMES]
    for j, layer in enumerate(rounds + [cross]):
        for a, b in layer:
            partners[a].append(b)
            partners[b].append(a)
            sense[a].append((j, 1))
            sense[b].append((j, -1))
    choices = list(product(range(3), repeat=3))
    direct = certified_rates()
    tables = []
    for h in HOMES:
        assert len(set(partners[h])) == 3
        assert {s for _, s in sense[h][:2]} == {-1, 1}
        rates = []
        for slots in choices:
            vector = []
            for skip in range(3):
                v = x
                sequence = list(zip(slots, sense[h], strict=True))
                if reverse:
                    sequence[0], sequence[1] = sequence[1], sequence[0]
                for p, (j, sign) in sequence:
                    if j != skip:
                        v = (
                            np.linalg.matrix_power(actions[sign][p], 1 if j == 3 else 5)
                            @ v
                        )
                vector.append((1 + y @ v) / 2)
            rates.append(vector)
        tables.append(rates)
        for i in (0, 1):
            skip = sense[h][1 - i][0]
            expected = [
                direct[c[2], c[i], sense[h][2][1], sense[h][i][1]] for c in choices
            ]
            tetrahedron.check(np.array(rates)[:, skip], expected)
    panels = np.array(tables)
    assert panels.min() > -1e-12 and panels.max() < 1 + 1e-12
    i, j = np.triu_indices(27, k=1)
    mask = np.array(
        [[j in [layer for layer, _ in chain] for j in range(3)] for chain in sense]
    )
    assert np.all(mask.sum(axis=1) == 2)
    smallest = (
        (np.abs(panels[:, i] - panels[:, j]) * mask[:, None, :]).max(axis=-1).min()
    )
    assert smallest > 0.0308
    return partners, choices, panels, float(smallest), mask


def replay(graph, rounds, cross, skip):
    loads = np.ones(20, int)
    for a, b in cross:
        loads[a], loads[b] = 2, 0
    sim = law.ExponentialRepair(loads, *graph)
    sim.reserve2[:] = 7
    sim.hands[:] = np.eye(5)[4]
    sim.energy2 = sim.total()
    sim.check()
    out = np.full(20, np.nan)
    approvals = np.zeros(20, int)
    for a, b, closing in schedule(rounds, cross, skip):
        h, j = sorted((a, b))
        op = event(sim, (h, j), int(a == h))
        approvals[[h, j]] += 1
        assert np.max(abs(sim.hands[[h, j], :3])) < 1e-12
        if closing:
            v = np.kron(sim.hands[h], sim.hands[j])
            branches = pair_branches(sim, op)[0]
            # Marginal tags after summing every terminal work and phase outcome.
            masses = np.zeros((5, 5))
            for key, k in branches.items():
                if key[:2] == (0, 0):
                    masses[key[-2:]] += np.linalg.norm(k @ v) ** 2
            assert len(branches) == 228
            tetrahedron.check(masses.sum(), np.exp((law.GAMMA - 3.5) / 8))
            masses /= masses.sum()
            tetrahedron.check(masses, np.outer(masses.sum(axis=1), masses.sum(axis=0)))
            out[j], out[h] = masses[4, :].sum(), masses[:, 4].sum()
        row, replies = sim.compare(op, Branch((0, 0)))
        if closing:
            assert row["outcome"] == "strict"
            tetrahedron.check(replies[-2]["probabilities"], masses.sum(axis=1))
            tetrahedron.check(replies[-1]["probabilities"], masses.sum(axis=0))
        else:
            assert row["outcome"] == "quiet" and row["before"] == row["after"]
    sim.check()
    assert np.all(sim.load == 1) and np.all(sim.reserve2 == 8)
    assert max(abs(sim.cycles.T @ sim.electric)) <= 2
    assert np.all(np.isfinite(out))
    delivered = [{i} for i in HOMES]
    for _ in range(5):
        prior = [s.copy() for s in delivered]
        for i, j in sim.mesh.pair:
            delivered[i].update(prior[j])
            delivered[j].update(prior[i])
    assert all(len(messages) == 20 for messages in delivered)
    return out, approvals


def solve(graph, rounds, cross, decoder):
    partners, choices, panels, _, mask = decoder
    answers, counts = zip(
        *(replay(graph, rounds, cross, j) for j in range(3)), strict=True
    )
    observed = np.array(answers).T
    assert np.array_equal(mask, np.array(counts).T == 6)
    error = np.max(abs(panels - observed[:, None, :]) * mask[:, None, :], axis=2)
    assert np.all((error < 0.015).sum(axis=1) == 1) and error.min(axis=1).max() < 1e-11
    edges = {}
    picks = np.argmin(error, axis=1)
    for h, pick in enumerate(picks):
        for j, c in zip(partners[h], choices[pick], strict=True):
            edges[h, j] = c
    assert len(edges) == 60
    tetrahedron.check(panels[HOMES, picks][~mask], observed[~mask])
    return edges, observed, picks


def verify(archive=None):
    if not __debug__:
        raise RuntimeError("Enable assertions")
    links = forced.verify()["neighbours"]
    faces, order = tetrahedron.surface(links)
    ring, rounds, cross = oriented(links, faces)
    cal = reg.frame()
    decoder = forecast(rounds, cross, cal)
    _, _, _, margin, mask = decoder
    graph = survey.GRAPH
    predicted, observed, picks = solve(graph, rounds, cross, decoder)
    backward = forecast(rounds, cross, cal, reverse=True)[2][HOMES, picks]
    tetrahedron.check(observed[mask], backward[mask])
    gaps = abs(observed - backward)[~mask]
    assert min(gaps) > 0.005 and max(gaps) > 0.1
    edges = sorted((a, b) for a, b in predicted if a < b)
    assert len(edges) == 30 and all(
        predicted[a, b] == predicted[b, a] for a, b in edges
    )
    assert all({predicted[h, j] for j in links[h]} == set(range(3)) for h in HOMES)
    labels = [reg.SLOTS[predicted[e]] for e in edges]
    marked = reg.minority(edges, labels, order)

    # Compare with the unsteered archive only after all 60 local decisions.
    if archive is None:
        archive = reg.verify()
    assert [(*e, predicted[e]) for e in edges] == archive["assignments"]
    assert list(marked) == archive["minority"]
    controls = []
    slot_id = [
        int(graph[0].port[graph[0].pair.tolist().index([0, j])]) for j in (1, 4, 6)
    ]
    for challenge in archive["better"]:
        i, j = challenge["edge"]
        new = challenge["replacement"]
        altered = deepcopy(graph)
        k = altered[0].pair.tolist().index([i, j])
        assert slot_id[new] != altered[0].port[k]
        altered[0].port[k] = slot_id[new]
        changed, rates, _ = solve(altered, rounds, cross, decoder)
        assert {e for e in predicted if predicted[e] != changed[e]} == {(i, j), (j, i)}
        assert changed[i, j] == changed[j, i] == new
        shifts = abs(rates - observed).max(axis=1)
        assert min(shifts[[i, j]]) >= margin - 1e-11
        controls.append(
            dict(
                edge=[i, j],
                changed=rates[[i, j]].tolist(),
                max_shift=float(shifts.max()),
            )
        )
    return dict(
        rings=ring,
        matching=cross,
        minimum_gap=margin,
        held=len(gaps),
        largest_order_gap=float(gaps.max()),
        detectable=int(sum(gaps > 0.03)),
        per_panel=ceil(log(12000) / (2 * 0.015**2)),
        assigned=len(predicted),
        minority=list(marked),
        readings=observed.tolist(),
        controls=controls,
    )


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
