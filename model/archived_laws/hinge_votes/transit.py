"""What can survive a separate delay at every sending and receiving home?"""

from collections import Counter
from fractions import Fraction
import json

from flint import arb, arb_mat, ctx, fmpq
import networkx as nx
import numpy as np

from ..hinge.screen import Screen
from . import contact_map as cm, crossing, cut, journal, kernel, prepare, stock
from .interface_trial import require


def excess(graph, weights):
    """Test directed entries against one additive term per end.

    Potentials on separate send and receive copies. Fill a spanning tree
    and check *every* remaining edge. Entries are exact integers.
    """
    links = nx.Graph()
    for i, j in graph.to_directed().edges:
        links.add_edge((0, i), (1, j))
    start = (0, 0)
    pot = {start: 0}
    for a, b in nx.bfs_edges(links, start):
        (_, i), (_, j) = (a, b) if a[0] == 0 else (b, a)
        pot[b] = weights[i, j] - pot[a]
    require(len(pot) == 2 * len(graph))
    return {(i, j): w - pot[0, i] - pot[1, j] for (i, j), w in weights.items()}


def loops(s):
    """Two assignments of senders to each even corner ring."""
    for v in range(s.n_corners):
        homes, slots = np.where(s.homes == v)
        if len(homes) % 2:
            continue
        next_home = dict(
            zip(map(int, homes), map(int, s.across[homes, slots]), strict=True)
        )
        h = min(next_home)
        path = [h]
        for _ in range(len(homes) - 1):
            path.append(next_home[path[-1]])
        require(len(set(path)) == len(homes) and next_home[path[-1]] == h)
        for start in range(2):
            yield v, start, [
                (path[i], path[(i - 1) % len(path)], path[(i + 1) % len(path)])
                for i in range(start, len(path), 2)
            ]


def responses(s, weights):
    return {
        (v, r): sum(weights[h, i] - weights[h, j] for h, i, j in edges)
        for v, r, edges in loops(s)
    }


def incoming(s, books, t, bits):
    return {
        (int(g), h): crossing.squared(cm.measured(books[h][t].wave[k::3], bits))
        for h, row in enumerate(s.across)
        for k, g in enumerate(row)
    }


def combined(rows):
    return tuple(y + z - x for x, y, z in zip(*rows, strict=True))


def response(waves):
    """The retained input before the sixth send follows from local waves."""
    first = tuple(x // journal.UNIT for x in waves[0])
    memory = cm.retained(first)
    for x in waves[:5]:
        _, memory = journal.send(first, x, memory)
    x = waves[5]
    out, _ = journal.send(first, x, memory)
    inputs = x + sum(memory, ())
    ratio = Fraction(crossing.squared(inputs), 5 * crossing.squared(waves[0][::4]))
    return inputs, ratio, out


def predict(s, controls):
    """The joint release has not run. Use only waves of the three controls."""
    predicted = {}
    rotation = []
    for h in range(s.n_homes):
        data = [[p.wave for p in b[h][:6]] for b in controls]
        fourth = [combined(row) for row in zip(*data, strict=True)]
        inputs, ratios, outputs = zip(
            *(response(w) for w in data + [fourth]), strict=True
        )
        require(inputs[3] == combined(inputs[:3]))
        base, left, right, joint = ratios
        require(joint + base == left + right and min(ratios) > 0)
        # With s fixed, *all* terms of the reflection are linear in inputs.
        # Rounding its common part can cost at most two lattice units.
        for i in range(3):
            frozen = []
            for x in inputs:
                external = sum(x[3 * i : 3 * i + 3])
                kept = sum(x[9 + 2 * i : 11 + 2 * i])
                frozen.append(2 * (external + base * kept) / (3 + 2 * base**2))
            require(frozen[0] + frozen[3] == frozen[1] + frozen[2])
        product = (left - base) * (right - base)
        if product:
            rotation.append([h, 1 if product < 0 else -1])
        for k, g in enumerate(s.across[h]):
            t = int(s.back[h, k])
            predicted[h, int(g)] = tuple(
                outputs[3][k][(k + t + 1 - i) % 3] for i in range(3)
            )
    return predicted, rotation


def departures(s, books, predicted, bits):
    """Compute the linear prediction on the full lattice, then compare powers
    with the same detector on the measured and linearly predicted words.
    """
    nonlinear = {}
    changed = set()
    for g, row in enumerate(s.across):
        for k, sender in enumerate(row):
            h = int(sender)
            joint, *other = [bs[g][6].wave[k::3] for bs in books]
            require(predicted[h, g] == joint)
            linear = combined(other)
            if any(abs(x - y) > 2 for x, y in zip(joint, linear, strict=True)):
                changed.add(h)
            nonlinear[h, g] = crossing.squared(
                cm.measured(joint, bits)
            ) - crossing.squared(cm.measured(linear, bits))
    return sorted(changed), nonlinear


def run(s, signs, pair):
    mask = np.zeros(s.n_corners, dtype=bool)
    mask[list(pair)] = True
    op = prepare.prescribe(s, signs, mask)
    books = journal.settle(s, op)
    replay = kernel.independent(s, op, 0, journal.UNIT)
    for n in range(7):
        x = next(replay)
        require(all(tuple(x[h, :, :3].flat) == b[n].wave for h, b in enumerate(books)))
    return books


def audit(seed):
    s = Screen(2)
    signs = stock.signing(s, seed)
    graph = nx.from_dict_of_lists(dict(enumerate(s.across.tolist())))
    a, b, c, d = crossing.A, crossing.B, crossing.C, crossing.D
    controls = [run(s, signs, p) for p in [(c, d), (a, d), (b, c)]]
    predicted, rotation = predict(s, controls)
    books = [run(s, signs, (a, b))] + controls
    for h in range(s.n_homes):
        require(len({tuple(p.dial for p in bs[h]) for bs in books}) == 1)
        for t in range(6):
            for k in range(3):
                values = [bs[h][t].wave[k::3] for bs in books]
                require(Counter(values[:2]) == Counter(values[2:]))
    rows = []
    for bits in (128, 16, 8, 4, 0):
        p, q, r, w = [incoming(s, bs, 6, bits) for bs in books]
        delta = {k: p[k] + q[k] - r[k] - w[k] for k in p}
        tests = responses(s, delta)
        require(len(tests) == 300)
        found = sorted(2 * v + j for (v, j), x in tests.items() if x)
        independent = any(excess(graph, delta).values())
        require(independent or not found)
        changed, departure = departures(s, books, predicted, bits)
        residual = sorted(
            2 * v + j for (v, j), x in responses(s, departure).items() if x
        )
        rows.append(
            dict(
                bits=bits,
                nonlinear=residual,
                contacts=sum(x != 0 for x in delta.values()),
                outside=independent,
                cycles=found,
            )
        )
    row = angles(s, books)
    prefixes = [tuple(b[15][:6]) for b in books]
    require([h for h, d in rotation] == list(crossing.HOMES))
    require(all(x * d > 0 for x, (h, d) in zip(row, rotation, strict=True)))
    return (
        dict(
            seed=seed,
            angle=rotation,
            changed=changed,
            hashes=[cut.digest(bs) for bs in books],
            readings=rows,
        ),
        row,
        prefixes,
    )


def angles(s, books):
    # Independently read the ratios from the four actual six-page prefixes.
    scale = (arb(2) / 3).sqrt()
    row = []
    for h in range(s.n_homes):
        prefixes = [tuple(p.wave for p in b[h][:6]) for b in books]
        require(
            Counter(x[:5] for x in prefixes[:2]) == Counter(x[:5] for x in prefixes[2:])
        )
        if h not in crossing.HOMES:
            require(Counter(prefixes[:2]) == Counter(prefixes[2:]))
            continue
        ratios = [response(x)[1] for x in prefixes]
        require(ratios[0] + ratios[1] == ratios[2] + ratios[3])
        a, b, c, d = [
            2 * (scale * fmpq(x.numerator, x.denominator)).atan() for x in ratios
        ]
        row.append(a + b - c - d)
    alarm = [
        all(len(set(cm.measured(b[5][5].wave[k::3], 48))) > 1 for k in (1, 2))
        for b in books
    ]
    require(alarm == [True, False, False, False])
    return row


def finite_check(weights, prefixes):
    """Check both entropy changes directly on the nine-signing preparation.

    Combine any identical prefixes before taking logs. Other prefixes keep
    their probabilities. At home 15 the visible marks distinguish all four.
    """
    total = 9 * 11175
    mass = Counter()
    shift = Counter()
    for i, books in enumerate(prefixes):
        for prefix, number, direction in zip(
            books, (1, 5778, 108, 108), (1, 1, -1, -1), strict=True
        ):
            mass[prefix] += number
            shift[prefix] += direction * weights[i, 0]
    for sign in (-1, 1):
        t = arb(sign) / (256 * total)
        difference = arb(0)
        for key, count in mass.items():
            p = arb(count) / total
            q = p + t * shift[key]
            require(q > 0)
            difference += p * p.log() - q * q.log()
        require(difference / t > arb(1) / 4)
        require(abs(difference / t - (arb(216) / 107).log()) < arb(1) / 4)


def survey():
    with ctx.workprec(256):
        runs = []
        matrix = []
        selected = []
        for seed in range(14171204, 14171213):
            report, row, prefixes = audit(seed)
            selected.append(prefixes)
            runs.append(report)
            matrix.append(row + [arb(1)])
        m = arb_mat(matrix)
        det = m.det()
        require(not det.contains(0))
        weights = m.transpose().solve(arb_mat([[0]] * 8 + [[1]]))
        norm = sum(abs(weights[i, 0]) for i in range(9))
        # Recompute the weights by expanding along the column of ones.
        cofactors = []
        for i in range(9):
            minor = arb_mat([v[:-1] for j, v in enumerate(matrix) if i != j])
            cofactors.append((-1) ** i * minor.det())
        require(sum(cofactors).overlaps(det))
        require(all((c / det).overlaps(weights[i, 0]) for i, c in enumerate(cofactors)))
        require(sum(abs(c / det) for c in cofactors) < 4)
        finite_check(weights, selected)
        # Integer comparisons are portable across interval library builds.
        k = next(n for n in range(512) if abs(det) > arb(2) ** (-n))
        l = next(n for n in range(512) if norm < arb(2) ** n)
        return dict(
            runs=runs,
            determinant_sign=1 if det > 0 else -1,
            lower_power=-k,
            norm_upper_power=l,
        )


if __name__ == "__main__":
    print(json.dumps(survey(), indent=2))
