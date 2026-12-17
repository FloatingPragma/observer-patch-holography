"""Independent checks of the complete primary instrument and two release preparations."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product

import numpy as np

from model.executable_model import carrier

from . import candidate
from . import dynamics as p
from .base import delivery
from .base.release import Sector


def close(x, y):
    np.testing.assert_allclose(x, y, atol=2e-11, rtol=0)


def local(law):
    """Check the complete isometry also across 13 initial electric sectors."""
    blocks = defaultdict(dict)
    changes = 0
    prices = []
    for e in range(-6, 7):
        for a, b in p.STOCKS:
            x, y = p.LOADS[a], p.LOADS[b]
            ts = law.write(a, b, e)
            if x == y:
                assert ts == (p.LinkTerm(a, b, e, 1 + 0j, None, e),)
            elif abs(x - y) == 2:
                assert ts == tuple(
                    p.LinkTerm(u, v, e + p.Q[u] - p.Q[a], z + 0j, (c, x - y), e)
                    for c in (0, 1)
                    for u, v, z in ((4, 5, 0.5), (5, 4, -0.5))
                )
            elif e == 0:
                changes += 1
            mean = 0
            for t in ts:
                i, j = p.LOADS[t.left], p.LOADS[t.right]
                assert i + j == x + y and abs(i - j) <= 1
                assert x * x + y * y - i * i - j * j == (x - y) ** 2 // 2
                assert t.flux - e == p.Q[t.left] - p.Q[a] == p.Q[b] - p.Q[t.right]
                assert any(
                    (r.left, r.right, r.flux) == (t.right, t.left, -t.flux)
                    and abs(abs(r.amplitude) - abs(t.amplitude)) < 1e-14
                    for r in law.write(b, a, -e)
                )
                mean += abs(t.amplitude) ** 2 * i
                out = x, y, t.left, t.right, t.flux, t.collar
                assert (a, b, e) not in blocks[out]
                blocks[out][a, b, e] = t.amplitude
            close(mean, (x + y) / 2)
            if abs(x - y) == 1:
                cost = sum(abs(t.amplitude) ** 2 * (t.flux**2 - e**2) / 18 for t in ts)
                diff = p.Q[b] - p.Q[a]
                close(cost, diff * (2 * e + diff) / 36)
                if e == 0:
                    prices.append(cost)
                assert {t.collar for t in ts} == {(0, x - y), (1, x - y)}
                for t in ts:
                    close(abs(t.amplitude) ** 2, 0.5)
                    assert p.LOADS[t.left] == (x + y) // 2 + t.collar[0]
                if e == 0:
                    assert all(p.price(t) >= 0 for t in ts)
    gram = defaultdict(complex)
    for entries in blocks.values():
        for i, v in entries.items():
            for j, w in entries.items():
                gram[i, j] += v.conjugate() * w
    assert len(gram) >= 13 * 49 and sum(i == j for i, j in gram) == 13 * 49
    for (i, j), v in gram.items():
        close(v, int(i == j))
    assert changes == 20
    return {
        "columns": 13 * 49,
        "changed_inputs": changes,
        "unchanged_inputs": 49 - changes,
        "charged_ties_at_zero": sum(e > 0 for e in prices),
        "max_mean_field_work_at_zero": str(Fraction(max(prices)).limit_denominator()),
    }


def band(law):
    c = carrier.cell()
    hand = law.BOOKED_CELL.generator(c)
    close(hand, c.laplacian().toarray() / 2)
    values, vectors = np.linalg.eigh(hand)
    close(values[1:4], (5 - np.sqrt(5)) / 2)
    P = vectors[:, 1:4] @ vectors[:, 1:4].T
    b = np.array([w for w in product((0, 1), repeat=12) if sum(w) == 6]) - 0.5
    drift = np.zeros_like(b)
    # Every edge uses an independent unit attempt rate in this experiment.
    for i, j in c.seams:
        for x, y in [(0, 4), (4, 0)]:
            moved = sum(
                abs(t.amplitude) ** 2 for t in law.write(x, y, 0) if t.left == y
            )
            close(moved, 0.5)
            hit = b[:, i] == p.LOADS[x] - 0.5
            hit &= b[:, j] == p.LOADS[y] - 0.5
            drift[hit, i] += moved * (p.LOADS[y] - p.LOADS[x])
            drift[hit, j] -= moved * (p.LOADS[y] - p.LOADS[x])
    close(drift, -b @ hand)
    close(drift @ P, -values[1] * b @ P)
    assert np.linalg.matrix_rank(b @ P) == 3
    # Opposite ports have graph distance three. Adjacent ports have inner
    # product 1/sqrt(5), distance-two ports have its negative.
    adjacency = 5 * np.eye(12) - 2 * hand
    square = adjacency @ adjacency
    neg = (square > 0) & (adjacency == 0) & ~np.eye(12, dtype=bool)
    gram = np.where(adjacency > 0, 1 / np.sqrt(5), np.where(neg, -1 / np.sqrt(5), -1))
    np.fill_diagonal(gram, 1)
    close(gram, 4 * P)
    close((drift @ P), -(b @ P) @ hand)
    # Integer components of 20 P = X + sqrt(5) Y.
    A = adjacency.astype(int)
    X = 5 * (np.eye(12, dtype=int) - ((square == 0) & (A == 0)).astype(int))
    Y = A - neg.astype(int)
    np.testing.assert_array_equal(A @ X, 5 * Y)
    np.testing.assert_array_equal(A @ Y, X)
    np.testing.assert_array_equal(X @ X + 5 * (Y @ Y), 20 * X)
    np.testing.assert_array_equal(X @ Y + Y @ X, 20 * Y)
    assert np.trace(X) == 60 and np.trace(Y) == 0
    close((X + np.sqrt(5) * Y) / 20, P)
    # Test the product for an ordered sweep separately from the attempt sum.
    sweep = np.eye(12)
    for i, j in c.seams:
        sweep[[i, j]] = (sweep[i] + sweep[j]) / 2
    defect = np.linalg.norm((np.eye(12) - P) @ sweep @ P)
    assert defect > 0.01
    return {
        "sharp_balanced_words": len(b),
        "rank": 3,
        "gap": round(float(values[1]), 12),
        "gram_divisor": 4,
        "example_order_leakage": round(float(defect), 12),
    }


def readings(state):
    return p.distribution(state)


def probability(state, i, label):
    return float(sum(q for (w, _), q in readings(state).items() if w[i] == label))


def mark(state):
    return {(w, f, tape + (("mark", w),)): z for (w, f, tape), z in state.items()}


def receiver(law):
    columns = 0
    for a, b in p.STOCKS:
        if max(a, b) > 5 or abs(p.LOADS[a] - p.LOADS[b]) != 1:
            continue
        for e in range(-6, 7):
            y = law.visit(p.launch((a, b), (e,)), (0, 1, 0))
            close(probability(y, 0, b), 0.5)
            # Separate repeated-visit control with a fresh work seam.
            close(probability(law.visit(y, (0, 1, 0)), 0, b), 0.5)
            close(probability(law.release(y, [(0, 16)], 1), 0, b), 0.5)
            columns += 1
            close(probability(law.release(mark(y), [(0, 16)], 1), 0, b), 0.5)
    pair = p.launch((4, 0), (0,))
    y = law.visit(pair, (0, 1, 0))
    series = [probability(law.release(y, [(0, 16)], n), 1, 4) for n in range(9)]
    close(series, np.full(9, 0.5))
    # An unmarked coherent square root of exchange has the same sharp
    # placements but a different prediction on a fresh unmonitored copy.
    coherent = {((4, 0), (0,), ()): (1 - 1j) / 2, ((0, 4), (0,), ()): (1 + 1j) / 2}
    close(probability(coherent, 1, 4), 0.5)
    no_mark = probability(law.release(coherent, [(0, 16)], 1), 1, 4)
    close(no_mark, 1)
    close(probability(law.release(mark(coherent), [(0, 16)], 1), 1, 4), 0.5)
    reverse = {k: z.conjugate() for k, z in coherent.items()}
    control = probability(law.release(reverse, [(0, 16)], 1), 1, 4)
    close(control, 0)
    return {
        "vacancy_single_columns": columns,
        "coherent_control": no_mark,
        "upper_at_16": series,
        "conjugate_coherent_control": control,
        "upper_at_1_without_comparison": probability(
            law.release(pair, [(0, 16)], 1), 1, 4
        ),
    }


def wedges(law):
    """Both orders of all sharp triples and both sides of each incoming report."""
    changed = 0
    residual = 0
    for w in product(range(7), repeat=3):
        start = p.launch(w, (2, -1))
        orders = []
        for first, second in [((0, 1, 0), (1, 2, 1)), ((1, 2, 1), (0, 1, 0))]:
            end = law.visit(law.visit(start, first), second)
            gross = Counter()
            for (out, f), q in readings(end).items():
                for i in range(3):
                    change = (f[0] - 2, f[1] + 1 - (f[0] - 2), -1 - f[1])[i]
                    assert p.Q[out[i]] - p.Q[w[i]] == change
                gross[tuple(p.LOADS[v] for v in out)] += q
            residual += int(any(abs(v[first[0]] - v[first[1]]) == 2 for v in gross))
            orders.append(gross)
        changed += int(
            any(
                abs(orders[0][key] - orders[1][key]) > 1e-12
                for key in orders[0].keys() | orders[1].keys()
            )
        )
    assert residual and changed == 216
    return {
        "sharp_triples": 343,
        "order_sensitive": changed,
        "ordered_cases_with_remaining_strict": residual,
    }


def formed_pair(edges, n):
    """Chance of label 5 at home 0 for one unrecorded orientation of the weak pair at 12 and 16."""
    s = Sector(edges, {0: 0, 12: 5, 16: 4}, (3, 3))
    start = np.zeros(len(s.words), complex)
    for upper, lower, z in ((16, 12, 1), (12, 16, -1)):
        word = {0: 0, upper: 4, lower: 5}
        start[s.words.index(tuple(word[h] for h in s.owners))] = z / np.sqrt(2)
    arrived = [w[0] == 5 for w in s.words]
    return float((abs(s.evolve(n, start)) ** 2)[arrived].sum())


def birth(law):
    # Word indices follow owners 0, 12, 16. First link is 16->12.
    edges = [(16, 12), (0, 16)]
    original = law.visit(p.launch((0, 6, 0), (3, 3)), (2, 1, 0))
    both = law.visit(original, (0, 2, 1))
    result = []
    for n in (0, 1, 2, 3, 4, 5, 6, 13):
        first = probability(law.release(original, edges, n), 0, 5)
        close(first, formed_pair(edges, n))
        final = probability(law.release(both, edges, n), 0, 5)
        result.append(
            {"free_contacts": n, "after_strict_only": first, "after_both_offers": final}
        )
    close(result[0]["after_both_offers"], 0.25)
    if abs(result[2]["after_both_offers"] - result[2]["after_strict_only"]) < 0.04:
        raise ValueError("Two-contact check lost its sensitivity")
    return result


def code(law):
    """On separate copies condition the signed detector on a received stock.

    Retain the electric link and supply the compensated held reference.
    Keep distinct private routes as different Kraus arms. Never sum them as amplitudes.
    """
    charts, trials = delivery.operator_state_tables()
    blades = np.array([np.array(b, complex) for _, b in delivery.probe_blades()])
    raw = trials @ np.asarray(charts)[:, None]
    corrected = np.asarray(charts).conj().transpose(0, 2, 1)[:, None] @ raw
    arms = defaultdict(lambda: np.zeros(5, complex))
    for i in delivery.LABELS:
        state = law.visit(p.launch((i, 0), (0,)), (0, 1, 0))
        for (w, links, record), z in state.items():
            if w == (0, i):
                assert links == (-p.Q[i],)
                arms[record][i - 1] += z
    success = sum(abs(v) ** 2 for v in arms.values())
    close(success, 0.5)
    plus = sum(
        np.stack([delivery.detect(t, v, blades) for t in (raw, corrected)], axis=-1)
        for v in arms.values()
    )
    expected = delivery.parent() * 0.5
    close(plus, expected)
    chart = delivery.CHART
    signed = delivery.strengths(plus[chart])
    assert signed["rank"][-1] == 12
    marked = sum(
        np.stack(
            [delivery.detect(t[chart], v, blades) for t in (raw, corrected)], axis=-1
        )
        for v in np.eye(5) / np.sqrt(2)
    )
    control = delivery.strengths(marked)
    assert control["rank"][-1] < 12
    return {
        "probabilities": int(plus.size),
        "chart": chart,
        "success": 0.5,
        "no_arrival": 0.5,
        "reported_rank": signed["rank"],
        "copied_label_rank": control["rank"],
    }


def run(law=candidate):
    birth_readings = birth(law)
    return {
        "candidate": law.NAME,
        "local": local(law),
        "band": band(law),
        "receiver": receiver(law),
        "wedges": wedges(law),
        "strict_source": {str(t["free_contacts"]): t for t in birth_readings},
        "delivery": code(law),
    }
