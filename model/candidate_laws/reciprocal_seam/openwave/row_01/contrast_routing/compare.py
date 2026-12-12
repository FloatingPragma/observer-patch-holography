"""A finite test of reading the motion of an electric difference from three cuts."""

import argparse
import hashlib
import json
from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import permutations
from pathlib import Path
from typing import NamedTuple

from model.candidate_laws.reciprocal_seam.electric import (
    CHARGE_THIRDS, ElectricField, repair_terms, swap_term,
)

if not __debug__:
    raise RuntimeError("Exact checks require assertions.")
HERE = Path(__file__).resolve().parent
SOURCE = json.loads((HERE / "source.json").read_text())
EDGES = tuple(map(tuple, SOURCE["edges"]))
N = SOURCE["owners"]
V, U, L, D = 0, 4, 5, 6
SITES = (0, 4, 6, 7, 8, 9, 10, 11)
CUTS = ((11, 8, 9, 4), (6,), (7,), (10,), (0,))
GATES = ((11, 8), (9, 6), (4, 7))
S, B, C = 1, 2, 4
T = B | C
DELIVERIES = (((11, 9), (9, 6)), ((11, 8), (8, 4), (4, 7)))
WORDS = tuple(tuple(g for j, g in enumerate(GATES) if mask & (1 << j))
              for mask in range(8)) + DELIVERIES
ORDERINGS = tuple(permutations((1, 2, 3)))
# One third from each colour to the double. All other links start at zero.
OPENING = {(6, 9): 1, (9, 11): 1, (7, 4): 1, (0, 4): 1, (4, 8): 2,
           (8, 11): 2, (11, 10): 3}


class Word(NamedTuple):
    labels: tuple
    flux: tuple

    def field(self):
        return ElectricField(EDGES, dict(zip(EDGES, self.flux, strict=True)))


def snapshot(labels, field):
    assert all(field.enclosed([i]) == CHARGE_THIRDS[label] for i, label in enumerate(labels))
    assert all(field.read(a, b) == -field.read(b, a) for a, b in EDGES)
    flux = tuple(field.read(a, b) for a, b in EDGES)
    assert all(q.denominator == 1 for q in flux)
    return Word(tuple(labels), tuple(map(int, flux)))


@cache
def birth(order, branch):
    labels = [V] * N
    for i, x in zip((6, 7, 0), order, strict=True):
        labels[i] = x
    labels[10] = D
    labels[4] = labels[8] = labels[9] = U
    f = ElectricField(EDGES, OPENING)
    snapshot(labels, f)
    term = repair_terms(D, V, f.read(10, 11))[branch]
    f.apply_term(10, 11, term)
    labels[10], labels[11] = term.left, term.right
    return snapshot(labels, f), [*term.collar, term.left, term.right, int(2*term.amplitude),
                                  int(term.flux-term.prior_flux)]


@cache
def exchange(w, edges):
    """Each term swaps both stocks and updates its own oriented link."""
    labels, f = list(w.labels), w.field()
    for a, b in edges:
        term = swap_term(labels[a], labels[b], f.read(a, b))
        assert term.amplitude == 1 and term.collar is None
        labels[a], labels[b] = term.left, term.right
        f.apply_term(a, b, term)
    return snapshot(labels, f)


def route(w, mask):
    return exchange(w, WORDS[mask])


@cache
def read(w):
    f = w.field()
    rims = tuple(int(f.enclosed(region)) for region in CUTS)
    colours = tuple(sum(w.labels[i] in (1, 2, 3) for i in region) for region in CUTS)
    lower, = (i for i, label in enumerate(w.labels) if label == L)
    return rims, colours, lower


def compare_paths():
    """Match the full Collider link word as well as every local reading."""
    paths = []
    for order in ORDERINGS:
        for branch in range(4):
            w, q = birth(order, branch)
            for index, edges in enumerate(WORDS):
                out = exchange(w, edges)
                links = [[a, b, j] for (a, b), j in zip(EDGES, out.flux, strict=True) if j]
                paths.append([order, q, index, [out.labels[i] for i in SITES], links, read(out)[0]])
                assert exchange(out, edges[::-1]) == w
    digest = hashlib.sha256(json.dumps(paths, separators=(",", ":")).encode()).hexdigest()
    assert (len(paths), digest) == (SOURCE["basisPaths"], SOURCE["paths_sha256"])
    return digest


def initial(branch):
    """Condition on partner and coin only. Omit the common factor 1/sqrt(6)."""
    terms = {}
    for order in ORDERINGS:
        word, q = birth(order, branch)
        inversions = sum(x > y for i, x in enumerate(order) for y in order[i+1:])
        terms[word] = F((-1)**inversions * q[4])
    assert len(terms) == 6
    return terms


def apply(terms, gates):
    # Group by BOTH returned stocks and all electric records before squaring.
    end = defaultdict(F)
    for w, amplitude in terms.items():
        for mask, factor in gates:
            end[route(w, mask)] += amplitude * factor
    return {w: a for w, a in end.items() if a}


def controlled(targets):
    # (I+S)/2 + (I-S)T/2. S and T are commuting involutions.
    return [(0, F(1, 2)), (S, F(1, 2)), (targets, F(1, 2)), (targets | S, F(-1, 2))]


def outcomes(terms, gates, marked=False):
    banks = [[gate] for gate in gates] if marked else [gates]
    counts = defaultdict(F)
    for bank in banks:
        for word, amplitude in apply(terms, bank).items():
            counts[read(word)] += amplitude**2 / 6
    assert sum(counts.values()) == 1
    return counts


def subtract(x, y):
    return tuple(a-b for a, b in zip(x, y, strict=True))


def arm_rows(branch, targets):
    start = initial(branch)
    before = next(iter(start))
    reference = next(iter(initial(1)))
    after = apply(start, controlled(targets))
    assert apply(after, controlled(targets)) == start
    assert sum(a*a for a in after.values()) == 6
    ref_q, ref_c, _ = read(reference)
    p = defaultdict(F)
    for word, amplitude in after.items():
        q, c, loc = read(word)
        f, f0 = word.field(), before.field()
        currents = tuple(int(f.read(a, b)-f0.read(a, b)) for a, b in GATES)
        sent = (B if currents[1] else 0) | (C if currents[2] else 0)
        restored = route(word, sent)
        dq, dc = subtract(q, ref_q), subtract(c, ref_c)
        # Even after the spectator moves, all the weak contrast stays inside A.
        expected = (-3, 0, 0, 3, 0) if before.labels[11] == L else (0,)*5
        assert subtract(dq, dc) == expected
        assert subtract(read(restored)[0], ref_q) == expected
        assert route(restored, S if loc == 8 else 0) in start
        p[(loc, currents, q, dq, dc)] += amplitude**2 / 6
    return [dict(lower_at=k[0], currents=k[1], absolute=k[2], difference=k[3],
                 colour_difference=k[4], conditional_probability=str(v))
            for k, v in sorted(p.items())]


def study():
    assert len(EDGES) == 105 and N == 80
    assert len({x for pair in GATES for x in pair}) == 6
    digest = compare_paths()
    parents = []
    for j in range(4):
        _, q = birth(ORDERINGS[0], j)
        parents.append(dict(coin=q[0], collar=q[1], partner=q[2], active=q[3],
                            amplitude_halves=q[4], probability=str(F(q[4], 2)**2)))
    assert sum(F(q["probability"]) for q in parents) == 1
    fixed = {}
    for mask in range(8):
        values = []
        for branch in (0, 1):
            law = outcomes(initial(branch), [(mask, F(1))])
            assert len(law) == 1
            values.append(next(iter(law))[0])
        difference = subtract(*values)
        assert difference == (-3, 0, 0, 3, 0)
        fixed[mask] = difference
    deliveries = []
    for index, edges in enumerate(DELIVERIES, 1):
        arms = []
        for branch in range(4):
            observations = {read(exchange(w, edges)) for w in initial(branch)}
            record, = observations
            arms.append(record)
        assert arms[:2] == arms[2:] and arms[0][1] == arms[1][1]
        assert arms[0][2] == edges[-1][-1] and arms[1][2] == 10
        delta = subtract(arms[0][0], arms[1][0])
        assert delta[index] == -3 and delta[3] == 3 and sum(map(abs, delta)) == 6
        deliveries.append(dict(edges=edges, lower_at=arms[0][2], difference=delta,
                               colour_difference=subtract(arms[0][1], arms[1][1])))
    panels = {}
    for name, targets in (("first", B), ("second", C), ("both", T)):
        rows = [arm_rows(j, targets) for j in range(4)]
        assert rows[:2] == rows[2:]
        panels[name] = dict(active_lower=rows[0], active_upper=rows[1])
    marked = []
    for j in (0, 1):
        distribution = outcomes(initial(j), controlled(T), marked=True)
        probability = sum(p for (_, c, _), p in distribution.items() if c[0] == 2)
        assert probability == F(1, 2)
        marked.append(str(probability))
    return dict(release=SOURCE["release"], manifest_sha256=SOURCE["inputs"]["manifest.json"],
                collider_paths_sha256=digest, owner_cuts=CUTS, gates=GATES,
                strict_branches=parents, common_fixed_word_differences=fixed,
                actual_delivery_controls=deliveries,
                coherent=panels, marked_two_colour_move_probability_L_U=marked,
                double_application_restores_every_amplitude=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    path = HERE / "result.json"
    result = json.dumps(study(), indent=2)+"\n"
    if args.write:
        path.write_text(result)
    else:
        assert path.read_text() == result
    print("Verified dressed paths, paired cuts, routing controls and exact return.")
