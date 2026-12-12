"""Finite certificates for disjoint weak doublets on five, seven and nine weak sites."""

from collections import Counter
from itertools import combinations, product

from sympy import Matrix


def lowering(words):
    sites = sorted(set().union(*words))
    targets = combinations(sites, len(words[0])-1)
    return Matrix([[int(set(t).issubset(w)) for w in words] for t in targets])


def matching(pairs):
    """Signed expansion of the alternating weak pair on each listed bond."""
    result = {}
    for choices in product((0, 1), repeat=len(pairs)):
        occupied = tuple(sorted(pair[i] for pair, i in zip(pairs, choices)))
        result[occupied] = (-1)**sum(choices)
    return result


def tensor(a, b):
    return {tuple(sorted(i+j)): x*y for i, x in a.items() for j, y in b.items()}


def disjoint_controls():
    # The second component on five sites is carried on the complement of the first.
    a = matching([(0, 1), (2, 3)])
    b = {(0, 1): 1, (2, 3): -1, (0, 4): -1, (1, 4): -1, (2, 4): 1, (3, 4): 1}
    extra = matching([(5, 6), (7, 8)])
    # On 5–8 use the two aligned pairs missing from extra. Cancel their
    # lowered word by raising the unpaired site 4 in the first block.
    aligned = {(5, 6): 1, (7, 8): -1}
    cancellation = {(4, 5): -1, (4, 6): -1, (4, 7): 1, (4, 8): 1}
    nine = [tensor(a, extra), tensor(b, extra), tensor(a, aligned | cancellation)]
    results = {}
    for n, packet in [(5, [a, b]), (9, nine)]:
        words = list(combinations(range(n), n//2))
        occupied = lowering(words)
        used = set()
        for ray in packet:
            assert set(ray).issubset(words) and used.isdisjoint(ray)
            assert (occupied * Matrix([ray.get(w, 0) for w in words])).is_zero_matrix
            used.update(ray)
        results[n] = [len(v) for v in packet]
    return results


# A bit mask selects columns of the lowering matrix. Its rows are indexed by pairs.
TRIPLES = list(combinations(range(7), 3))
PAIRS = [set(p) for p in combinations(range(7), 2)]
ROWS = [sum(1 << i for i, t in enumerate(TRIPLES) if p.issubset(t)) for p in PAIRS]
COLUMNS = [sum(1 << i for i, p in enumerate(PAIRS) if p.issubset(t)) for t in TRIPLES]
FULL = (1 << len(TRIPLES)) - 1


def supports(bound, exclude=0, seed=False):
    """Enumerate masks with no pair occurring once, without duplicate search orders."""
    def walk(chosen, unused, single, multiple):
        places = bound - chosen.bit_count()
        if single.bit_count() > 3 * places:
            return
        if single:
            # Every completion adds a column on this row. Branch according
            # to the first chosen column of that row in the fixed order.
            choices = min((row & unused for i, row in enumerate(ROWS) if single >> i & 1),
                          key=int.bit_count)
        else:
            if chosen.bit_count() >= 8:
                yield chosen
            if not places:
                return
            choices = unused
        while choices:
            bit = choices & -choices
            unused ^= bit
            choices ^= bit
            added = COLUMNS[bit.bit_length()-1]
            yield from walk(chosen | bit, unused, (single ^ added) & ~multiple,
                            multiple | (single & added))

    if seed:
        yield from walk(1, FULL ^ 1, COLUMNS[0], 0)
    else:
        yield from walk(0, FULL ^ exclude, 0, 0)


def independent(mask, prime):
    """Full rank modulo a prime certifies full column rank in characteristic zero."""
    pivots = {}
    for column in range(len(TRIPLES)):
        if not mask >> column & 1:
            continue
        vector = {i: 1 for i, row in enumerate(ROWS) if row >> column & 1}
        while vector:
            i = min(vector)
            if i not in pivots:
                inv = pow(vector[i], -1, prime)
                pivots[i] = {r: a * inv % prime for r, a in vector.items()}
                break
            coeff = vector[i]
            for r, a in pivots[i].items():
                new = (vector.get(r, 0) - coeff * a) % prime
                if new:
                    vector[r] = new
                else:
                    vector.pop(r, None)
        else:
            return False
    return True


def seven_sites(prime):
    # Every alternating dimer support is equivalent by a permutation of the seven sites.
    cubes = set()
    for pairs in combinations(PAIRS, 3):
        if len(set.union(*pairs)) == 6:
            ray = matching([sorted(p) for p in pairs])
            cubes.add(sum(1 << TRIPLES.index(w) for w in ray))
    assert len(cubes) == 105

    # The least of three disjoint supports has size at most 11. Rename one word 012.
    first = list(supports(11, seed=True))
    assert len(first) == len(set(first))
    small = [m for m in first if not independent(m, prime)]
    assert all(any(m & cube == cube for cube in cubes) for m in small)

    # Two remaining supports must fit outside that cube. The smaller uses at most 13 columns.
    cube = min(cubes)
    second = list(supports(13, exclude=cube))
    assert len(second) == len(set(second))
    survivors = [m for m in second if not independent(m, prime)]
    assert all(independent(FULL ^ cube ^ m, prime) for m in survivors)
    return dict(first_candidates=len(first), containing_cube=len(small),
                second_candidates=len(second), second_not_certified_independent=len(survivors),
                remaining_full_rank=len(survivors),
                second_by_size=dict(Counter(m.bit_count() for m in survivors)))
