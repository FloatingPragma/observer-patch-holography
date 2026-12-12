"""Count independent odd returns without using the value of any electric charge."""

from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, permutations, product
import json
from pathlib import Path

import numpy as np
import sympy as sp

from ....engine import native_inputs
from ....electric import swap_term


HERE = Path(__file__).resolve().parent
RUN = HERE.parents[2] / "runs/level1-seed2026120113.npz"
MANIFEST = "af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3"
CODE = "7d8e08e1537ba838aebe0c90dc107acd0b1048e784758bcff4c1a42f4b3c0a1e"
SLOTS = range(4)
MASKS = ((1, 1, 1, 1), (1, 1, -1, -1), (1, -1, 1, -1), (1, -1, -1, 1))


def mount(archive):
    raw = (archive / "level1/manifest.json").read_bytes()
    lookup = json.loads(raw)
    assert sha256(raw).hexdigest() == MANIFEST
    assert lookup["release"] == "20261203-electric-seams-v1"
    assert lookup["files"]["level1/" + RUN.name]["sha256"] == CODE


def locations():
    assert sha256(RUN.read_bytes()).hexdigest() == CODE
    with np.load(RUN, allow_pickle=False) as bank:
        rows = bank["primary_rows"]
        peers, _ = native_inputs(bank["neighbors"], bank["reverse"], rows)

    def retained(values):
        return {
            i
            for i, r in enumerate(rows)
            if tuple(r[:4]) == values and all(int(z) >> 4 in (0, 3) for z in r[4:7])
        }

    singles = retained((1, 1, 1, 255))
    doubles = retained((2, 2, 0, 255))

    def paths(prefix):
        if len(prefix) == 4:
            if prefix[0] < prefix[-1]:
                yield prefix
            return
        for _, node in peers[prefix[-1]]:
            if node not in prefix and node in singles | doubles:
                yield from paths(prefix + (node,))

    bank = [p for v in sorted(singles | doubles) for p in paths((v,))]
    answer = []
    for count in (0, 1):
        valid = [p for p in bank if len(set(p) & doubles) == count]
        p = min(valid)
        assert all(p[i] in singles for i in range(3))
        assert (p[-1] in doubles) == bool(count)
        answer.append(
            dict(
                eligible=len(valid),
                sites=list(p),
                retained_double=bool(count),
                prefixes=rows[list(p), :7].tolist(),
            )
        )
    return answer


def exchange(record, contacts):
    values, seams = map(list, record)
    for i in contacts:
        r = swap_term(values[i], values[i + 1], seams[i])
        assert r.amplitude == 1 and r.collar is None
        values[i], values[i + 1], seams[i] = r.left, r.right, r.flux
    return tuple(values), tuple(seams)


def schedules(n):
    for order in permutations(range(n)):
        address = list(range(n))
        steps = []
        for k, x in enumerate(order):
            j = address.index(x)
            while j > k:
                steps.append(j - 1)
                address[j - 1], address[j] = address[j], address[j - 1]
                j -= 1
        yield steps


def transform(column, steps):
    return {exchange(v, steps): f for v, f in column.items()}


def odd(source, n):
    amplitudes = Counter()
    for path in schedules(n):
        final = exchange(source, path)
        assert exchange(final, path[::-1]) == source
        amplitudes[final] += (-1) ** len(path)
    return {r: t for r, t in amplitudes.items() if t}


def dot(a, b):
    return sum(v * b.get(w, 0) for w, v in a.items())


def masks(columns):
    # Orthogonal superpositions of the four double positions after
    # projecting both coherent order flags. Entries scaled by sqrt(24).
    return [
        {
            record: w[k] * (-1) ** (3 - k) * amp
            for k in SLOTS
            for record, amp in columns[k].items()
        }
        for w in MASKS
    ]


def contact(i, j):
    return list(range(i, j)) + list(range(j - 2, i - 1, -1))


def response(word):
    source = (word + (6,), (0, 0, 0))
    colour = odd(source, 3)
    direct = odd(source, 4)
    if len(set(word)) < 3:
        assert not colour and not direct
        return None
    assert dot(colour, colour) == 6
    paths = [list(reversed(range(k, 3))) for k in SLOTS]
    positions = [transform(colour, steps) for steps in paths]
    for k, pos in enumerate(positions):
        assert all(w[0][k] == 6 for w in pos)
        assert transform(pos, paths[k][::-1]) == colour
    waves = masks(positions)
    assert waves[0] == direct and dot(direct, direct) == 24
    overlaps = [[dot(u, v) for v in waves] for u in waves]
    assert sp.Matrix(overlaps) == 24 * sp.eye(4)
    probe = []
    stacks = []
    for i, j in combinations(SLOTS, 2):
        path = contact(i, j)
        acted = [transform(x, path) for x in positions]
        matrix = sp.Matrix([[dot(a, b) for b in acted] for a in positions]) / 6
        assert matrix.T * matrix == sp.eye(4)
        stacks.append(matrix)
        # Measure odd vs even by superposing idle and the transposition.
        odds = [F(24 - dot(v, transform(v, path)), 48) for v in waves]
        assert odds[0] == 1
        probe.append([i, j, *map(str, odds)])
    even_rank = 4 - sp.Matrix.vstack(*(x - sp.eye(4) for x in stacks)).rank()
    odd_rank = 4 - sp.Matrix.vstack(*(x + sp.eye(4) for x in stacks)).rank()
    assert (odd_rank, even_rank) == (1, 0)
    # Commuting with all swaps leaves two independent operator entries.
    eye = sp.eye(4)
    commutant = (
        16
        - sp.Matrix.vstack(
            *(
                sp.kronecker_product(m, eye) - sp.kronecker_product(eye, m.T)
                for m in stacks
            )
        ).rank()
    )
    assert commutant == 2
    # Keep the position record on the common odd state. A second full
    # alternating test then succeeds with probability 1/4.
    copied = sum(F(dot(direct, u) ** 2, 24**2) for u in positions)
    assert copied == F(1, 4)
    return dict(
        odd_by_pair=probe,
        adjacent_odd_rank=odd_rank,
        even_rank=even_rank,
        commutant_dimension=commutant,
        copy_double_then_retest=str(copied),
        masks=[list(w) for w in MASKS],
    )


def detector():
    paths = locations()
    answers = [response(w) for w in product((1, 2, 3), repeat=3)]
    passed = [z for z in answers if z]
    assert len(passed) == 6 and all(z == passed[0] for z in passed)
    # Test the same empty path initial field, every ternary input and
    # each mixed weak input on the full gate words, retaining rejections.
    prior = 0
    bypass = 0
    for w in product(range(1, 6), repeat=3):
        state = (w + (6,), (0, 0, 0))
        alt = odd(state, 4)
        p = F(dot(alt, alt), 24**2)
        if max(w) <= 3:
            prior += p
        else:
            bypass += p
    assert prior == F(1, 4) and bypass == F(9, 4)
    return dict(
        release="20261203-electric-seams-v1",
        manifest=MANIFEST,
        sphere_sha256=CODE,
        paths=paths,
        sharp_choices=125,
        colour_gate_refusals=98,
        repeat_refusals=len(answers) - len(passed),
        accepted_inputs=len(passed),
        colour_odd=str(F(1, 125)),
        colour_and_four_odd=str(prior / 125),
        four_odd_without_colour_gate=str((prior + bypass) / 125),
        fixed_double_after_odd=str(F(1, 4)),
        **passed[0],
    )
