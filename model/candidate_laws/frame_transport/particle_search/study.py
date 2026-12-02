"""Which Standard Model particle types do the objects of frame transport resemble?

The search runs over every object the law has.

- ``contents``: every filling of the five least-cost levels of one observer, 32 patterns in 12 blocks. The labels
  of a block are computed from the twelve port turns in second quantization. The table of fields is used only to
  name a block whose labels agree.
- ``writes``: every pair of contents on which the write of a gateway acts, with the blocks before and after.
- ``registered_load``: the bands of deviations of the registered load of a cell and what they do to the levels.
- ``spheres``: the contents that remain on the spherical federations once repair is complete, and the writes on
  the way.

The labels are derivation and audit on the operators of the law. An observer reads the two counts of its content,
the ports of its loads and the shared records of its gateways.

    python -m model.candidate_laws.frame_transport.particle_search.study --check
"""
from __future__ import annotations

import argparse
import json
from fractions import Fraction
from itertools import combinations_with_replacement
from pathlib import Path

import numpy as np

from .. import frames, gateways, law, turns

RECEIPT = Path(__file__).with_name('results.json')
MODES = 5
PATTERNS = [(bin(s & 0b00111).count('1'), bin(s & 0b11000).count('1')) for s in range(2 ** MODES)]
BLOCKS = sorted(set(PATTERNS))

# (colour multiplet, weak multiplet, hypercharge): the field with these labels
FIELDS = {
    ('3', 2, Fraction(1, 6)): 'Q, the left-handed quark doublet',
    ('3bar', 2, Fraction(-1, 6)): 'the conjugate of Q',
    ('3', 1, Fraction(2, 3)): 'u_R, the right-handed up-type quark',
    ('3bar', 1, Fraction(-2, 3)): 'the conjugate of u_R',
    ('3', 1, Fraction(-1, 3)): 'd_R, the right-handed down-type quark',
    ('3bar', 1, Fraction(1, 3)): 'the conjugate of d_R',
    ('1', 2, Fraction(-1, 2)): 'L, the left-handed lepton doublet',
    ('1', 2, Fraction(1, 2)): 'the conjugate of L, and the Higgs doublet',
    ('1', 1, Fraction(-1)): 'e_R, the right-handed charged lepton',
    ('1', 1, Fraction(1)): 'the conjugate of e_R',
    ('1', 1, Fraction(0)): 'a neutral singlet',
}


def annihilators():
    ops = []
    for i in range(MODES):
        m = np.zeros((2 ** MODES, 2 ** MODES))
        for s in range(2 ** MODES):
            if s >> i & 1:
                m[s ^ (1 << i), s] = (-1) ** bin(s & ((1 << i) - 1)).count('1')
        ops.append(m)
    return ops


LOWER = annihilators()


def second(one_body):
    """A one-body operator on the five levels as an operator on the 32 patterns."""
    return sum(one_body[i, j] * LOWER[i].T @ LOWER[j] for i in range(MODES) for j in range(MODES))


def parts():
    """Orthonormal Hermitian bases of the part of the turns on the three levels and of the part on the two."""
    out = []
    for block, size in ((slice(0, 3), 3), (slice(3, 5), 2)):
        pieces = []
        for turn in turns.port_turns():
            m = np.zeros((MODES, MODES), complex)
            m[block, block] = turn[block, block] - np.trace(turn[block, block]) / size * np.eye(size)
            pieces.append(m)
        out.append([m / np.sqrt(2 * np.trace(m @ m).real) for m in turns.independent(pieces)])
    return out


def contents():
    colour, weak = parts()
    if (len(colour), len(weak)) != (8, 3):
        raise ArithmeticError('the turns do not hold eight directions on the three levels and three on the two')
    casimir3 = sum(second(g) @ second(g) for g in colour)
    casimir2 = sum(second(g) @ second(g) for g in weak)
    total = second(sum(turns.port_turns()))
    rows = []
    for na, nb in BLOCKS:
        states = [s for s in range(2 ** MODES) if PATTERNS[s] == (na, nb)]
        sub = np.ix_(states, states)
        c3, c2 = np.linalg.eigvalsh(casimir3[sub]), np.linalg.eigvalsh(casimir2[sub])
        load = np.diag(total[sub]).real
        if np.ptp(c3) > 1e-9 or np.ptp(c2) > 1e-9 or np.ptp(load) > 1e-9 or abs(load[0] - (2 * na - 3 * nb)) > 1e-9:
            raise ArithmeticError('a block of patterns is not one multiplet')
        triplet, doublet = abs(c3[0] - 4 / 3) < 1e-9, abs(c2[0] - 0.75) < 1e-9
        colour_name = ('3' if na % 3 == 1 else '3bar') if triplet else '1'
        if (3 if triplet else 1) * (2 if doublet else 1) != len(states):
            raise ArithmeticError('a block of patterns has the wrong number of states')
        hypercharge = Fraction(3 * nb - 2 * na, 6)
        rows.append({'loads_plus_2': na, 'loads_minus_3': nb, 'states': len(states), 'colour': colour_name,
                     'weak': 2 if doublet else 1, 'hypercharge': str(hypercharge), 'total_port_load': 2 * na - 3 * nb,
                     'class_modulo_six': (3 * nb - 2 * na) % 6, 'full_turn_of_the_cell': (-1) ** nb,
                     'field_with_these_labels': FIELDS[colour_name, 2 if doublet else 1, hypercharge]})
    classes = np.bincount([r['class_modulo_six'] for r in rows for _ in range(r['states'])], minlength=6)
    return {'blocks': rows, 'patterns': sum(r['states'] for r in rows), 'patterns_by_class_0_to_5': [int(x) for x in classes]}


def balance(x, y):
    return (x - 1, y + 1) if x - y >= 2 else (x + 1, y - 1) if y - x >= 2 else (x, y)


def writes():
    klass = {block: (3 * block[1] - 2 * block[0]) % 6 for block in BLOCKS}
    rows = []
    for (a1, b1), (a2, b2) in combinations_with_replacement(BLOCKS, 2):
        na, nb = balance(a1, a2), balance(b1, b2)
        if (na, nb) == ((a1, a2), (b1, b2)):
            continue
        before, after = [klass[a1, b1], klass[a2, b2]], [klass[na[0], nb[0]], klass[na[1], nb[1]]]
        rows.append({'before': [[a1, b1], [a2, b2]], 'after': [[na[0], nb[0]], [na[1], nb[1]]], 'classes_before': before,
                     'classes_after': after, 'class_sum_kept': (sum(before) - sum(after)) % 6 == 0})
    channels = sorted({(tuple(sorted(r['classes_before'])), tuple(sorted(r['classes_after']))) for r in rows})
    return {'pairs_of_blocks': len(BLOCKS) * (len(BLOCKS) + 1) // 2, 'pairs_with_a_write': len(rows),
            'class_sum_kept_in_all': all(r['class_sum_kept'] for r in rows),
            'channels_by_class': [f'{b[0]} + {b[1]} -> {a[0]} + {a[1]}' for b, a in channels], 'pairs': rows}


def registered_load():
    unit = frames.unit_of_registered_load()
    weights = unit['effect_of_one_unit_at_a_port_as_a_multiple_of_the_turn_of_that_port']
    golden = 5 ** 0.5
    return {
        'bands_of_deviations_from_one_unit_per_port': [
            {'band': '3', 'modes': 3, 'acts_on': 'the three levels', 'weight': weights['a']['3'],
             'rate_of_the_registered_repair': round((5 - golden) / 2, 6)},
            {'band': '5', 'modes': 5, 'acts_on': 'the three levels', 'weight': weights['a']['5'],
             'rate_of_the_registered_repair': 3.0},
            {'band': "3'", 'modes': 3, 'acts_on': 'the two levels', 'weight': weights['b']["3'"],
             'rate_of_the_registered_repair': round((5 + golden) / 2, 6)}],
        'directions_on_the_five_levels': unit['twelve_effects'],
        'leave_the_cell': False,
    }


def spheres():
    out = {}
    for level in gateways.LEVELS:
        sphere = gateways.Sphere(level)
        for seed in gateways.SEEDS:
            na, nb = gateways.start(sphere, seed)
            before = np.bincount([3 * a + b for a, b in zip(na, nb)], minlength=12).reshape(4, 3)
            pairs, event = {}, 0
            while not gateways.complete(na, nb):
                for gates in sphere.by_colour:
                    for g in gates:
                        u, v = int(sphere.gu[g]), int(sphere.gv[g])
                        if abs(na[u] - na[v]) >= 2 or abs(nb[u] - nb[v]) >= 2:
                            key = ' + '.join(f'({a}, {b})' for a, b in sorted([(na[u], nb[u]), (na[v], nb[v])]))
                            pairs[key] = pairs.get(key, 0) + 1
                        gateways.serve_counts(sphere, na, nb, int(g), event, seed)
                event += 1
            after = np.bincount([3 * a + b for a, b in zip(na, nb)], minlength=12).reshape(4, 3)
            out[f'level_{level}_seed_{seed}'] = {
                'observers': sphere.cells, 'rounds': event,
                'contents_at_the_start': {f'({a}, {b})': int(before[a, b]) for a in range(4) for b in range(3) if before[a, b]},
                'contents_once_repair_is_complete': {f'({a}, {b})': int(after[a, b]) for a in range(4) for b in range(3)
                                                     if after[a, b]},
                'writes_by_pair_of_contents': dict(sorted(pairs.items()))}
    return out


def lasting():
    """Contents that the write leaves alone in a sea of equal contents, and the settled federations at low and high filling."""
    seas = {}
    for sea in ((0, 0), (3, 2)):
        seas[f'({sea[0]}, {sea[1]})'] = [list(b) for b in BLOCKS
                                         if b != sea and abs(b[0] - sea[0]) <= 1 and abs(b[1] - sea[1]) <= 1]
    kept = {tuple(b) for blocks in seas.values() for b in blocks} | {(0, 0), (3, 2)}
    out = {'rule': 'a content in a sea of equal contents is untouched by the write when each of its two counts is within '
                   'one of the count of the sea',
           'neutral_singlet_seas': seas, 'split_by_the_write_in_both_seas': [list(b) for b in BLOCKS if b not in kept],
           'federations': {}}
    sphere = gateways.Sphere(2)
    for fill in (0.05, 0.95):
        for seed in gateways.SEEDS:
            first, last, records = gateways.run_counts(sphere, seed, fill)
            after = np.bincount([3 * a + b for a, b in zip(*last)], minlength=12).reshape(4, 3)
            before = np.bincount([3 * a + b for a, b in zip(*first)], minlength=12).reshape(4, 3)
            out['federations'][f'filling_{fill}_seed_{seed}'] = {
                'observers': sphere.cells, 'rounds': len(records),
                'contents_at_the_start': {f'({a}, {b})': int(before[a, b]) for a in range(4) for b in range(3) if before[a, b]},
                'contents_once_repair_is_complete': {f'({a}, {b})': int(after[a, b]) for a in range(4) for b in range(3)
                                                     if after[a, b]}}
    return out


SECTIONS = {'contents': contents, 'writes': writes, 'registered_load': registered_load, 'spheres': spheres,
            'lasting': lasting}


def run():
    return {name: section() for name, section in SECTIONS.items()}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--check', action='store_true', help='compare with results.json (default)')
    parser.add_argument('--write', action='store_true', help='write results.json')
    args = parser.parse_args(argv)
    result = json.loads(json.dumps(run(), allow_nan=False))
    if args.write:
        RECEIPT.write_text(json.dumps(result, indent=1) + '\n', encoding='utf-8')
        return 0
    if result != json.loads(RECEIPT.read_text(encoding='utf-8')):
        raise SystemExit('the particle search receipt differs')
    print(f"Frame transport particle search: {result['contents']['patterns']} patterns in "
          f"{len(result['contents']['blocks'])} blocks; {result['writes']['pairs_with_a_write']} pairs of blocks with a write.")
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
