"""Colour ordering of the lowest level on the continuous contrast and exchange generator.

Generator on a seam graph: H = sum over seams [kappa (n_a - n_b)^2 + (I - S)/2]. Here n is 1 at an occupied end
and 0 at a vacant end, and S exchanges the whole stocks at the two ends of a seam. Every off-diagonal entry of H
in the basis of stock placements is -1/2 or 0, and no term reads which colour a colour stock carries.

The record computes, on one closed twelve-port cell with six colour stocks, two of each colour:

  the lowest level of six stocks of one colour (924 occupations);
  the lowest level of the colour-singlet sector (924 occupations times the five singlet colour states);
  the residual of the one-colour lowest vector, copied to every colour word, as an eigenvector of the
  two-of-each sector, with the connectedness of that sector (83,160 placements).

It then repeats the uniform source census of binding-occupations.json with every colour stock of one colour.

Standard library and NumPy. The cell geometry is read from the chamber receipt of row 12 and the census
constants from binding-occupations.json. No other calculation is imported.
"""

import argparse
from collections import Counter
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
CHAMBER = HERE.parent / 'row_12/colour_string_tests/separation-work.json'
CENSUS = HERE / 'binding-occupations.json'
OUTPUT = HERE / 'colour-sector.json'
KAPPA = 8
TOLERANCE = 1e-9


def require(value, message):
    if not value:
        raise ValueError(message)


def cell_edges(path=CHAMBER):
    edges = sorted(tuple(sorted(e)) for e in json.loads(path.read_text())['edges'] if max(e) < 12)
    require(len(edges) == 30 and all(sum(p in e for e in edges) == 5 for p in range(12)), 'Wrong cell geometry')
    return edges


def words(counts):
    """All colour words with the given number of stocks of each colour."""
    if not any(counts):
        yield ()
        return
    for colour, left in enumerate(counts):
        if left:
            rest = counts[:colour] + (left - 1,) + counts[colour + 1:]
            for tail in words(rest):
                yield (colour, *tail)


def moved(word, source, target):
    """The colour word after the stock of rank `source` takes rank `target`."""
    rest = word[:source] + word[source + 1:]
    return rest[:target] + (word[source],) + rest[target:]


def swapped(word, i, j):
    out = list(word)
    out[i], out[j] = out[j], out[i]
    return tuple(out)


def seam_actions(occupied, edges):
    """Per seam of one occupation: the new occupation and what happens to the ranks of the colour word."""
    rank = {port: i for i, port in enumerate(occupied)}
    for a, b in edges:
        if a in rank and b in rank:
            yield 'swap', occupied, rank[a], rank[b]
        elif a in rank or b in rank:
            start, end = (a, b) if a in rank else (b, a)
            after = tuple(sorted((set(occupied) - {start}) | {end}))
            yield 'move', after, rank[start], after.index(end)


def singlet_basis(colour_words):
    """Orthonormal basis of the colour-singlet states: the level -3 of the sum of all fifteen colour exchanges."""
    index = {w: i for i, w in enumerate(colour_words)}
    total = np.zeros((len(colour_words),) * 2)
    for w in colour_words:
        for i, j in combinations(range(len(w)), 2):
            total[index[swapped(w, i, j)], index[w]] += 1
    levels, vectors = np.linalg.eigh(total)
    basis = vectors[:, np.abs(levels + 3) < 1e-9]
    return index, basis


def sector(occupations, edges, kappa, colour_words=None, basis=None, index=None):
    """H on occupations times a colour space. Without a colour space every exchange of two stocks is the identity."""
    place = {occ: i for i, occ in enumerate(occupations)}
    dim = 1 if basis is None else basis.shape[1]
    h = np.zeros((len(occupations) * dim,) * 2)
    cache = {}

    def colour_matrix(kind, i, j):
        key = (kind, i, j)
        if key not in cache:
            if basis is None:
                cache[key] = np.ones((1, 1))
            else:
                perm = np.zeros((len(colour_words),) * 2)
                for w in colour_words:
                    image = swapped(w, i, j) if kind == 'swap' else moved(w, i, j)
                    perm[index[image], index[w]] = 1
                cache[key] = basis.T @ perm @ basis
        return cache[key]

    eye = np.eye(dim)
    for occ, p in place.items():
        block = slice(p * dim, (p + 1) * dim)
        for kind, after, i, j in seam_actions(occ, edges):
            q = place[after]
            target = slice(q * dim, (q + 1) * dim)
            h[block, block] += eye * (0.5 if kind == 'swap' else kappa + 0.5)
            h[target, block] -= 0.5 * colour_matrix(kind, i, j)
    require(np.allclose(h, h.T, atol=1e-12), 'The sector matrix is not symmetric')
    return h


def copied_vector_residual(occupations, edges, kappa, colour_words, vector, level):
    """Largest entry of (H - level) on the one-colour lowest vector copied to every colour word,
    and the number of placements reached from one placement by the seam exchanges.

    H is applied placement by placement: a seam with one occupied end moves that stock, a seam with two occupied
    ends exchanges their colours. The copied vector has the amplitude of the occupation on every colour word."""
    place = {occ: i for i, occ in enumerate(occupations)}

    def image(occ, w, kind, after, i, j):
        return after, (swapped(w, i, j) if kind == 'swap' else moved(w, i, j))

    worst = 0.0
    for occ, p in place.items():
        for w in colour_words:
            value = -level * vector[p]
            for kind, after, i, j in seam_actions(occ, edges):
                target, _ = image(occ, w, kind, after, i, j)
                diagonal = 0.5 if kind == 'swap' else kappa + 0.5
                value += diagonal * vector[p] - 0.5 * vector[place[target]]
            worst = max(worst, abs(value))
    start = (occupations[0], colour_words[0])
    seen, frontier = {start}, [start]
    while frontier:
        occ, w = frontier.pop()
        for kind, after, i, j in seam_actions(occ, edges):
            nxt = image(occ, w, kind, after, i, j)
            if nxt not in seen:
                seen.add(nxt)
                frontier.append(nxt)
    return worst, len(seen)


def one_colour_census(edges):
    """The uniform source of binding-occupations.json with all six colour stocks of one colour."""
    census = json.loads(CENSUS.read_text())
    adjacent = set(edges) | {(b, a) for a, b in edges}
    out = {}
    for arm, record in census['arms'].items():
        gateways = set(record['all_gateway_ports_local'])
        threshold = 2 * census['thresholds_from_all_primitive_breakup_partitions'][arm]
        pairings = record['pairings_per_placement']
        singlet, single_colour, kept_both, kept_singlet_only = Counter(), 0, 0, 0
        placements = 0
        for colour in combinations(range(12), 6):
            free = [p for p in range(12) if p not in colour]
            for weak in combinations(free, record['weak_sites']):
                placements += 1
                occupied = set(colour) | set(weak)
                boundary = sum((a in occupied) != (b in occupied) for a, b in edges) + len(occupied & gateways)
                colour_colour = [(i, j) for i, j in combinations(range(6), 2) if (colour[i], colour[j]) in adjacent]
                colour_weak = sum((c, w) in adjacent for c in colour for w in weak)
                red = 17 * boundary + colour_weak
                for matching in matchings(tuple(range(6))):
                    nominated = sum((i, j) in matching for i, j in colour_colour)
                    twice_mean = 17 * boundary + len(colour_colour) + colour_weak + nominated
                    singlet[twice_mean] += 1
                    single_colour += red < threshold
                    kept_both += red < threshold and twice_mean < threshold
                    kept_singlet_only += red >= threshold and twice_mean < threshold
        require(placements == record['spatial_stock_placements'], 'Different placement count')
        require({str(k): v for k, v in sorted(singlet.items())} == record['twice_mean_histogram_all_classes'],
                'The singlet census differs from binding-occupations.json')
        accepted = sum(v for k, v in singlet.items() if k < threshold)
        require(kept_singlet_only == 0, 'A singlet class passes where the one-colour class is refused')
        out[arm] = {
            'classes': placements * pairings,
            'twice_mean_threshold': threshold,
            'singlet_classes_below_threshold': accepted,
            'one_colour_classes_below_threshold': single_colour,
            'classes_below_threshold_for_both': kept_both,
        }
    return out


def matchings(items):
    if not items:
        yield frozenset()
        return
    first = items[0]
    for k in range(1, len(items)):
        rest = items[1:k] + items[k + 1:]
        for tail in matchings(rest):
            yield tail | {(first, items[k])}


def lemma_instance(edges, ports, counts, kappa):
    """Lowest levels of one inventory on a seam graph: one colour, singlet sector, copied-vector residual."""
    stocks = sum(counts)
    occupations = [tuple(c) for c in combinations(range(ports), stocks)]
    colour_words = sorted(words(tuple(counts)))
    one_colour = sector(occupations, edges, kappa)
    levels, vectors = np.linalg.eigh(one_colour)
    lowest = vectors[:, 0] * (1 if vectors[:, 0].sum() > 0 else -1)
    index, basis = singlet_basis(colour_words)
    singlet = np.linalg.eigvalsh(sector(occupations, edges, kappa, colour_words, basis, index))
    residual, reached = copied_vector_residual(occupations, edges, kappa, colour_words, lowest, levels[0])
    return {
        'occupations': len(occupations),
        'colour_words': len(colour_words),
        'singlet_colour_states': int(basis.shape[1]),
        'placements': len(occupations) * len(colour_words),
        'placements_reached_by_seam_exchanges': reached,
        'one_colour_lowest_level': float(levels[0]),
        'one_colour_second_level': float(levels[1]),
        'smallest_entry_of_lowest_vector': float(lowest.min()),
        'copied_vector_residual': residual,
        'singlet_lowest_level': float(singlet[0]),
    }


def report():
    edges = cell_edges()
    cell = lemma_instance(edges, 12, (2, 2, 2), KAPPA)
    require(cell['singlet_colour_states'] == 5, 'The singlet space of six colour stocks has five states')
    require(cell['placements'] == cell['placements_reached_by_seam_exchanges'] == 83160, 'Sector not connected')
    require(cell['smallest_entry_of_lowest_vector'] > 0, 'The lowest vector is not positive')
    require(cell['copied_vector_residual'] < TOLERANCE, 'The copied vector is no eigenvector')
    require(cell['singlet_lowest_level'] > cell['one_colour_lowest_level'] + 1, 'No resolved ordering')
    census = one_colour_census(edges)
    return {
        'schema': 'oph.row13.colour-sector.v1',
        'input_sha256': {
            'row_12/colour_string_tests/separation-work.json': sha256(CHAMBER.read_bytes()).hexdigest(),
            'row_13/binding-occupations.json': sha256(CENSUS.read_bytes()).hexdigest(),
        },
        'generator': 'H = sum over seams [kappa (n_a - n_b)^2 + (I - S)/2], kappa = 8, S the whole-stock exchange',
        'closed_cell_two_of_each_colour': {k: (round(v, 9) if isinstance(v, float) else v) for k, v in cell.items()
                                           if k != 'copied_vector_residual'},
        'copied_vector_residual_below': TOLERANCE,
        'singlet_minus_lowest': round(cell['singlet_lowest_level'] - cell['one_colour_lowest_level'], 9),
        'uniform_source_census': census,
        'statement': 'In every connected sector the lowest level is the one-colour level and its vector is unchanged '
                     'by every exchange of two colour stocks. Every colour-singlet state is orthogonal to it.',
        'scope': 'A statement about the continuous contrast and exchange generator commissioned beside the registered '
                 'services. Levels are floating-point eigenvalues of exact rational matrices, kept to nine decimals. '
                 'The census numbers are exact counts.',
    }


def same(left, right):
    if isinstance(left, dict):
        return isinstance(right, dict) and left.keys() == right.keys() and all(same(left[k], right[k]) for k in left)
    if isinstance(left, float) or isinstance(right, float):
        return abs(left - right) < 1e-7
    return left == right


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument('--record', action='store_true')
    group.add_argument('--verify', action='store_true')
    args = parser.parse_args()
    result = report()
    if args.record:
        OUTPUT.write_text(json.dumps(result, indent=2) + '\n')
    else:
        require(same(result, json.loads(OUTPUT.read_text())), 'Colour-sector receipt differs')
    cell = result['closed_cell_two_of_each_colour']
    print(f"Lowest level {cell['one_colour_lowest_level']:.9f} is colour-symmetric; lowest singlet level "
          f"{cell['singlet_lowest_level']:.9f}; one-colour sources pass the uniform census in the singlet classes.")


if __name__ == '__main__':
    main()
