"""Clocked propagation meter calibration on the native 20- and 80-observer geometries.

The positive control adds a seam electric field, a face flux, a local signed flux
meter, and synchronized comparison layers. Reciprocal Seam v2 supplies only the
adjacency. Its actual material sources, receivers and clocks are tested in replay.py.
"""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
RER = HERE.parents[4]
sys.path.insert(0, str(RER))

from model.candidate_laws.reciprocal_seam_history.replay import topology


STEP = Fraction(1, 4)
CUTOFF = Fraction(1, 100)
LAYERS = 24


def measure_flux(neighbours, edges, source, sign, cadence):
    """Return every face meter on each layer after one signed launch and no further drive."""
    flux = [Fraction(0)] * len(neighbours)
    flux[source[0]] = Fraction(sign)
    flux[source[1]] = Fraction(-sign)
    electric = [Fraction(0)] * len(edges)
    history = [flux.copy()]
    for layer in range(1, LAYERS + 1):
        # A zero cadence parks the field. The independent relay always advances.
        if cadence and layer % cadence == 0:
            for i, (a, b) in enumerate(edges):
                electric[i] += STEP * (flux[a] - flux[b])
            for current, (a, b) in zip(electric, edges, strict=True):
                flux[a] -= STEP * current
                flux[b] += STEP * current
        assert sum(flux) == 0
        history.append(flux.copy())
    return history


def opposite_source_contrast(neighbours, edges, source, cadence):
    positive = measure_flux(neighbours, edges, source, 1, cadence)
    negative = measure_flux(neighbours, edges, source, -1, cadence)
    return [[u - v for u, v in zip(p, m, strict=True)]
            for p, m in zip(positive, negative, strict=True)]


def relay_distances(neighbours, sources):
    """Independently flood a Boolean flag one gateway per comparison layer."""
    frontier = set(sources)
    distance = {s: 0 for s in sources}
    for layer in range(1, LAYERS + 1):
        frontier = {peer for owner in frontier for peer in neighbours[owner]} - distance.keys()
        distance.update((peer, layer) for peer in frontier)
        if not frontier:
            break
    assert len(distance) == len(neighbours)
    return distance


def shortest_path_counts(neighbours, root, distance):
    counts = {root: 1}
    for owner in sorted(distance, key=distance.get):
        if owner != root:
            counts[owner] = sum(counts[peer] for peer in neighbours[owner]
                                if distance[peer] == distance[owner] - 1)
    return counts


def first_read(sequence, owner, cutoff=Fraction(0)):
    return next((layer for layer, readings in enumerate(sequence)
                 if abs(readings[owner]) > cutoff), None)


def run_board(level, native_root):
    adjacency, _, _, _ = topology(level, native_root)
    neighbours = [[int(peer) for peer in row] for row in adjacency]
    edges = [(owner, peer) for owner, row in enumerate(neighbours)
             for peer in row if owner < peer]
    source = (0, neighbours[0][0])
    free = opposite_source_contrast(neighbours, edges, source, 1)
    slowed = opposite_source_contrast(neighbours, edges, source, 2)
    parked = opposite_source_contrast(neighbours, edges, source, 0)
    blank = measure_flux(neighbours, edges, source, 0, 1)
    assert all(value == 0 for row in blank for value in row)
    assert all(row == parked[0] for row in parked)

    relay = relay_distances(neighbours, source)
    left = relay_distances(neighbours, [source[0]])
    right = relay_distances(neighbours, [source[1]])
    positive_paths = shortest_path_counts(neighbours, source[0], left)
    negative_paths = shortest_path_counts(neighbours, source[1], right)
    populations = Counter()
    stations = []
    for owner in range(len(neighbours)):
        distance = relay[owner]
        onset = first_read(free, owner)
        delayed = first_read(slowed, owner)
        # At the first possible layer only shortest paths can contribute. Equal
        # geometric path multiplicities from opposite faces can cancel.
        plus = positive_paths[owner] if left[owner] == distance else 0
        minus = negative_paths[owner] if right[owner] == distance else 0
        assert free[distance][owner] == 2 * STEP**(2 * distance) * (plus - minus)
        if onset is not None:
            assert onset >= distance
            assert delayed == (2 * onset if 2 * onset <= LAYERS else None)
        else:
            assert delayed is None
        if distance:
            assert first_read(parked, owner) is None
        populations[distance, onset] += 1
        stations.append({
            'owner': owner,
            'relay_layer': distance,
            'free_field_first_nonzero_layer': onset,
            'retarded_control_first_nonzero_layer': delayed,
            'free_first_signed_contrast': str(free[onset][owner]) if onset is not None else None,
            'free_first_abs_contrast_above_1_percent_layer': first_read(free, owner, CUTOFF),
        })

    # Example observers are selected using geometry only. Keep every receiver,
    # including those on the dipole's equal-distance bisector, in the census.
    examples = []
    for distance in sorted(set(relay.values()) - {0}):
        candidates = [owner for owner in range(len(neighbours)) if relay[owner] == distance
                      and left[owner] != right[owner]]
        if candidates:
            examples.append(stations[candidates[0]])
    ordered = sorted(populations, key=lambda k: (k[0], -1 if k[1] is None else k[1]))
    return {
        'native_level': level,
        'cells': len(neighbours),
        'seams': len(edges),
        'source_faces': source,
        'native_adjacency_sha256': sha256(adjacency.tobytes()).hexdigest(),
        'horizon': LAYERS,
        'stations': stations,
        'examples_first_native_address_off_the_geometric_bisector_per_distance': examples,
        'zero_response_of_blank_at_all_times': True,
        'zero_response_of_parked_field_off_source': True,
        'causal_early_response_violations': 0,
        'independent_shortest_path_front_formula_exact_everywhere': True,
        'first_response_counts': [
            {'relay_layer': d, 'field_first_nonzero_layer': onset, 'stations': populations[d, onset]}
            for d, onset in ordered
        ],
    }


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    root_fixture = RER / 'model/candidate_laws/reciprocal_seam_history/replay/pilot.json'
    native_root = json.loads(root_fixture.read_text())['native_root']
    result = {
        'status': 'Positive control with specified source, field, timing and meter. '
                  'Evidence for the propagation test instrument on Reciprocal Seam geometry.',
        'source': 'An oriented seam potential initially gives flux +1 and -1 on its incident '
                  'faces. The opposite preparation reverses both signs. Initial unsigned '
                  'source-face magnitude is one. A signed local flux meter reads both '
                  'preparations on every layer.',
        'operation': 'With the oriented face-to-seam incidence C and h=1/4, advance '
                     'the zero-current staggered update E += h C^T B, then B -= h C E. '
                     'Initial electric half-step is zero. No source drive follows the launch.',
        'timing': 'The comparison uses synchronous reference layers. An independently flooded '
                  'flag crosses at most one neighbouring gateway per layer. A slower control '
                  'advances the field on every second reference layer. No physical calibration '
                  'identifies these layers with an observer clock or a Reciprocal Seam repair sweep.',
        'measurement': 'Compare opposite source readings with exact rational arithmetic. The '
                       'finite cutoff is |signed contrast| > 1/100 in units of one initial '
                       'source-face flux. Null means no qualifying reading through layer 24.',
        'research_scope': 'The added face-flux source and field meter have no demonstrated '
                          'attachment to the native material collar. Photon species, physical '
                          'speed and signal arrival in v2 require separate observer evidence.',
        'field_reference': ['Lean/Screen/ScaledMaxwellStability.lean',
                            'Lean/Screen/TemporalMaxwellEvolution.lean'],
        'boards': [run_board(level, native_root) for level in (0, 1)],
    }
    args.output.write_text(json.dumps(result, indent=2) + '\n')


if __name__ == '__main__':
    main()
