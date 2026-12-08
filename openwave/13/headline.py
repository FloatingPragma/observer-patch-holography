"""Bounded offline OW13 reproduction. Python 3.11+, standard library only.

Reads two small pinned inputs. No repository, reviewer or simulator imports,
downloads, random draws or subprocesses. Default preserves saved evidence;
--record explicitly writes the known-result reproduction receipt.
"""

import argparse
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, permutations, product
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def require(condition, message):
    if not condition:
        raise ValueError(message)


def inner(a, b):
    return sum(x * b.get(w, 0) for w, x in a.items())


def epsilon(word):
    return 0 if set(word) != {1, 2, 3} else (-1) ** sum(a > b for a, b in combinations(word, 2))


def colour_source():
    result = {}
    for word in product((1, 2, 3), repeat=6):
        amplitude = sum(epsilon(m) * epsilon((m[0], *word[:2])) * epsilon((m[1], *word[2:4]))
                        * epsilon((m[2], *word[4:])) for m in permutations((1, 2, 3)))
        if amplitude:
            result[word] = amplitude
    require(len(result) == inner(result, result) == 48, 'Incorrect colour contraction')
    return result


def transposition(v, a, b):
    result = {}
    for word, amplitude in v.items():
        w = list(word); w[a], w[b] = w[b], w[a]
        result[tuple(w)] = amplitude
    return result


def selector(source):
    actions = []
    for order in permutations(range(3)):
        sign = (-1) ** sum(a > b for a, b in combinations(order, 2))
        for mask in range(8):
            indices = list(range(6))
            for pair in range(3):
                if mask & (1 << pair):
                    indices[2*pair], indices[2*pair+1] = indices[2*pair+1], indices[2*pair]
            actions.append((tuple(i for p in order for i in indices[2*p:2*p+2]), sign * (-1)**mask.bit_count()))
    actions += [(tuple(range(6)), 1)] * 8 + [(tuple(range(6)), -1)] * 8
    totals = [0] * 64
    for word in product((1, 2, 3), repeat=6):
        output = {}
        for i, (order, sign) in enumerate(actions):
            target = tuple(word[j] for j in order)
            output.setdefault(target, [0]*64)[i] += sign
        norm = 0
        accepted = {}
        for target, values in output.items():
            width = 1
            while width < 64:
                for start in range(0, 64, 2*width):
                    for i in range(start, start+width):
                        x, y = values[i], values[i+width]
                        values[i], values[i+width] = x+y, x-y
                width *= 2
            for i, x in enumerate(values):
                norm += x*x; totals[i] += x*x
            if values[0]:
                accepted[target] = F(values[0], 64)
        require(norm == 4096, 'A selector complement was lost')
        expected = {w: F(a * source.get(word, 0), 64) for w, a in source.items() if source.get(word, 0)}
        require(accepted == expected, 'The native permutation selector differs from 3A/4')
    probability = F(totals[0], 4096*729)
    require(probability == F(1, 1296), 'Wrong complete-source probability')
    swaps = [transposition(source, a, b) for a, b in combinations(range(6), 2)]
    casimir = Counter({w: 3*a for w, a in source.items()})
    for vector in swaps:
        for w, a in vector.items():
            casimir[w] += a
    require(not any(casimir.values()), 'Accepted colour state is not a singlet')
    # Dephasing is a physical coherence control, not an integrity mutation.
    dephased_casimir = F(sum(a*a*(3 + sum(w[i] == w[j] for i, j in combinations(range(6), 2)))
                                for w, a in source.items()), 48)
    require(dephased_casimir == 6, 'The colour meter missed the dephasing control')
    return {'input_columns': 729, 'outcomes_per_input': 64,
            'uniform_outcome_numerators': totals, 'uniform_outcome_denominator': 4096*729,
            'success_probability': str(probability), 'refusal_probability': str(1-probability),
            'coherent_C2': '0', 'unread_colour_dephasing_C2': str(dephased_casimir)}


def matchings(items):
    if not items:
        yield ()
    else:
        for i in range(1, len(items)):
            for rest in matchings(items[1:i]+items[i+1:]):
                yield ((items[0], items[i]), *rest)


def partitions(total, least=1):
    if not total:
        yield ()
    for first in range(least, total+1):
        for rest in partitions(total-first, first):
            yield (first, *rest)


def twice_h(state, edges, columns, kappa=8):
    output = Counter()
    for (stocks, field), amplitude in state.items():
        for seam, (a, b) in enumerate(edges):
            left, right = stocks[a], stocks[b]
            if left == right == 0:
                continue
            output[stocks, field] += amplitude * (2*kappa*(bool(left) != bool(right)) + 1)
            (term,) = columns[left, right]
            x, y, numerator, coin, collar, current = term
            require((x, y, numerator, coin, collar) == (right, left, 2, -1, 0), 'Different whole-stock exchange')
            changed = list(stocks); changed[a], changed[b] = x, y
            currents = dict(field); currents[seam] = currents.get(seam, 0) + current
            if not currents[seam]:
                del currents[seam]
            output[tuple(changed), tuple(sorted(currents.items()))] -= amplitude
    return {w: a for w, a in output.items() if a}


def evaluate():
    geometry_path, native_path = HERE/'data/geometry.json', HERE/'data/native-columns.json'
    geometry, native = [json.loads(p.read_text()) for p in (geometry_path, native_path)]
    exchange = {(r['left'], r['right']): r['terms'] for r in native['columns']['exchange']}
    primary = {(r['left'], r['right']): r['terms'] for r in native['columns']['repair']}
    require(len(exchange) == len(primary) == 49, 'Incomplete native input alphabet')
    for a, b in product(range(7), repeat=2):
        q = native['charge_thirds'][b] - native['charge_thirds'][a]
        require(exchange[a, b] == [[b, a, 2, -1, 0, q]], 'Different native current law')
        if a < 6 and b < 6:
            require(primary[a, b] == [[a, b, 2, -1, 0, 0]], 'Primary service is not quiet on the invariant sector')
    internal = [tuple(e) for e in geometry['internal_edges']]
    edges = [tuple(e) for e in geometry['open_edges']]
    gateways = geometry['home_gateway_ports']
    require(len(internal) == 30 and len(edges) == 123 and len(set(gateways)) == 3, 'Different carrier aperture')
    floors = [min(sum(((mask>>a) ^ (mask>>b)) & 1 for a, b in internal)
                  for mask in range(4096) if mask.bit_count() == n) for n in range(9)]
    require(floors == [0, 5, 8, 9, 10, 11, 10, 11, 10], 'Different boundary floors')
    require(all(floors[i+j] <= floors[i]+floors[j] for i in range(9) for j in range(9-i)), 'Fragment floor does not extend')
    source = colour_source()
    preparation = selector(source)
    transpositions = list(combinations(range(6), 2))
    vectors = [transposition(source, a, b) for a, b in transpositions]
    gram = [[inner(a, b) for b in vectors] for a in vectors]
    means = [F(inner(source, v), 48) for v in vectors]
    require(means == [F(-1) if pair in [(0, 1), (2, 3), (4, 5)] else F(0) for pair in transpositions], 'Wrong pair response')
    variance_cache = {}
    def colour_variance(mask):
        if mask not in variance_cache:
            selected = [i for i in range(15) if mask & (1<<i)]
            value = F(sum(gram[i][j] for i in selected for j in selected), 48) - sum(means[i] for i in selected)**2
            require(value >= 0, 'Negative exact variance')
            variance_cache[mask] = value
        return variance_cache[mask]
    bond = {frozenset(e) for e in internal}
    arms = {}
    for name, weak_count in [('uud', 1), ('udd', 2)]:
        n = 6+weak_count
        parts = [p for p in partitions(n) if len(p)>1]
        threshold = 8*min(sum(floors[k] for k in p) for p in parts)
        floor = 8*floors[n]
        histogram, changed = Counter(), Counter()
        for colour in combinations(range(12), 6):
            available = tuple(p for p in range(12) if p not in colour)
            pairings = list(matchings(colour))
            for weak in combinations(available, weak_count):
                occupied = set(colour+weak)
                inside = sum(a in occupied and b in occupied for a, b in internal)
                boundary = 5*n - 2*inside + sum(p in occupied for p in gateways)
                weak_inside = sum(frozenset(p) in bond for p in combinations(weak, 2))
                for pairing in pairings:
                    paired = sum(frozenset(p) in bond for p in pairing)
                    ordered = sum(pairing, ())
                    mask = sum(1<<i for i, (a, b) in enumerate(transpositions) if frozenset((ordered[a], ordered[b])) in bond)
                    variance = F(boundary+inside-weak_inside-mask.bit_count(), 4) + colour_variance(mask)/4
                    mean = F(17*boundary+inside-weak_inside+paired, 2)
                    histogram[mean, variance] += 1
                    # Same alphabet, colour sector, routing and reader; contrast
                    # interaction removed. Positivity excludes E<0 exactly.
                    changed[F(boundary+inside-weak_inside+paired, 2)] += 1
        total = sum(histogram.values())
        accepted = {(m,v): count for (m,v),count in histogram.items() if m < threshold}
        count = sum(accepted.values())
        require(count > 0 and not any(m < 0 for m in changed), 'Changed law did not separate the binding certificate')
        connected = sum(F(c,count)*(threshold-m)/(threshold-floor) for (m,v),c in accepted.items())
        spectral = sum(F(c,count)*(threshold-m)**2/((threshold-m)**2+v) for (m,v),c in accepted.items())
        # Complete native actions on the original registered witness bind the
        # spatial census to actual material/electric columns, not a cost label.
        sites, weak = (0,1,5,9,7,10), (11,) if weak_count == 1 else (11,4)
        prepared = {}
        for word, amplitude in source.items():
            stocks = [0]*48
            for p, colour in zip(sites, word):
                stocks[12+p] = colour
            for p in weak:
                stocks[12+p] = 5
            prepared[tuple(stocks), ()] = amplitude
        first = twice_h(prepared, edges, exchange)
        second = twice_h(first, edges, exchange)
        moment = [F(1), F(inner(prepared,first),96), F(inner(first,first),192),
                  F(inner(first,second),384), F(inner(second,second),768)]
        mu, variance = moment[1], moment[2]-moment[1]**2
        require((mu,variance) == ((F(219,2),F(9,2)) if weak_count == 1 else (F(102),F(19,4))), 'Native source moments differ')
        filter_probability = 1-2*mu/1024+moment[2]/1024**2
        filter_mean = (mu-2*moment[2]/1024+moment[3]/1024**2)/filter_probability
        require(filter_mean < threshold, 'Finite energy selector lost the binding witness')
        arms[name] = {'primitive_stocks': n, 'proper_partitions': len(parts),
            'breakup_floor': threshold, 'all_spatial_pairing_classes': total,
            'equally_weighted_colour_inputs': 729*total, 'accepted_classes': count,
            'full_source_success_probability': str(F(count,total*1296)),
            'full_source_refusal_probability': str(1-F(count,total*1296)),
            'conditional_connected_probability_at_every_exposure_at_least': str(connected),
            'conditional_connected_and_three_pair_probability_at_every_exposure_at_least': str(connected/5),
            'conditional_bound_spectral_weight_at_least': str(spectral),
            'exchange_only_accepted_classes': sum(c for m,c in changed.items() if m<0),
            'exchange_only_below_zero_spectral_weight': '0',
            'registered_open_source_mean': str(mu), 'registered_open_source_variance': str(variance),
            'finite_energy_selector_success_probability': str(filter_probability),
            'finite_energy_selector_conditional_mean': str(filter_mean)}
    require((arms['uud']['accepted_classes'],arms['udd']['accepted_classes']) == (5985,32760), 'Uniform source gate failed')
    return {'schema':'oph.openwave13.headline.v1',
            'execution':'retrospective exact enumeration and native-column reconstruction; no confirmatory run claimed',
            'input_sha256':{p.name:sha256(p.read_bytes()).hexdigest() for p in (geometry_path,native_path)},
            'primary_identity_columns':36, 'boundary_floors':floors,
            'symmetry_selector':preparation, 'arms':arms,
            'scope':'Continuous blank-collar material dwell with the stated observer apparatus; face stepping held; arbitrary completed primary services act identically on its binary-stock sector.'}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--record', action='store_true')
    args = parser.parse_args()
    value = evaluate()
    content = json.dumps(value, indent=2)+'\n'
    target = HERE/'data/headline.json'
    if args.record:
        target.write_text(content)
    else:
        require(target.read_text() == content, 'Headline replay differs from the saved receipt')
    print('OW13 exact headline passed: 291060 uniform classes; complete native selector; both binding witnesses; exchange-only and dephasing controls.')


if __name__ == '__main__':
    main()
