"""Check the parity comparison and its ambiguity on one chiral packet."""
import argparse
from collections import Counter
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import prod
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent

if not __debug__:
    raise RuntimeError("Replay requires assertions")


def menu(weights):
    return [sum(q for i, q in enumerate(weights) if mask >> i & 1)
            for mask in range(32)]


def reflected(s):
    return Counter(-x for x in s)


def inspect(sums, parent):
    assert len(sums) == 32
    weights = [sums[1 << k] for k in range(5)]
    assert sums == menu(weights), "non-additive comparison"
    u, v, *colours = weights
    assert u + v == parent
    distribution = [Counter(q for mask, q in enumerate(sums)
                            if mask.bit_count() % 2 == p) for p in (0, 1)]
    even, odd = distribution
    delta = [sum((-1 if mask.bit_count() % 2 == 0 else 1) * q**k
                 for mask, q in enumerate(sums)) for k in range(6)]
    assert delta == [0]*5 + [120*prod(weights)]
    assert (even == odd) == (0 in weights)
    if all(colours):
        assert (delta[5] == 0) == (sorted([u, v]) == sorted([parent, 0]))
    if sums[31] == 0:
        assert even == reflected(odd.elements())
        assert (even == odd) == (even == reflected(even.elements()))
        assert (even + odd) == reflected(sums)
    return {
        "single_transfers": list(map(str, weights)),
        "total": str(sums[31]),
        "even_odd": [{str(q): n for q, n in sorted(d.items())} for d in distribution],
        "moments_odd_minus_even": list(map(str, delta)),
        "equal_lists": even == odd,
        "one_packet_sign_symmetric": even == reflected(even.elements()),
        "pooled_sign_symmetric": even + odd == reflected(sums),
        "three_nonzero_colours": all(colours),
    }


def mass_candidates(weights, *, mirror=False):
    """Necessary weight and colour triality conditions, counting unordered pairs."""
    assert sum(weights) == 0 and len(set(weights[2:])) == 1 and weights[2] != 0
    sums = menu(weights)
    def allowed(i, j):
        return (sums[i] + sums[j] == 0 and
                ((i >> 2).bit_count() + (j >> 2).bit_count()) % 3 == 0)
    packet = [i for i in range(1, 31) if mirror or i.bit_count() % 2 == 0]
    pairs = [(i, j) for i, j in combinations_with_replacement(packet, 2)
             if allowed(i, j)]
    if not mirror:
        assert bool(pairs) == (0 in weights[:2])
    else:
        assert all(allowed(i, 31-i) for i in packet)
    return pairs


def measure():
    raw = json.loads((HERE / 'readings.json').read_text())
    parent = raw['parentRead']
    assert parent != 0
    actual = [inspect(b['sums'], parent) for b in raw['branches']]
    assert len(actual) == 4
    assert all(r['even_odd'] == actual[0]['even_odd'] for r in actual)
    assert all(r['total'] == '0' and r['three_nonzero_colours'] for r in actual)
    assert all(r['equal_lists'] for r in actual)
    controls = {}
    for name, t in [('native', 0), ('quarter', F(1, 4)), ('third', F(1, 3)),
                    ('half', F(1, 2)), ('opposite', -1)]:
        q = [t*parent, (1-t)*parent, *[F(-parent, 3)]*3]
        controls[name] = {
            **inspect(menu(q), parent),
            "weight_and_triality_candidates": len(mass_candidates(q)),
            "with_mirror": len(mass_candidates(q, mirror=True)),
        }
    assert controls['native']['even_odd'] == actual[0]['even_odd']
    for name, q in [('missing_colour', [F(-3, 2), F(-3, 2), 0, 1, 2]),
                    ('unbalanced', [0, -3, 1, 1, 2])]:
        controls[name] = inspect(menu(q), parent)
    assert controls['missing_colour']['equal_lists']
    assert not controls['unbalanced']['one_packet_sign_symmetric']
    return {'release': raw['release'], 'run': raw['run'], 'parent': parent,
            'measured': actual, 'arithmetic_controls': controls}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    target = HERE / 'comparison.json'
    result = measure()
    if parser.parse_args().write:
        target.write_text(json.dumps(result, indent=2)+'\n')
    else:
        assert result == json.loads(target.read_text())
    for k, v in result['arithmetic_controls'].items():
        print(k, v['moments_odd_minus_even'][-1], v.get('weight_and_triality_candidates'))
    print(result['measured'][0]['even_odd'])
