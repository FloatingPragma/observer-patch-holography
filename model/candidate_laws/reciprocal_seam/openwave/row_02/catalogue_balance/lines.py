"""Two parity readings on a stationary charge. All bounds use rational endpoints."""

import json
from pathlib import Path

from sympy import I, Poly, Rational, Symbol, diag, eye

PIN = 'c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac'
E = Symbol('e')


def bounds(polynomial, interval):
    """Enclose a polynomial on a positive interval, term by term."""
    lo, hi = interval
    if not 0 < lo <= hi:
        raise ValueError('Expected a positive line')
    pairs = [sorted((a*lo**k, a*hi**k)) for (k,), a in Poly(polynomial, E).terms()]
    return tuple(map(sum, zip(*pairs, strict=True)))


def readings(load):
    receipt = json.loads(Path(__file__).with_name('route.json').read_text())
    lead = next(s for s in receipt['selected'] if s['id'] == receipt['lead'])
    if (receipt['manifest'] != PIN or receipt['lead'] != 79044661257994
            or lead['offsets'][:4] != [1553752664, 1553752688, 1553752667, 1553752665]
            or lead['sharpThirds'] != -3 or lead['birthThirds'] != 0):
        raise ValueError('Different source')
    arms = [receipt['leadControls'][key] for key in ('one', 'two')]
    fields = [arms[0]['before'], *(arm['after'] for arm in arms)]
    if fields != [[0, 0], [3, 0], [3, 3]]:
        raise ValueError('Different field preparation')
    potential = diag(*(Rational(sum(f*f for f in pair), 36) for pair in fields))
    ab, bc = [eye(3).elementary_row_op('n<->m', row1=i, row2=i+1) for i in (0, 1)]
    h = eye(3)-(ab+bc)/2 + potential + load*diag(1, 2, 1)
    x = diag(-1, 0, 1)
    v = I*(h*x-x*h)
    at_b = diag(0, 1, 0)
    odd = (eye(3)-ab*bc*ab)/2
    if 2*v*v != at_b+odd or at_b*odd != 0*eye(3):
        raise ValueError('The two tests no longer measure the squared current')
    matrix = E*eye(3)-h
    det, adj = matrix.det(), matrix.adjugate()
    roots = Poly(det, E).intervals(eps=Rational(1, 10**18))
    if len(roots) != 3 or any(n != 1 for _, n in roots):
        raise ValueError('Three separate real lines required')
    result = []
    for interval, _ in roots:
        denominator = bounds(det.diff(E), interval)
        if denominator[0]*denominator[1] <= 0:
            raise ValueError('Unresolved line')
        row = dict(energy=interval)
        for label, observable in [('launch', diag(1, 0, 0)), ('middle', at_b),
                                  ('odd', odd), ('squared', v*v)]:
            numerator = bounds((adj*observable).trace(), interval)
            ratios = [a/b for a in numerator for b in denominator]
            row[label] = min(ratios), max(ratios)
        result.append(row)
    return result


if __name__ == '__main__':
    for g in (0, 8):
        print(f'load coefficient {g}')
        rows = readings(g)
        for row in rows:
            print(' '.join(f'{key}={float((lo+hi)/2):.9f}' for key, (lo, hi) in row.items()))
        print('Top two lines reverse order:', bool(rows[1]['squared'][0] > rows[2]['squared'][1]))
