"""Two-sided calls from the electric readings on paths with adequate resolution."""
from collections import Counter
import math

from scipy.special import ndtr

from . import detector, reader

LOG = math.log(20)
LIMIT = 1/math.sqrt(2*LOG)


def resolution(errors):
    """Return a bound on unit-response success from the design alone."""
    if len(errors) != 3:
        raise ValueError('expected full window and both halves')
    if any(v is None for v in errors):
        return None
    if not all(math.isfinite(v) and v > 0 for v in errors):
        raise ValueError('invalid standard error')
    # Both meters in each half have to clear the threshold. The whole
    # window reuses the same readings, so never multiply by its probability.
    bound = math.prod(float(ndtr(.5/v-LOG*v))**2 for v in errors[1:])
    return max(errors) <= LIMIT, bound


def decide(rows, tests):
    """The transaction sign and hand scores are unavailable here."""
    if tests < 2 or tests % 2:
        raise ValueError('count both directions')
    accepted = []
    for sign in (-1, 1):
        decision = detector.score(rows, sign)
        if decision['repeat'] and tests*decision['tail'] <= .001:
            z = min(sign*q/r['se'] for r in rows[1:] for q in r['q'])
            accepted.append(dict(call=sign, paired=tests*decision['tail'],
                                 individual=tests*float(ndtr(-z))))
    if len(accepted) > 1:
        raise ValueError('opposite responses both passed')
    return accepted[0] if accepted else None


def analyze(panels, *, meters=detector.NAMES):
    lines = [dict(key=k, **r) for k, paths in panels if paths for r in paths]
    designs = {}
    for meter in meters:
        designs[meter] = [resolution([x['se'] if x else None for x in r[meter]['readings']])
                          for r in lines]
    tests = 2*sum(v[0] for group in designs.values() for v in group if v is not None)
    result = dict(limit=LIMIT, tests=tests, cutoff=math.log(6000))
    for meter, group in designs.items():
        keep = [i for i, v in enumerate(group) if v and v[0]]
        decisions = [(i, decide(lines[i][meter]['readings'], tests)) for i in keep]
        calls, hands = [], []
        for i, decision in decisions:
            if decision is None:
                continue
            r = lines[i]
            hands.append(dict(sign=decision['call'], hand=r['hand']))
            calls.append(dict(key=r['key'], home=r['home'], end=r['end'], reason=r['reason'],
                              readings=r[meter]['readings'], **decision, transaction=r['sign']))
        out = dict(missing=group.count(None), selected=len(keep),
                   too_noisy=len(lines)-group.count(None)-len(keep),
                   expected_upper=math.fsum(v[1] for v in group if v),
                   selected_upper=math.fsum(group[i][1] for i in keep),
                   uncalled=len(keep)-len(calls), calls=calls,
                   disagreements=sum(c['call'] != c['transaction'] for c in calls),
                   separate=sum(c['individual'] <= .001 for c in calls),
                   endings=dict(Counter(c['reason'] for c in calls)))
        if meter in ('complete', 'unsigned'):
            out['clocks'] = reader.clocks(hands)
        result[meter] = out
    return result
