"""How often does a late observer receive comparable repeated signals?"""
import argparse
from collections import defaultdict
import json
from pathlib import Path

from ...chime import sphere
from .. import clock_trial as trial, trial_booking as booking
from . import routes


def walk(info, words, trip):
    """Trace backwards from the last local slot. Include intermediate crossings."""
    at = trip.steps[-1].home
    route = [at]
    for k in range(len(trip.steps)-1, -1, -1):
        step = trip.steps[k]
        labels = []
        slot = 2
        if at != step.home:
            raise ValueError('different terminal address')
        while slot >= 0:
            f = words[at, trip.start+k, slot]
            before, after = f//27-1, f//3 % 3-1
            if after != trip.charge:
                raise ValueError('broken charge record')
            peer = info['partners'][at][slot]
            if before != after:
                if before or f//9 % 3-1 != after or f % 3 != 1:
                    raise ValueError('no unique passing charge')
                slot = info['partners'][peer].index(at)
                at = peer
                labels.append(at)
            elif f//9 % 3-1 == trip.charge:
                raise ValueError('equal-charge meeting')
            slot -= 1
        if len(labels) != step.crossings:
            raise ValueError('incorrect transfer count')
        route.extend(labels)
    if at != trip.origin:
        raise ValueError('different preparation address')
    return tuple(reversed(route))


def groups(info, trips):
    words = sphere._codes(info).reshape(len(info['faces']), -1, 3).astype(int)
    by = {k:defaultdict(list) for k in ('endpoints', 'detectors', 'crossings')}
    for r in trips:
        if r.tied or not r.start or not any(s.read for s in r.steps[:-1]):
            continue
        base = r.origin, r.steps[-1].home, r.charge
        reads = tuple(s.home for s in r.steps if s.read)
        path = walk(info, words, r)
        for group, key in zip(by.values(), (base, base+(reads,), base+(reads, path)), strict=True):
            group[key].append((r.start, r.end, path))
    return by


def report(root):
    digest = booking.digest(root/'manifest.json')
    pinned = [json.loads((Path(__file__).parent/name).read_bytes())['manifest']
              for name in ('signs.json', 'repeat_signs.json')]
    if digest not in pinned:
        raise ValueError('not a pinned Spindle sample')
    book = json.loads((root/'manifest.json').read_bytes())
    totals = defaultdict(lambda:dict(shorter=0, equal=0, longer=0, returns=0, overlap=0))
    returns = []
    for key, row in book.items():
        info, tape, _ = trial.read(root, key, row)
        for level, families in groups(info, routes.plan(info, tape)).items():
            for record, spans in families.items():
                if len(spans) < 2:
                    continue
                spans.sort()
                a, b = spans[0], spans[-1]
                tally = totals[level]
                if a[1] > b[0]:
                    tally['overlap'] += 1
                    continue
                delta = (b[1]-b[0])-(a[1]-a[0])
                tally['shorter' if delta < 0 else 'longer' if delta > 0 else 'equal'] += 1
                if record[0] == record[1]:
                    tally['returns'] += 1
                    if level == 'detectors':
                        returns.append(dict(booking=key, charge=record[2], readers=record[3],
                                            spans=spans))
    return dict(manifest=digest, comparisons=totals, returns=returns)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    print(json.dumps(report(parser.parse_args().root), indent=2))
