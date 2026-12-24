"""Apply the two-message clock comparison on the 48 other paired starts."""
import argparse
import json
from pathlib import Path

from scipy.stats import binom

from . import period, prefix, split
from ..paired_signals import choice


def directions(cases):
    shifts = [c['far']['labels']-c['near']['labels'] for c in cases.values()]
    n = sum(v != 0 for v in shifts)
    k = sum(v < 0 for v in shifts)
    return dict(shorter=k, longer=n-k, tied=len(shifts)-n, tail=float(binom.sf(k-1, n, .5)))


def report(root):
    cases, excluded, readings = {}, {}, {}
    for key, info, tape, _, _ in split.deliveries(root):
        bits = tape['lo'] > tape['hi']
        pair = choice.choose(info, bits)
        if pair is None:
            excluded[key] = 'no pair'
            continue
        ledger = choice.disclosed(info, bits, pair)
        if ledger is None:
            excluded[key] = 'selection changes'
            continue
        if pair[0]+choice.LONG >= info['passes']:
            excluded[key] = 'short follow-up'
            continue
        record = prefix.compare(pair, info, tape, ledger)
        cases[key] = record
        if all(all(v['calibrated'][:2]) for v in record['decisions'].values()):
            readings[key] = period.observe(info, tape, pair, record)
        else:
            excluded[key] = 'incomplete decisions'

    return dict(excluded=excluded, decisions=cases, counts=prefix.summary(cases),
                direction=directions(readings),
                measurements=period.comparisons(readings) if readings else None, cases=readings)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    print(json.dumps(report(parser.parse_args().root), allow_nan=False, separators=(',', ':')))
