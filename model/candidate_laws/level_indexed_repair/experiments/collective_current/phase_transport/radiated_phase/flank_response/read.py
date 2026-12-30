"""Test the flank readings of the original unmarked releases. Pass the archive directory in a scratch copy."""
from itertools import combinations
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
BASE = Path(sys.argv[1]).resolve() if len(sys.argv) == 2 else HERE.parent
R = run_path(str(BASE / 'read.py'))
STATIONS = R['STATIONS']
SITES = (64157, 62751, 62737)
ARMS = ('left', 'right', 'both', 'swapped')


def readings(arms, paths):
    ids, _, near = R['RIG']['layout'](202, paths)
    assert tuple(ids[p] for p in STATIONS) == SITES
    data = {}
    for name, trial in arms.items():
        words = R['books'](202, trial, paths)
        readings = []
        for p in STATIONS:
            # Both ends of every incoming flank payment and clock tick.
            for side in (1, 2):
                assert words[p].count(3 + side) == words[near(p)[side]].count(side)
            groups = [g for g in R['READ']['groups'](words[p]) if '2' in g]
            assert all(g.count('2') == 1 and g.count('1') <= 1 for g in groups)
            readings.append([g.count('1') for g in groups])
            u = str(ids[p])
            end = trial['cut'][u]
            assert trial['books'][u][:2*end] == arms['blank']['books'][u][:2*end]
        data[name] = readings
    assert data['both'] == data['swapped']
    return data


def difference(a, b):
    return [x-y for x,y in zip(a,b)]


def stationary_check(hist):
    # Tick t is degree t-1. Unknown tails cannot enter the coefficient
    # below: the factor paired with every degree 11 or 12 has degree 0 or 1.
    def change(arm, station):
        return difference(hist[arm][station][:11], hist['blank'][station][:11])
    near_left, near_right = (change(a, 0) for a in ('left', 'right'))
    far_left, far_right = (change(a, 2) for a in ('left', 'right'))
    assert near_left == [0,0,-1,0,0,0,0,0,0,0,0]
    assert near_right == [0,0,0,0,0,0,-1,0,0,0,0]
    assert far_left == [0,0,0,0,0,0,-1,0,0,1,0]
    assert far_right == [0]*11
    for station in (0, 2):
        summed = [a+b for a,b in zip(change('left',station),change('right',station))]
        assert change('both',station) == change('swapped',station) == summed
    coefficient = sum(near_left[t]*far_right[12-t] - near_right[t]*far_left[12-t]
                      for t in range(2,11))
    assert coefficient == -1
    assert hist['blank'][2][10] == hist['right'][2][10] == 0


def score(hist, src, dest, arm, limit):
    """Forecast one flank payment per closed clock intake, using only the upstream signal and the downstream blank."""
    delay = 2 * (dest-src)
    standard, upstream = hist['blank'][src], hist[arm][src]
    blank, actual = hist['blank'][dest], hist[arm][dest]
    window = min(len(blank), len(actual), delay + min(len(upstream), len(standard)))
    limit = min(window, limit) if limit is not None else window
    pending = 0
    errors = []
    for t in range(limit):
        pending += blank[t]
        held = t >= delay and upstream[t-delay] < standard[t-delay]
        predicted = int(pending > 0 and not held)
        pending -= predicted
        if actual[t] != predicted:
            errors.append((t+1, predicted, actual[t]))
    return limit, errors


def main():
    pairs = list(combinations(range(3), 2))
    early = [0,0,0]
    late = {}
    for filename, path, end in (('long_train.json.gz',R['RIG']['LONG_TRAIN'],11),
            ('train.json.gz',R['RIG']['TRAIN'],11), ('wider.json.gz',R['PATHS'],9)):
        data = json.loads(gzip.decompress((BASE/filename).read_bytes()))
        assert set(data) == {f'202/44/{s}/{d}' for s in (0,1) for d in (0,1)}
        total = {k:[0,0] for k in ARMS}
        first = None
        for key, arms in sorted(data.items()):
            hist = readings(arms, path)
            if filename == 'long_train.json.gz' and key.endswith('/1'):
                stationary_check(hist)
            for n, (a,b) in enumerate(pairs):
                for arm in ARMS:
                    size, errors = score(hist, a, b, arm, end)
                    assert size == end and not errors
                    early[n] += size
                    size, errors = score(hist, a, b, arm, None)
                    total[arm][0] += size
                    total[arm][1] += len(errors)
                    if errors and (first is None or errors[0][0] < first[0]):
                        first = (*errors[0], key, SITES[b], arm)
        late[filename] = total
        print(filename, 'all available bins, number tested/missed', total, 'earliest miss', first)
    assert early == [496]*3
    assert late['train.json.gz'] == late['long_train.json.gz'] == {
        'left':[2938,0], 'right':[2938,0], 'both':[2938,4], 'swapped':[2938,4]}
    assert late['wider.json.gz'] == {k:[2938,12] for k in ARMS}
    print('Original windows across the three ordered pairs:', early, 'all correct; scalar stationary minor = -1.')


if __name__ == '__main__':
    assert __debug__
    main()
