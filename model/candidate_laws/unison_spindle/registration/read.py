"""Read the pinned deliveries and compare the two detector calibrations."""
import argparse
from collections import defaultdict
import json
from pathlib import Path

import numpy as np

from . import meters, bounds


def collect(root, arm):
    rows = defaultdict(list)
    for _, pair, info, tape, signs, _ in meters.sample(root, arm):
        for kind, send, band, data in meters.windows(pair, info, tape, signs):
            rows[kind, send, band].append(meters.products(data))
    return {key: tuple(map(sum, zip(*group, strict=True))) for key, group in rows.items()}


def change(panels):
    """Repeat far minus near, less first far minus near. No independence needed."""
    low, high = 0., 0.
    for sign, name in [(1, 'first_near'), (-1, 'first_far'),
                       (-1, 'repeat_near'), (1, 'repeat_far')]:
        row = panels[name]['mean']
        if row is None:
            return None
        a, b = row
        low += a if sign > 0 else -b
        high += b if sign > 0 else -a
    return [low, high]


def invert(parts):
    out = {}
    for kind in ('charge', 'force'):
        for delay in (False, True):
            panels = {send+'_'+band:bounds.interval(values, delay)
                      for (k, send, band), values in parts.items() if k == kind}
            out[kind+('_late' if delay else '')] = dict(panels=panels, change=change(panels))
    return out


def compare(root):
    native = collect(root, 'spindle')
    control = collect(root, 'loom')
    for key, values in native.items():
        for x, y in zip(values, control[key], strict=True):
            np.testing.assert_array_equal(x, y)
    return dict(spindle=invert(native), loom_matches=True,
                javascript=invert(collect(root, 'javascript')))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    print(json.dumps(compare(parser.parse_args().root), indent=2, allow_nan=False))
