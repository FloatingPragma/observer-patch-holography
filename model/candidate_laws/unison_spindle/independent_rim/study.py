"""Pool the two larger bookings and keep both smaller bookings separate."""

import argparse
import json
from pathlib import Path

import numpy as np

from ..paired_signals.standalone import KERNEL
from . import estimate as est, reports


def collect(folder):
    groups, metadata = {}, {}
    for name, _, keys, pins in reports.sources([Path()] * 4):
        with np.load(folder/f'{name}.npz') as raw:
            if raw['keys'].tolist() != keys or any(str(raw[k]) != pin for k, pin in pins.items()):
                raise ValueError('wrong bookings')
            data = raw['events']
            if data.dtype != np.dtype(reports.EVENT) or len(data) != raw['counts'][:, 0].sum():
                raise ValueError('different record counts')
            metadata[name] = dict(manifests=pins, first=keys[0], last=keys[-1], starts=len(keys),
                                  candidates=int(raw['counts'][:, 1].sum()),
                                  offers=len(data), largest_axis_error=float(raw['errors'].max()))
            groups.setdefault(name.split('-')[0], []).append(data)
    return {k: np.concatenate(v) for k, v in groups.items()}, metadata


def run(folder):
    groups, metadata = collect(folder)
    groups['pooled'] = np.concatenate((groups['0'], groups['1']))
    panels = {k: dict(opening=est.audit(rows[rows['label'] == 1]), all=est.audit(rows))
              for k, rows in groups.items()}
    return dict(kernel=KERNEL, receivers=[0, 319], parts=metadata, max_label=reports.WINDOW,
                area_loss=est.PHI, openness_loss=est.PHI*est.EXCHANGE,
                fixed_angle_openness_loss=est.W*est.EXCHANGE, panels=panels)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder', type=Path)
    parser.add_argument('--out', type=Path)
    args = parser.parse_args()
    body = json.dumps(run(args.folder), indent=2, allow_nan=False)
    if args.out:
        args.out.write_bytes((body+'\n').encode())
    else:
        print(body)
