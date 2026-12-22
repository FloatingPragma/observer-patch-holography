"""Read the no-pulse Arc campaign once. The pulse copies have the same transactions."""
import argparse
import json
from pathlib import Path

from .... import pair_inventory
from ... import receive
from . import archive


def delivered(root, level, seed):
    """Recover the inventory from the same authenticated inbox as the clock reader."""
    # Keep the exact archive reader pinned by the three local-clock receipts.
    faces, tape, flux, hands, source = archive.reports(root, level, seed)
    del tape, flux
    folder = Path(root) / 'unforced' / source['run']
    log, _, receipt = receive.load(seed, folder=folder)
    if receipt['active_sha256'] != source['active'] or log['faces'] != faces:
        raise ValueError('inventory and clock readings have different deliveries')
    return log, hands, source


def run(root):
    cases = {}
    for level, seed in archive.RUNS:
        log, _, source = delivered(root, level, seed)
        cases[source['run']] = dict(**source, census=pair_inventory.assess(log))
    return dict(manifest=archive.QUIET, paired=archive.PULSE, cases=cases)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('root', type=Path)
    print(json.dumps(run(parser.parse_args().root), indent=2, allow_nan=False))
