"""Read the no-pulse Arc campaign once. The pulse copies have the same transactions."""
import argparse
import json
from pathlib import Path

from .... import pair_inventory
from . import archive


def run(root):
    cases = {}
    for level, seed in archive.RUNS:
        log, _, _, _, source = archive.delivered(root, level, seed)
        cases[source['run']] = dict(**source, census=pair_inventory.assess(log))
    return dict(manifest=archive.QUIET, paired=archive.PULSE, cases=cases)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('root', type=Path)
    print(json.dumps(run(parser.parse_args().root), indent=2, allow_nan=False))
