"""Replay the four stored Janus runs and compare them with the records.

Every run stored in ``janus/records/results.json``
(screens of 20 and 80 homes) is settled again from its size and seed by the law's own repair under three orders of
ready work. The books, clocks and received seals must equal the stored ones, and every receiver must hold each seal at
the version its contact distance predicts.
"""

from __future__ import annotations

import argparse
import json

NAME = 'janus'
TITLE = 'Janus'


def stored():
    from model.candidate_laws.janus.law import RECORDS
    return json.loads((RECORDS / 'results.json').read_text())['runs']


def replay(run):
    """Settle one stored run again. Returns (same, label)."""
    from model.candidate_laws.janus import check
    level = {20: 0, 80: 1}[run['homes']]
    again = json.loads(json.dumps(check.screen(level, run['seed'])))
    return again == run, f"{run['homes']} homes, seed {run['seed']}"


def run(argv=None):
    ap = argparse.ArgumentParser(prog='python -m model.archived_laws.janus.replay', description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.parse_args(argv)
    runs = stored()
    print(f'{TITLE}: {len(runs)} stored runs settled again by the law\'s own repair', flush=True)
    bad = 0
    for row in runs:
        same, label = replay(row)
        print(f'{label}: {"same books, clocks and seals" if same else "DIFFERENT from the stored records"}', flush=True)
        bad += not same
    if bad:
        print(f'{bad} of {len(runs)} runs differ from the stored records')
        return 1
    print('Janus matched the stored records. The final law remains open.')
    return 0


if __name__ == '__main__':
    raise SystemExit(run())
