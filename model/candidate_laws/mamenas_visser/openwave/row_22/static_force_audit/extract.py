"""Select every old contour at waits 0, 1 and 2, retaining both raw outcomes per station."""
import argparse
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
source = HERE.parent/'wilson_contour'/'RECORDS.json'


def extract():
    archive = source.read_bytes()
    raw = json.loads(archive)
    rows = []
    for board in raw['boards']:
        key = str(board['cells'])
        for j, row in enumerate(board['shells']):
            keep = {}
            for seed, lab in raw['simulated_labs'].items():
                selected = lab['boards'][key][j]
                assert selected['hops'] == row['hops']
                keep[seed] = [selected['clock_reads'][str(t)]['X'] for t in (0,1,2)]
            rows.append({'cells':board['cells'],'hops':row['hops'],'computed':[row['native_X'][str(t)] for t in (0,1,2)],
                         'joint_detector_counts':keep})
    return {'sha256': hashlib.sha256(archive).hexdigest(), 'shots':raw['shots'], 'rows':rows}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--emit', action='store_true')
    args = parser.parse_args()
    content = json.dumps(extract(), indent=2)+'\n'
    if args.emit:
        print(content,end='')
    elif content != (HERE/'ORIGINAL.json').read_text():
        raise SystemExit('FAIL: original signed contour selection changed')
    else:
        print('All 21 contour selections reproduce from the complete original record.')
