"""Run the deposited coupled kernel on a native small sphere, using regenerated detector tables."""
from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np

from ..replay import GEOMETRY_FILES, topology
from .coupled_decode import decode_record

HERE = Path(__file__).resolve().parent
RER = HERE.parents[3]
PILOT_SEED = 2026120113


def main(argv=None):
    p = ArgumentParser(description=__doc__)
    p.add_argument('--level', type=int, choices=(1, 2), default=2)
    p.add_argument('--seed', type=int, default=PILOT_SEED)
    p.add_argument('--observer', type=int)
    p.add_argument('--round', type=int, choices=(0, 1, 2), default=2)
    a = p.parse_args(argv)
    owners = 20 * 4**a.level
    if not 0 <= a.seed < 2**64:
        p.error('seed must fit in an unsigned 64-bit integer')
    if a.observer is not None and not 0 <= a.observer < owners:
        p.error('observer is outside the selected sphere')
    fixture = json.loads((HERE.parent/'replay'/'pilot.json').read_text())
    arrays = topology(a.level, fixture['native_root'])
    with TemporaryDirectory(prefix='reciprocal-seam-v2-') as d:
        path = Path(d)
        for name, array in zip(GEOMETRY_FILES, arrays, strict=True):
            array.tofile(path/name)
        subprocess.run([sys.executable, '-B', HERE/'make_tables.py', '--rer', RER,
                        '--repair', HERE, '--out', path], check=True, stdout=sys.stderr)
        subprocess.run(['c++', '-O2', '-std=c++17', HERE/'coupled_run.cpp', '-o', path/'run'], check=True)
        subprocess.run([path/'run', '--geometry', path, '--owners', str(owners), '--seed', str(a.seed),
                        '--keys', 'implicit', '--core', 'all', '--tables', path/'tables.bin',
                        '--rows', path/'rows.u8', '--summary', path/'summary.json'], check=True)
        rows = (path/'rows.u8').read_bytes()
        row_hash = sha256(rows).hexdigest()
        if a.level == 2 and a.seed == PILOT_SEED:
            expected = json.loads((HERE/'pilot-audit.json').read_text())['full_row_digest']
            if row_hash != expected:
                raise ValueError('Pilot readout differs from the deposited coupled version')
        result = {'release':'20261201-coupled-v2', 'level':a.level, 'rows_sha256':row_hash,
                  'summary':json.loads((path/'summary.json').read_text())}
        if a.observer is not None:
            i = a.observer
            nb, back, ports, _ = arrays
            result['observer'] = {
                'owner': str(i),
                'gateways': [{'owner':str(nb[i,s]), 'local_port':int(ports[i,s]),
                              'peer_port':int(ports[nb[i,s],back[i,s]])} for s in range(3)],
                'record':decode_record(rows[48*i:48*(i+1)],schema=json.loads((HERE/'row_schema.json').read_text()),round_cut=a.round)}
    print(json.dumps(result, indent=2))
    return 0
