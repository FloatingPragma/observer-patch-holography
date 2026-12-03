"""Replay the formation rank, bond payout and later quiet appointments at every marked seam."""
import argparse
import gzip
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from ..catalogue import catalogue_inputs, seam_columns, sha256
from ..formation_work import formation_work, ranks, require
from ..inverse_catalogue import material

HERE = Path(__file__).resolve().parent
LAYOUT = np.dtype([('formation_rank', '<u2'), ('bond_work_half_gaps', 'u1'),
                   ('first_later_quiet_contacts', 'u1'), ('second_later_quiet_contacts', 'u1')])


def measure(board, cache, dest):
    _, seam_path, hashes = catalogue_inputs(cache, board)
    graph, rows, keys = material(cache, board, hashes)
    marks = seam_columns(seam_path)
    ends = []
    slots = []
    for side in ('first', 'second'):
        addresses = marks[side+'_offset'].astype(np.uint64)
        ids = np.searchsorted(keys, addresses)
        require((ids < len(keys)).all() and np.array_equal(keys[ids], addresses), 'Unknown seam address')
        ends.append(ids)
        slots.append(marks[side+'_slot'])
    payouts = formation_work(rows, graph, ends[0], slots[0], ends[1], slots[1], marks['seam_sign'])
    table = np.zeros(len(marks), dtype=LAYOUT)
    table['bond_work_half_gaps'] = payouts
    for side, owner, slot in zip(('first', 'second'), ends, slots, strict=True):
        events = rows[owner]
        appointment = ranks(events)
        formed = appointment[np.arange(len(owner)), slot]
        if side == 'first':
            require((formed > 0) & (formed <= 65535), 'Invalid formation rank')
            table['formation_rank'] = formed
        else:
            require(formed == table['formation_rank'], 'Partners disagree on forming rank')
        after = appointment > formed[:, None]
        codes = events[:, 4:7]
        # formation_work above verifies the corresponding peer's readings and rank at every enrolled port.
        quiet_single = ((codes >> 4) == 0) & ((codes & 3) == 1) & (((codes >> 2) & 3) < 3)
        require(~after | quiet_single, 'Unexpected ordinary service after a strict birth')
        table[side+'_later_quiet_contacts'] = after.sum(axis=1)
    ensure = HERE.parent/('l13-summary.json' if board == 'l13' else 'l202-work-entropy.json')
    summary = json.loads(ensure.read_bytes())
    require(int(payouts.sum()) == summary['bond_work_half_gaps_total'], 'Work totals differ')
    file = dest/(board+'-seam-readings.bin.gz')
    # Fixed byte order and canonical no-name gzip header, one record in published seam row order.
    with file.open('wb') as sink, gzip.GzipFile(fileobj=sink, filename='', mode='wb', mtime=0) as packed:
        packed.write(table.tobytes())
    return {'rows': len(table), 'table_sha256': sha256(file), 'seams_sha256': sha256(seam_path),
            'raw_inputs_sha256': hashes, 'formation_rank_range': [int(table['formation_rank'].min()),
                                                                  int(table['formation_rank'].max())],
            'first_later_quiet_contacts': int(table['first_later_quiet_contacts'].sum()),
            'second_later_quiet_contacts': int(table['second_later_quiet_contacts'].sum()),
            'bond_work_half_gaps': int(payouts.sum())}


def replay(cache13, cache202, dest):
    result = {b: measure(b, cache, dest) for b, cache in (('l13', cache13), ('l202', cache202))}
    summary = {'record_layout': 'Level-specific published seam order; little-endian uint16 formation rank, '
               'uint8 bond-work half-gaps, uint8 first endpoint later quiet contacts, uint8 second endpoint later quiet contacts.',
               'scope': 'One independent registered site/bond work comparison per strict repair. '
               'Formation rank orders local appointments. Later counts cover ordinary enrolled appointments '
               'after that mark in this finite primary archive. The conditional sharp-load work of each quiet return is zero '
               'at fixed exterior loads. A total microscopic maintenance rate requires its own instrument.',
               'boards': result}
    (dest/'seam-readings.json').write_text(json.dumps(summary, indent=2)+'\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--l13-cache', type=Path, required=True)
    parser.add_argument('--l202-cache', type=Path, required=True)
    parser.add_argument('--verify', action='store_true')
    args = parser.parse_args()
    if args.verify:
        with TemporaryDirectory() as tmp:
            path = Path(tmp)
            replay(args.l13_cache, args.l202_cache, path)
            for generated in path.iterdir():
                require(sha256(generated) == sha256(HERE/generated.name), f'{generated.name} differs')
        print('Verified every formation rank, payout and subsequent quiet-contact count.')
    else:
        replay(args.l13_cache, args.l202_cache, HERE)
