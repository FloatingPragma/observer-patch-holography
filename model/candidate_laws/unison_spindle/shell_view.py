"""Render a static, self-contained comparison from the checked deliveries."""
import json
from pathlib import Path
import sys

import numpy as np

from . import patches, spacing
from .clock import HERE


def build():
    records = {}
    def read(name):
        return json.loads((HERE/(name+'.json')).read_bytes())
    manifest = read('manifest')
    windows = read('aperture')
    for key, panel in read('shell').items():
        info, tape, signs, receipts = spacing.receive(HERE/'records'/key)
        if receipts != manifest[key]['receipts']:
            raise ValueError('wrong archive')
        f = np.asarray(info['faces'])
        sky = spacing.geometry.chart(f)
        mesh = spacing.reader.layout(info)
        codes = spacing.sphere._codes(info).reshape(mesh.n, -1, 3).astype(int)
        events = []
        for j, case in enumerate(panel['tests']):
            k, e = case['write']-1, case['edge']
            start = np.asarray(info['initial_loads']) if not k else codes[:, k-1, 2]//3 % 3
            choice = tape['lo'][k] > tape['hi'][k]
            alt = choice.copy()
            alt[e] ^= True
            other = patches.replay(mesh, start, alt[None])[0]
            changed = np.flatnonzero((codes[:, k] != other).any(1))
            if changed.tolist() != case['affected']['homes']:
                raise ValueError('different outcome panel')
            event = dict(write=k+1, edge=e, ends=mesh.pair[e].tolist(),
                         pulse=[float(tape[n][k, e]) for n in ('lo', 'hi')],
                         reports=[[int(i), codes[i, k].tolist(), other[i].tolist()] for i in changed])
            for kind in ('pair', 'affected', 'fixed'):
                span = panel['sources'][str(e)] if kind == 'fixed' else case[kind]
                a = windows[key][kind]['records'][j]
                event[kind] = dict(homes=span['homes'], axis=span['centre'], bulk=span['bulk'],
                                   flat=span['flat'], wide=a)
            events.append(event)
        records[key] = dict(events=events, triangles=f.tolist(), xyz=sky.xyz.round(12).tolist(),
                            k=panel['kappa'], radius=panel['radius_in_local_periods'])
    data = json.dumps(records, separators=(',', ':'), allow_nan=False)
    return (HERE/'shell_viewer.html').read_text().replace('SHELL_DATA', data)


if __name__ == '__main__':
    Path(sys.argv[1]).write_text(build())
