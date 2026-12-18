"""Offline replay of the two matched angular moments and relative-depth tests."""
import base64
import json
from pathlib import Path
import sys

import numpy as np

from . import moment_map as sky


def maps():
    # Inverse Hammer projection, one common linear colour scale.
    width = 320
    u = (np.arange(width)+.5)/width*2-1
    v = (np.arange(width//2)+.5)/(width//2)*2-1
    x, y = np.meshgrid(u, -v)
    keep = x*x+y*y < 1
    a, b = 2*np.sqrt(2)*x[keep], np.sqrt(2)*y[keep]
    z = np.sqrt(1-a*a/16-b*b/4)
    phi = 2*np.arctan2(z*a, 2*(2*z*z-1))
    s = z*b
    r = np.sqrt(1-s*s)
    unit = np.column_stack([r*np.cos(phi), r*np.sin(phi), s])
    forms = np.column_stack([sky.basis(unit, j) for j in sky.DEGREES])
    details = json.loads((sky.HERE/'moment_map.json').read_bytes())
    cal = json.loads((sky.HERE/'moment_scale.json').read_bytes())
    out = {}
    for name in ['primary', 'short']:
        block = details[name]
        fields = []
        for rec in block['records'].values():
            train, _, late = np.array(rec['moments'])
            fields.extend([forms@train, forms@late])
        peak = float(np.max(np.abs(fields)))
        panels = []
        for v in fields:
            raw = np.zeros_like(x, dtype=np.uint8)
            raw[keep] = np.rint(128+127*v/peak)
            panels.append(base64.b64encode(raw.tobytes()).decode())
        rows = cal[name]['records']
        out[name] = dict(n=block['n'], keys=list(block['records']), peak=peak, maps=panels,
                         scores=block['comparison']['late'],
                         records=[dict(scale=s['internal'], relative=s['relative'],
                                       sources=s['sources']) for s in rows.values()])
    out['direct'] = cal['direct']
    return out


def render():
    return (sky.HERE/'moment_template.html').read_text().replace(
        'MOMENT_DATA', json.dumps(maps(), separators=(',', ':')))


if __name__ == '__main__':
    Path(sys.argv[1]).write_text(render())
