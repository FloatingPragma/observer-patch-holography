"""Make a single-file, offline cut viewer from verified observer deliveries."""
import argparse
from pathlib import Path
import json

import numpy as np

from . import sky
from .law import HERE, BOOKINGS


def panel(key,gammas):
    d,c,delivery = sky.packet(key)
    manifest = json.loads((HERE/'manifest.json').read_bytes())[key]
    active = manifest['receipts'][0]['active_sha256']
    obj = dict(receivers=delivery,t=len(c),sha=active,cuts={})
    for name,g in gammas.items():
        options = obj['cuts'][name] = {}
        for n in [1,2,4]:
            rows = [sky.compare(c,d,l,n,g) for l in [1,2]]
            options[str(n)] = dict(
                electric=np.column_stack([r[0] for r in rows]).round(8).tolist(),
                loops=np.column_stack([r[1] for r in rows]).round(8).tolist(),
                sigma=np.sqrt(3*rows[0][2]**2+5*rows[1][2]**2).round(8).tolist())
    return obj


def render():
    phase = json.loads((HERE/'clock_fit.json').read_bytes())['calibration']['theta']
    g = sky.modes(phase)
    data = dict(phase=phase,gamma=g)
    data['records'] = {f'L{l}-{s}':panel(f'L{l}-{s}',g) for l,s in BOOKINGS}
    template = (HERE/'sky_template.html').read_text()
    return template.replace('/* RECORDS */null',json.dumps(data,separators=(',',':'),allow_nan=False))


if __name__=='__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('output',type=Path)
    path = cli.parse_args().output
    if path.exists() and not path.read_text().startswith('<!doctype html>\n<!-- Loom sky -->'):
        raise FileExistsError('choose a separate viewer file')
    path.write_text(render())
    print(path,path.stat().st_size)
