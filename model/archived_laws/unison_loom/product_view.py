"""Offline display of home instruments in the conditional clock comparison."""
import argparse
import json
from pathlib import Path

import numpy as np

from . import product_replay as model
from .law import HERE, BOOKINGS

CASES = ('reference','0.0001/0','-0.0001/0','1e-06/0','bits16','fixed0.0001')


def history(key):
    d,y = model.record(key)
    pair = model.reader.layout(d.info).pair
    variants = {name:model.predict(d,**opts) for name,opts in model.designs() if name in CASES}
    result = {}
    for receipt in json.loads((HERE/'manifest.json').read_bytes())[key]['receipts']:
        h = receipt['receiver']
        edges = np.flatnonzero((pair==h).any(axis=1))
        corners = d.info['faces'][h]
        labels = [f'{slot} · seam {i}' for slot in ('Opening','Closing') for i in edges]
        labels += [f'Corner {f} · {b} {c}' for f in corners
                   for b in ('triplet','doublet') for c in ('real','imaginary')]
        def local(values):
            o,c,b = values
            return np.column_stack([o[:,edges],c[:,edges],b[:,corners].reshape(len(o),-1)]).tolist()
        result[h] = dict(seal=receipt['seal'],labels=labels,observed=local(y),
                         **{name:local(v) for name,v in variants.items()})
    return result


def payload():
    doc = {f'L{l}-{b}':history(f'L{l}-{b}') for l,b in BOOKINGS}
    return json.dumps(doc,separators=(',',':'),allow_nan=False)


if __name__=='__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('output',type=Path)
    cli.add_argument('--json',action='store_true')
    args = cli.parse_args()
    readings = payload()
    if not args.json:
        readings = (HERE/'product_template.html').read_text().replace('/* LOCAL */null',readings)
    args.output.write_text(readings)
