"""Offline three-way comparison of sign influences from authenticated Loom journals."""
import argparse
import json
from pathlib import Path
from . import dimension
from .remote_trips import HERE,KEYS


def render():
    doc = json.loads((HERE/'dimension.json').read_bytes())
    records = {}
    for key in KEYS:
        check = dimension.run(key)['parents']
        for field in ('events','effects'):
            if json.loads(json.dumps(check[field]))!=doc[key]['parents'][field]:
                raise ValueError('different detector evidence')
        records[key] = {name:check[name] for name in ('events','effects')}
    return (HERE/'dimension_template.html').read_text().replace('/* OBSERVATIONS */null',
                     json.dumps(records,separators=(',',':'),allow_nan=False))


if __name__=='__main__':
    p = argparse.ArgumentParser()
    p.add_argument('output',type=Path)
    p.parse_args().output.write_text(render())
