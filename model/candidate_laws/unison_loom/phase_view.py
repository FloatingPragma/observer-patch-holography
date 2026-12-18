"""Build the offline two-launch reader with the actual corner quadratures."""
import argparse
import json
from pathlib import Path

import numpy as np

from .phase_records import HERE, group
from . import phase_radius, phase_choice


def inspect(d, item, which):
    t, n = item[which]
    e, f = item['edge'], item['corner']
    bits = d.offers[t-1].copy()
    bits[e] ^= True
    q, gain = phase_choice.allocate(d.mesh, d.stock[t-1], bits[None])
    if (min(q[0]) != 0 or max(q[0]) != 2 or
            (gain[0]-d.gains[t-1]) @ d.C[:, f] != n):
        raise ValueError('alternative no longer agrees')
    a, b = d.triplet[t, f], d.doublet[t, f]
    return [t, n, int(d.gains[t-1,e]), int(gain[0,e]), a.real, a.imag, b.real, b.imag]


def readings():
    doc = json.loads((HERE/'phase_radius.json').read_bytes())
    out = {}
    for d in group(2):
        sites, angles, _ = phase_radius.guarantee(d)
        rows = []
        for item in doc['histories'][d.key]['triples']:
            e, f = item['edge'], item['corner']
            i, j, h = item['homes']
            if (sites[e,f] != h or [i,j] != d.mesh.pair[e].tolist() or
                    not np.isclose(angles[e,f],item['chord'])):
                raise ValueError("wrong holder")
            rows.append(dict(item, first=inspect(d,item,'first'), last=inspect(d,item,'last')))
        out[d.key] = rows
    return dict(gamma=doc['rates'][0][1], histories=out)


def render():
    payload = json.dumps(readings(),separators=(',',':'),allow_nan=False)
    return (HERE/'phase_template.html').read_text().replace('/* READINGS */null',payload)


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('output',type=Path)
    cli.parse_args().output.write_text(render())
