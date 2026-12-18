"""Offline comparison of the observed first-to-last exchanges and a proposed clock test."""
from pathlib import Path
import sys
import json

from . import appointment_flight as f


def rows():
    data = json.loads((f.HERE/'appointment_clock.json').read_bytes())['cases']
    out = {}
    for key,item in data.items():
        d,times,_ = f.paths(key)
        out[key] = [[int(r['write']),int(r['origin']),int(r['end']),int(r['age']),
                     int(r['plus']),float(r['offset']),float(r['cross'].real),
                     float(r['cross'].imag),times[j][0],j in item['fresh']]
                    for j in item['travel'] for r in [d[j]]]
    return out


def render():
    return (f.HERE/'appointment_template.html').read_text().replace(
        'LOOM_TIMING_ROWS',json.dumps(rows(),separators=(',',':')))


if __name__=='__main__':
    Path(sys.argv[1]).write_text(render())
