"""Self-contained replay of repeated hand readings and the calibrated sign forecasts."""
import json
from pathlib import Path
import sys
import numpy as np

from . import travel as tr, travel_chart as chart
from .travel import HERE, KEYS, RATE


def build():
    geometry = json.loads((HERE/'travel_chart.json').read_bytes())
    repetitions = json.loads((HERE/'travel_repeat.json').read_bytes())
    cases,series = [],[]
    for k in KEYS:
        d,edges,legs,records,swaps,x = tr.prep(k)
        p = np.array(geometry[k]['sites'],dtype=np.int64)
        chart.certify(d,p)
        for r in repetitions[k]['repeat']['trips']:
            for idx,t,y,b,a,c in r['rows']:
                v = x[idx]
                if (v['write']!=t or v['plus']!=y or v['origin']!=r['origin']
                        or v['end']!=r['end'] or v['age']!=1
                        or abs(b-v['offset'])+abs(a+1j*c-v['cross'])>1.e-7
                        or [int(edges[i%len(edges),1]) for i in legs[idx]]!=r['path'][1:]):
                    raise ValueError('reading has changed')
            cases.append(dict(r,key=k))
        series.extend([[int(v['write']),int(v['age']),int(v['plus']),float(v['offset']),
                        float(v['cross'].real),float(v['cross'].imag)] for v in x])
    cases.sort(key=lambda z:(z['origin'],z['key'],z['end'],z['path']))
    return dict(cases=cases,rate=RATE,series=series)


if __name__=='__main__':
    template = (HERE/'travel_template.html').read_text()
    Path(sys.argv[1]).write_text(template.replace('__READINGS__',json.dumps(build(),separators=(',',':'))))
