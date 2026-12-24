"""Build a self-contained reader for individual Loom flight comparisons."""
import argparse
import json
from pathlib import Path

import numpy as np

from . import bearings, flight
from .law import BOOKINGS, HERE


def replay(key,row):
    info,_,signs,j,o,c,z,B = flight.packet(key)
    y = c-o+flight.balance.H*z@B.T
    sky,_ = bearings.chart(key)
    paths = flight.tracks(key)
    result = {}
    for step in ('1','2','4'):
        test = row[step]['angles']
        r = test['strongest']
        if r is None:
            continue
        p = paths[r['path']]
        series = []
        for i,h in enumerate(p['at']):
            w = i+p['start']
            angle = float(np.degrees(np.arcsin(np.clip(sky[h]@r['plane'],-1,1))))
            entries = []
            for t,e,a,b,d in p['contacts']:
                if t==w:
                    entries.append([e,a,b,d,int(j[t-1,e]),float(y[t-1,e])])
            series.append([w,h,None if h in (0,len(sky)-1) else angle,
                           int(signs[w-1,h]) if w else 0,entries])
        result[step] = dict(test=r,series=series,eligible=test['eligible'],
                            bound=test['bounds']['20'],last=len(info['faces'])-1)
    return result


def hands():
    from . import clock_fit, flight_clock

    doc = json.loads((HERE/'flight_clock.json').read_bytes())
    out = {}
    for key,row in doc['counts'].items():
        options,answer,d = flight_clock.panel(key)
        columns = np.stack([np.column_stack([clock_fit.plus(x,x['age']*doc['rate']),
                                             clock_fit.plus(x,0),x['offset']]) for x in options],axis=1)
        score = np.log(np.where(d['plus'][:,None],columns[:,:,0],1-columns[:,:,0])).sum(axis=0)
        if not np.allclose(score-np.logaddexp.reduce(score),row['log_weights'],atol=1.e-6):
            raise ValueError('different reading')
        out[key] = dict(truth=answer,records=[
            [int(r['write']),int(r['origin']),int(r['end']),int(r['age']),bool(r['plus']),
             np.round(c,11).tolist()] for r,c in zip(d,columns,strict=True)])
    return json.dumps(out,separators=(',',':'),allow_nan=False)


def build():
    saved = json.loads((HERE/'bearings.json').read_bytes())
    names = [f'L{l}-{s}' for l,s in BOOKINGS]
    db = {key:replay(key,saved[key]) for key in names}
    data = json.dumps(db,separators=(',',':'),allow_nan=False)
    return (HERE/'flight_template.html').read_text().replace('/*READINGS*/',data).replace('/*HANDS*/',hands())


if __name__=='__main__':
    cli = argparse.ArgumentParser()
    cli.add_argument('output',type=Path)
    cli.parse_args().output.write_text(build())
