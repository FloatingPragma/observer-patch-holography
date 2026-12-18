"""Offline replay of local forecasts. Only rounded display data travel in the page."""
import json
import sys
from pathlib import Path

import numpy as np

from . import local_rate_inbox as inbox
from .local_rate import HERE,BOOKINGS,reader


def export(key):
    info,raw,D = inbox.inputs(key)
    m = reader.layout(info)
    slots = inbox.memory.chart(info)[2]
    delay,frontier,who,_ = inbox.panel(info,D)
    h = int(who[0])
    stop = min(59,len(raw)-21)
    src,a,b = inbox.extract(info,raw,D[h],stop+20,m,slots)
    field = inbox.load_source(m,src,a,b)
    pred = inbox.forecast(src,field)
    opened,closed = inbox.delivered(raw,m,slots)
    values = np.stack([pred[k][3:] for k in ['ordinary','1','-1','no_transfer']]+
                      [closed[3:stop],opened[4:stop+1]],axis=-1)
    doc = json.loads((HERE/'local_rate_inbox.json').read_bytes())[key]
    if not np.isclose(np.sqrt(np.mean((values[:,:,0]-values[:,:,-1])**2)),doc['scores']['rmse']):
        raise ArithmeticError('wrong record panel')
    return dict(delay=delay.tolist(),seams=[np.flatnonzero(r).tolist() for r in frontier],
                ends=m.pair.tolist(),n=len(raw),rows=values.round(5).tolist())


if __name__=='__main__':
    pack = {f'L{l}-{s}':export(f'L{l}-{s}') for l,s in BOOKINGS if l==2}
    page = (HERE/'local_rate_template.html').read_text()
    Path(sys.argv[1]).write_text(page.replace('PAYLOAD',json.dumps(pack,separators=(',',':'))))
