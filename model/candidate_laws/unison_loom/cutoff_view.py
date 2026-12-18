"""Write a self-contained browser replay using only verified Loom archive data."""
import json
from pathlib import Path
import sys

import numpy as np

from . import cutoff_events as events
from .cutoff_paths import HERE, KEYS, archive, receive


def build():
    def doc(name):
        return json.loads((HERE/(name+'.json')).read_bytes())
    chart = doc('cutoff_events')
    opposite = doc('cutoff_dimension')['certificate']['opposite']
    theta = doc('modular_clock')['L1']['best']['phase']
    parts = {}
    for key in KEYS:
        y,D,chain = archive(key)
        p = np.array(chart[key]['sites'],dtype=np.int64)
        events.certify(events.read(key),np.array(opposite),p)
        info = receive(HERE/'records'/key)[0]
        if key==KEYS[0]:
            base = D
        if not np.array_equal(base,D):
            raise ValueError('different parent lags')
        signs = [[[int(t)+1,int(y[t,i])] for t in np.flatnonzero(y[:,i])] for i in range(len(D))]
        parts[key] = dict(last=len(y),sites=p[:320,:3].tolist(),signs=signs,partners=info['partners'],
                          hull=chart[key]['hull'])
    return dict(data=parts,lag=base.tolist(),phase=theta,opposite=opposite)


if __name__=='__main__':
    template = (HERE/'cutoff_template.html').read_text()
    Path(sys.argv[1]).write_text(template.replace('__LOOM__',json.dumps(build(),separators=(',',':'))))
