"""Export the prefix forecasts, checked against the actual commitments, for offline use."""
import json
from pathlib import Path
import sys
import numpy as np

from . import impulse_home as home, impulse_inbox as inbox, phase_records
from .law import HERE


def build():
    data = {}
    for d in phase_records.group(2):
        info = home.packet(d.key)[0]
        _,_,(_,blocks,_) = home.cutoff_paths.archive(d.key)
        panels,examples = inbox.evaluate(d)
        data[d.key] = {}
        for h in [0,319]:
            records = home.local(info,blocks[:,h],h)
            edges = home.memory.chart(info)[2][h]
            local = []
            for t,((x,S),(base,_)) in enumerate(zip(home.stream(records),home.stream(records,1.,0.),
                                                    strict=True),1):
                for k,e in enumerate(edges):
                    local.append([t,int(e),t+1,records.close[t-1,k],x[k],base[k],
                                  np.sqrt(S[k,k]),records.opening[t,k]])
            rows = examples[str(h)]
            incoming = np.column_stack([rows[:,:6],np.full(len(rows),np.sqrt(3)),rows[:,7]])
            if panels[str(h)]['prefix_error']>1.e-6:
                raise ValueError('mismatched forecasts')
            data[d.key][h] = dict(local=local,incoming=incoming.tolist())
        print(d.key,flush=True)
    return data


if __name__=='__main__':
    payload = json.dumps(build(),allow_nan=False,separators=(',',':'))
    template = (HERE/'impulse_template.html').read_text()
    Path(sys.argv[1]).write_text(template.replace('__RECORDS__',payload))
