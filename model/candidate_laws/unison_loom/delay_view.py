"""Build the offline delay replay from the two timing panels and the shared archive."""
import argparse
import json
from pathlib import Path

import numpy as np

from .delay_rank import frame, recover
from .delay_chart import HERE, table
from .delay_readings import KEYS, WINDOW, events
from .surface import chart


def extract():
    files = json.loads((HERE/'delay_readings.json').read_bytes())
    y = table(files,'loops')[0]
    manifest = json.loads((HERE/'manifest.json').read_bytes())
    records = {}
    for run,key in enumerate(KEYS[4:]):
        # Build the frame on the other two histories.
        u,v,_ = recover(y[24:] if run<2 else y[:24])
        data = files[key]
        # Score the lower, single-history panel against its own supplied layout.
        faces = json.loads((HERE/'records'/key/'home.json').read_bytes())['faces']
        directions = chart(faces).xyz[:12]
        target = np.argwhere(np.triu(directions@directions.T>0,1)).tolist()
        result = dict(axes=frame(u,v).tolist(),edges=np.argwhere(np.triu(v==1)).tolist(),
                      target=target,
                      seals=[z['seal'] for z in manifest[key]['receipts']],questions=[])
        for q in data['questions']:
            item = dict(truth=q['truth'],sites=q['sites'])
            for name in ['loops','electric']:
                panel = []
                for r in q[name]:
                    x = np.array(r['reading'])
                    s = events(x)
                    alarm = np.flatnonzero(abs(s)>=np.log(40*WINDOW))
                    if (0 if not len(alarm) else int(np.sign(s[alarm[0]])*(alarm[0]+1)))!=r['observed']:
                        raise ValueError('prefix crossing differs')
                    panel.append(dict(at=r['observed'],odds=r['odds'],score=np.round(s,6).tolist()))
                item[name] = panel
            result['questions'].append(item)
        records[key] = result
    return records


def build():
    body = json.dumps(extract(),separators=(',',':'),allow_nan=False)
    return (HERE/'delay_template.html').read_text().replace('/*RECORDS*/',body)


if __name__=='__main__':
    cli = argparse.ArgumentParser()
    cli.add_argument('output',type=Path)
    cli.parse_args().output.write_text(build())
