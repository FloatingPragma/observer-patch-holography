"""Assemble an offline inspector for the posted measurements and likelihood scores."""
import argparse
import json
from pathlib import Path

from .law import HERE
from .latency import packet


def panels():
    book = json.loads((HERE/'local_choices.json').read_bytes())
    events = json.loads((HERE/'later.json').read_bytes())['receivers']
    for key,item in book.items():
        info,tape,_,j,o,c,_,_ = packet(key)
        visit = {(v['write'],v['edge']):v for v in events[key]['events']}
        item['pulses'] = [visit[tuple(p)] for p in item['events']]
        for index,v in enumerate(item['pulses']):
            t,e = v['write']-1,v['edge']
            if (v['detectors']!=[o[t,e],c[t,e],o[t+1,e]] or
                    v['bit']!=((item['truth']>>index)&1) or
                    v['transferred']!=j[t,e] or v['next_transfer']!=j[t+1,e]):
                raise ValueError('wrong choice or measurement')
        for who,r in item['readings'].items():
            if len(r['scores'])!=2**len(item['pulses']):
                raise ValueError('missing alternative')
            if who!='shared' and not set(r['corners'])<=set(info['faces'][int(who)]):
                raise ValueError('nonlocal detector')
    return book


def render():
    data = json.dumps(panels(),separators=(',',':'),allow_nan=False)
    return (HERE/'choices_template.html').read_text().replace('/* CHOICES */null',data)


if __name__=='__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('output',type=Path)
    path = cli.parse_args().output
    if path.exists() and not path.read_text().startswith('<!doctype html>\n<!-- Loom choices -->'):
        raise FileExistsError('choose a separate output')
    path.write_text(render())
    print(path,path.stat().st_size)
