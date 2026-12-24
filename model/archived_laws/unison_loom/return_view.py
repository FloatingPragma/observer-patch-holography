"""Assemble an offline comparison from the reported routes and signed readings."""
import argparse
import json
from pathlib import Path

from .law import HERE
from .load_signal import Visits, shuttle


def collect():
    book = json.loads((HERE/'load_signal.json').read_bytes())
    ranges = json.loads((HERE/'return_range.json').read_bytes())
    routes = []
    for key,history in book.items():
        if not key.startswith('L2'):
            continue
        visits = Visits(key)
        for row in history['selected']:
            if not shuttle(row):
                continue
            steps = []
            for (w,e),src,dst in zip(row['moves'],row['path'][:-1],row['path'][1:],strict=True):
                k = visits.edge.index(e)
                u,v,x,y,_ = visits.raw[(w-1)*visits.M+k]
                a,b = visits.pair[k]
                if (a,b)==(dst,src):
                    u,v,x,y = v,u,y,x
                elif (a,b)!=(src,dst):
                    raise ValueError('unmatched comparison')
                if row['sent'] and [u,v,x,y]!=[1+row['kind'],1,1,1+row['kind']]:
                    raise ValueError('incomplete round trip')
                steps.append([w,e,src,dst,u,v,x,y,visits.slot[k][src]+1,visits.slot[k][dst]+1])
            routes.append(dict(key=key,steps=steps,sent=row['sent'],kind=row['kind']))
    return dict(routes=routes,calibrations=ranges['calibrations'])


def render():
    data = json.dumps(collect(),allow_nan=False,separators=(',',':'))
    return (HERE/'return_template.html').read_text().replace('/* ROUTES */null',data)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output',type=Path)
    dest = parser.parse_args().output
    if dest.exists() and not dest.read_text().startswith('<!doctype html>\n<!-- Loom returns -->'):
        raise FileExistsError('choose a separate output')
    dest.write_text(render())
    print(dest,dest.stat().st_size)
