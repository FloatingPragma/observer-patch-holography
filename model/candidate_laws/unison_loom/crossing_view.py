"""An offline reading of the alternating comparisons without a fitted position."""
import argparse
import json
from pathlib import Path

from . import rim_chain, rim_pairs, rim_range
from .latency import packet
from .remote_trips import HERE,KEYS,Visits


def observations(key,groups):
    info,tape,signs,*_ = packet(key)
    book = Visits(key)
    reference = {k:list(f(info,book)) for k,f in
                 [('isolated',rim_range.delayed),('next',rim_pairs.extended),('same',rim_chain.immediate)]}
    by_mode = {}
    for tag in ['same','both','next','isolated']:
        link = groups[tag]['single']
        start = link['early']
        if start not in reference['isolated']:
            raise ValueError('unverified initial choice')
        a,b,t = start['D'],start['C'],start['w']
        rows = [start]+[e['receipt'] for e in link['legs']]
        reads = []
        for i,z in enumerate(rows):
            s,c,d = z['w'],z['C'],z['D']
            u = link['legs'][i-1]['u'] if i else s+1
            if i:
                mode = 'same' if s==u else 'next'
                if z not in reference[mode] or c!=a or d!=b or s<=t:
                    raise ValueError('different itinerary')
                a,b,t = b,a,u
            f = book.edge.index(z['receiver_seam'])
            j = book.pair[f].index(c)
            l,r,x,y,_ = book.raw[(u-1)*book.M+f]
            if (l,r)[j]!=z['incoming']:
                raise ValueError('unmatched load')
            lo,hi = (float(tape[field][s-1,z['seam']]) for field in ['lo','hi'])
            reads.append(dict(**z,u=u,contrast=lo-hi,others=[(l,r)[1-j],(x,y)[j],(x,y)[1-j]],
                              sign=int(signs[u-1,d]),slot=book.slot[f][d]+1))
        by_mode[tag] = reads
    return dict(stop=book.T,panels=by_mode)


def render():
    saved = json.loads((HERE/'rim_chain.json').read_bytes())
    growth = json.loads((HERE/'rim_growth.json').read_bytes())
    doc = dict(bits=rim_range.BITS,forecasts=growth,records={k:observations(k,saved[k]) for k in KEYS})
    return (HERE/'crossing_template.html').read_text().replace('/* RECORDS */null',
            json.dumps(doc,separators=(',',':'),allow_nan=False))


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('output',type=Path)
    parser.parse_args().output.write_text(render())
