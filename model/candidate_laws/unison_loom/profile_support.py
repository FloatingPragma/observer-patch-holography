"""A common first possible response for every candidate rise curve."""
import json
import numpy as np

from .profile_joint import HERE, KEYS, panels, electric, fractions, delays, weighted
from .profile_static import response, compare, contribution
from .profile_width import RATES


def matched(train,kind,g,wide):
    d = fractions(train[0],kind,wide)
    def at(T):
        rise = delays(d,g,T)
        # Distinguish a support constraint from the timescale of the response.
        fit = [response(p,p.hops-n,rise) for n,p in enumerate(train,1)]
        return sum(n*weighted(p,x) for n,(p,x) in enumerate(zip(train,fit),1)),float(T),fit
    _,best,_ = min((at(t) for t in range(101)),key=lambda a:a[0])
    cost,t,pred = min((at(t/20) for t in range(max(0,int(best*20)-20),int(best*20)+21)),
                      key=lambda v:v[0])
    return dict(kind=kind,g=g,wide=wide,T=t,training=cost),pred


def run():
    train = [f(KEYS[4:6]) for f in (panels,electric)]
    test = [f(KEYS[6:]) for f in (panels,electric)]
    single = {k:[f([k]) for f in (panels,electric)] for k in KEYS[6:]}
    doc = {}
    for name,wide in [('point',False),('ring',True)]:
        book = {}
        for group,shapes in [('ball',[1.,.95,.9,.8,.75,.5,.25]),('arc',['arc']),('hop',['hop'])]:
            grid = [matched(train,k,g,wide) for g in RATES for k in shapes]
            for sign,key in [(-1,'shrink'),(0,'steady'),(1,'grow')]:
                book[group+'_'+key] = min((r for r in grid if np.sign(r[0]['g'])==sign),
                                            key=lambda r:r[0]['training'])
        base = book['ball_grow'][1]
        out = {}
        for key,(meta,pred) in book.items():
            out[key] = dict(**meta,held=compare(test,base,pred),
                            individual={k:contribution(test,v,base,pred) for k,v in single.items()})
        doc[name] = out
    return doc


if __name__=='__main__':
    doc = run()
    (HERE/'profile_support.json').write_text(json.dumps(doc,indent=2,allow_nan=False)+'\n')
    for group,pane in doc.items():
        for key,row in pane.items():
            m = row['held']
            print(group,key,row['kind'],row['g'],row['T'],np.round([row['training'],m['q'],
                   m['gain'],m['se'],m['guide_direction']],2))
