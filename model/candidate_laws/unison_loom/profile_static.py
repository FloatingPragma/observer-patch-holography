"""Allow an earlier signal than the detector's characteristic response."""
import json

import numpy as np

from .profile_joint import (HERE, KEYS, panels, electric, predict, fractions, fit,
                            weighted, square, assessment, diagnostic)


def response(p,front,shift):
    t = np.arange(len(p.y))[:,None]
    exposed = t>=front
    levels = np.zeros_like(p.y)
    w = np.broadcast_to(p.count,levels.shape)
    levels[exposed] = np.maximum(0,fit((t-shift)[exposed],w[exposed],p.y[exposed]))
    return levels


def fixed(train,kind,width,extra,start):
    d = fractions(train[0],kind,width)
    def evaluate(T):
        pred = [response(p,d*start-extra,d*T-extra) for p in train]
        err = sum(n*weighted(p,y) for n,(p,y) in enumerate(zip(train,pred),1))
        return (err,float(T),pred)
    best = min((evaluate(t) for t in np.arange(start,101,1.)),key=lambda x:x[0])[1]
    err,T,pred = min((evaluate(t/20) for t in range(int(20*best)-20,int(20*best)+22)
                   if t/20>=start),key=lambda x:x[0])
    return dict(kind=kind,front=float(start),shift=T,training=err),pred


def compare(test,base,pred):
    row = diagnostic(test,pred,40)
    norm = sum(square(p.cov,x-y) for p,x,y in zip(test,pred,base,strict=True))
    row['gain'] = assessment(test,base)['q']-row['q']
    row['se'] = 2*np.sqrt(norm)
    return row


def contribution(test,held,base,pred):
    """Attribute the pooled gain to one sphere, using the same pooled weights."""
    gain,variance = 0.,0.
    for p,h,a,b in zip(test,held,base,pred,strict=True):
        w = np.linalg.solve(p.cov,(b-a)[:,:,None])[:,:,0]
        gain += np.sum(w*(h.y-(a+b)/2))
        variance += h.error(w)**2
    return dict(gain=float(gain),se=float(np.sqrt(variance)))


def run():
    models = json.loads((HERE/'profile_width.json').read_bytes())
    speed2 = json.loads((HERE/'facets.json').read_bytes())['5']['groups']['L2']['speed2']
    speed = 4*np.sqrt(speed2)/3
    train = [f(KEYS[4:6]) for f in (panels,electric)]
    test = [f(KEYS[6:]) for f in (panels,electric)]
    single = {k:[f([k]) for f in (panels,electric)] for k in KEYS[6:]}
    out = {}
    for name,candidates in models.items():
        model = candidates['ball_grow']
        base = predict(train,model)
        width,extra = model['wide'],model['extra']
        T,g = model['T'],model['g']
        slope = -np.expm1(-g*T)/g
        offers = {'angular_modes':('hop',12/speed),'graph':('hop',12.),
                  'ball':(1.,slope),'arc':('arc',slope)}
        saved = {}
        def report(pred):
            each = {k:contribution(test,v,base,pred) for k,v in single.items()}
            return dict(held=compare(test,base,pred),individual=each)
        for key,(kind,start) in offers.items():
            meta,pred = fixed(train,kind,width,extra,start)
            saved[key] = dict(**meta,**report(pred))
        for key in ['ball_grow','ball_steady','arc_steady','hop_steady']:
            saved[key] = report(predict(train,candidates[key]))
        out[name] = saved
    return dict(speed=float(speed),comparisons=out)


if __name__=='__main__':
    doc = run()
    (HERE/'profile_static.json').write_text(json.dumps(doc,indent=2,allow_nan=False)+'\n')
    for pane,data in doc['comparisons'].items():
        for name,c in data.items():
            if 'shift' in c:
                m = c['held']
                print(pane,name,np.round([c['front'],c['shift'],m['q'],m['gain'],m['se']],3))
