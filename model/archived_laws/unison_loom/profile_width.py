"""The same travel test with an extended opening and alternative time resolution."""
import json
import numpy as np
from .profile_joint import HERE, KEYS, panels, electric, predict, calibrate, assessment, diagnostic, square

RATES = [-.04,-.02,-.01,-.005,0.,.005,.01,.02,.03,.04,.05,.075,.1,.2,3.]


def evaluate(train,test,wide,extra):
    curves = {}
    for group,shapes in [('ball',[1.,.95,.9,.8,.75,.5,.25]),('arc',['arc']),('hop',['hop'])]:
        trial = [min((calibrate(train,k,g,wide,extra) for k in shapes),
                     key=lambda x:x['training']) for g in RATES]
        for label,sign in [('steady',0),('grow',1),('shrink',-1)]:
            row = min((x for x in trial if np.sign(x['g'])==sign),key=lambda x:x['training'])
            curves[group+'_'+label] = dict(**row)
    forecast = {k:predict(train,row) for k,row in curves.items()}
    base = forecast['ball_grow']
    for name,pred in forecast.items():
        res = diagnostic(test,pred,36)
        norm = sum(square(p.cov,x-y) for p,x,y in zip(test,pred,base,strict=True))
        res['gain_over_expansion'] = assessment(test,base)['q']-res['q']
        res['se_gain'] = 2*np.sqrt(norm)
        curves[name]['result'] = res
    return curves


def run():
    train = [f(KEYS[4:6]) for f in (panels,electric)]
    held = [f(KEYS[6:]) for f in (panels,electric)]
    out = {}
    for name,wide,extra in [('point',False,0),('clock',False,1),('ring',True,0),('both',True,1)]:
        out[name] = evaluate(train,held,wide,extra)
    return out


if __name__=='__main__':
    doc = run()
    (HERE/'profile_width.json').write_text(json.dumps(doc,indent=2,allow_nan=False)+'\n')
    for pane,group in doc.items():
        for k,x in group.items():
            r = x['result']
            print(pane,k,x['kind'],x['g'],x['T'],np.round([x['training'],r['q'],
                  r['gain_over_expansion'],r['se_gain'],r['guide_direction']],2))
