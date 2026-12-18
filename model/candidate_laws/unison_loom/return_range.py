"""Test a clock conversion on matched returning-load intervals. No assumed radius fit."""
from math import exp, expm1, log, log1p
import json
from .bearing_budget import GAMMA
from .law import HERE
from .load_signal import four


def control(gamma,gap):
    """Give the same eight endpoints in a static and an expanding reading.

    In both examples one cycle lasts one time unit at both ends. Wait one
    at C. Choose the same radial speed both ways within each trip. Scale the
    later one to half the limiting speed. The expansion rate is supplied.
    """
    if not (gamma>=0 and gap>0):
        raise ValueError('positive send gap and nonnegative expansion required')
    # For speed v, the matched comoving separation in initial time units
    # at launch t is v exp(-H t) (exp(-H)-exp(-2H))/(H*(1+exp(-H))).
    u = exp(-gamma)
    f = u*(-expm1(-gamma))/(gamma*(1+u)) if gamma else .5
    leg = -log1p(-gamma*f)/gamma if gamma else f
    growth = exp(gamma*gap)
    return dict(gamma=gamma,growth=growth,first_speed=.5/growth,second_speed=.5,
                outgoing=leg,dwell=1.,incoming=1.-leg,initial_range=.5*f/growth)


def run():
    doc = json.loads((HERE/'load_signal.json').read_bytes())
    fit = json.loads((HERE/'modular_clock.json').read_bytes())['L1']['best']
    phase = json.loads((HERE/'return_clock.json').read_bytes())
    if abs(fit['phase']-phase['phase'])>1.e-10:
        raise ValueError('different hand calibration')
    repeated = []
    windows = {}
    for key,b in doc.items():
        if not key.startswith('L2'):
            continue
        rows = [r for r in b['selected'] if four(r)]
        for repeat in b['repeated']:
            x,y = repeat['contacts']
            if [i[1] for i in x]!=[i[1] for i in y]:
                raise ValueError('different slots')
            gaps = [j[0]-i[0] for i,j in zip(x,y,strict=True)]
            if len(set(gaps))!=1:
                raise ValueError('unequal repeated gaps')
            repeated.append(dict(key=key,route=repeat['route'],same=len(set(repeat['kinds']))==1,
                gaps=gaps,cycles=[x[3][0]-x[0][0],x[2][0]-x[1][0]]))
        short = [r for r in rows if r['contact'][0]<=52]
        A = {r['sender'] for r in short}
        C = {r['path'][2] for r in short}
        roles = [r for r in short if r['sender'] in A-C and r['path'][2] in C-A]
        windows[key] = dict(disjoint=len(roles),two=sum(r['steps']==6 for r in roles),
                           senders=sorted(A-C),reflectors=sorted(C-A))
    same, = [r for r in repeated if r['same']]
    if same['cycles']!=[2,1]:
        raise ValueError('different timing')
    gap = same['gaps'][0]
    controls = {k:control(g,gap) for k,g in [('flat',0.),('area',GAMMA),
                    ('matched',fit['log_delay_scale']),('ten_percent',log(1.1)/gap)]}
    return dict(pairs=repeated,calibrations=controls,stations=windows)


if __name__=='__main__':
    data = run()
    (HERE/'return_range.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    for key,case in data['calibrations'].items():
        print(key,case)
