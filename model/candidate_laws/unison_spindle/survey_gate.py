"""Gate an opening loop report with a separate recorded contact comparison."""
import json
from math import sqrt

import numpy as np
from scipy.special import ndtr, rel_entr
from scipy.stats import chi2, norm

from ..chime import ports
from ..unison_loom import balance, reader, ruler
from . import overlap_power, spacing
from .clock import HERE


def eligible(info,settings):
    """A ring may vary freely only when neither its six turns nor its
    transaction outcomes feed the chosen source on this write."""
    m = reader.layout(info)
    ancestry = [set() for _ in range(m.n)]
    block = np.zeros((len(m.pair),len(m.pair)),bool)
    for stage in m.visits:
        for edge in stage:
            i,j = m.pair[edge]
            prior = ancestry[i] | ancestry[j] | {edge}
            ancestry[i] = ancestry[j] = prior
            block[edge,list(prior)] = True
    for _,ids,_ in m.rings:
        for ring in ids:
            block[np.ix_(ring,ring)] = True
    good = ~block[:,settings['ids']].any(axis=2)
    return good,complete_charts(good,settings['path'])


def complete_charts(good,words):
    # It suffices to have all four words with any one chosen last axis.
    choices = []
    for label in '015':
        target = sorted({p for p in words if p[2]==label})
        if len(target)!=4:
            raise ValueError('incomplete port orders')
        choices.append(np.all([np.any(good[:,words==word],axis=1) for word in target],axis=0))
    return np.column_stack(choices)


def matching(good,charts):
    """Inject rings into eligible sources using address order for ties."""
    taken = {}
    allowed = good&charts.any(axis=1)[:,None]
    def place(ring,seen):
        for edge in np.flatnonzero(allowed[:,ring]):
            if edge in seen:
                continue
            seen.add(edge)
            if edge not in taken or place(taken[edge],seen):
                taken[edge] = ring
                return True
        return False
    for ring in range(good.shape[1]):
        if not place(ring,set()):
            raise ArithmeticError('incomplete disjoint matching')
    return np.asarray(sorted(taken,key=taken.get))


def affinity(change,b):
    return np.exp(-change**2*b**2/(12*(1+b**2)))


def pass_probability(d,b):
    return .5*np.sqrt(1+b*b)*np.exp(-(b*d)**2/12)


def certificate(charts,D,delta,good,words,peers):
    # The three contacts are tested separately. This is a support calculation.
    usable = charts.any(axis=1)
    homes = np.flatnonzero(abs(D)@usable.astype(int)==3)
    changed = homes[delta[homes]!=0]
    one = None
    if len(changed):
        h = int(changed[0])
        one = dict(home=h,change=int(delta[h]),edges=np.flatnonzero(D[h]).tolist())
    contacts = np.nonzero(D)[1].reshape(len(D),3)
    common = good[contacts].all(axis=1)
    joint = complete_charts(common,words)
    full = joint.any(axis=1)
    ready = full&full[peers].all(axis=1)
    mismatch = (delta!=0)&(delta[:,None]+delta[peers]!=0).all(axis=1)
    witness = np.flatnonzero(ready&mismatch)
    example = None
    if len(witness):
        h = int(witness[0])
        stars = np.r_[h,peers[h]]
        example = dict(stars=stars.tolist(),changes=delta[stars].tolist(),
                       contacts=contacts[stars].tolist(),chart_index=np.argmax(joint[stars],axis=1).tolist(),
                       rings=[np.flatnonzero(common[j]).tolist() for j in stars])
    return dict(available=int(usable.sum()),homes=len(homes),changes=len(changed),first=one,
                triple_homes=int(full.sum()),witnesses=len(witness),example=example,
                lower=float(np.sum(delta[changed]**2)/36))


def first(info,tape,signs,labelled=False):
    settings = ruler.settings(info,tape['lo'][0],tape['hi'][0])
    good,charts = eligible(info,settings)
    D,chosen,J,_,delta,_,o,c,loop,B = balance.observations(info,tape,signs)
    coverage = certificate(charts,D,delta[0],good,settings['path'],np.asarray(info['partners']))
    if labelled:
        contacts = np.nonzero(D)[1].reshape(len(D),3)
        common = good[contacts].all(axis=1)
        triple = complete_charts(common,settings['path'])
        homes = np.array([i for i in chosen if triple[i].any()])[:len(settings['faces'])]
        idx = matching(common[homes].T,np.ones((good.shape[1],1),bool))
        settings = {k:val[idx] for k,val in settings.items()}
    faces = settings['faces']
    trace = tape['rate'][0,faces,2:]
    corrected = (trace[:,0]+1j*trace[:,1])*np.exp(.5j*settings['phase'])
    uniform = ndtr(corrected.imag/sqrt(3))
    if labelled:
        label = np.floor(3*uniform).astype(int)
        uniform = 3*uniform-label
        edges = contacts[homes,label]
        coverage['selection'] = dict(homes=homes.tolist(),labels=label.tolist(),
                                     chart_index=np.argmax(triple[homes],axis=1).tolist())
    else:
        edges = matching(good,charts)
    n = overlap_power.angles(info,D)[edges]
    x,question = settings['x'],settings['n']
    b = (n*x[:,1:]).sum(axis=1)
    d = (c[0]-o[0])[edges]
    y = corrected.real
    admit = uniform<pass_probability(d,b)

    # Predict from the settings and transfers, withholding all meter outcomes.
    m = reader.layout(info)
    turns = reader.pulses(ports.H[m.port],(tape['lo'][0]-tape['hi'][0])/sqrt(12))
    z,_ = reader.loops_and_gradient(m,turns)
    I = (J[0]-B@((2*z[:,1]-3*z[:,3])/5))[edges]
    prob = .5*affinity(I,b)
    order = [2,1,0,5,4,3]
    xx,nn = ruler.halves(settings['z'][:,order],settings['labels'][:,order])
    mean = 2*(x*question).sum(axis=1)
    X = (J[0]-B@loop[0])[edges]
    return coverage,dict(face=faces,edge=edges,chart=np.argmax(charts[edges],axis=1),X=X,
                available=good[edges].sum(1),b=b,d=d,I=I,admit=admit,prob=prob,
                y=y,mean=mean,reverse=2*(xx*nn).sum(axis=1),
                flat=mean+2*question[:,0]*(1-x[:,0]),height=x[:,0])


def score(v):
    a,p = v['admit'],v['prob']
    y,mu = v['y'][a],v['mean'][a]
    D,I,X = v['d'],v['I'],v['X']
    def check(guide):
        z = float((D@guide)/sqrt(6*(guide@guide)))
        return dict(z=z,lower=max(0.,z-norm.isf(.025))**2)
    def compare(other):
        return dict(log_gain=float(((y-other)**2-(y-mu)**2).sum()/6),
                    expected=float(np.sum((mu-other)**2)/6))
    null = np.full(len(a),.5)
    same = np.full(len(a),p.mean())
    def trial(rival):
        return dict(log_gain=float(np.sum(np.log(np.where(a,p/rival,(1-p)/(1-rival))))),
                    expected=float(np.sum(rel_entr(p,rival)+rel_entr(1-p,1-rival))))
    def cost(x):
        return dict(n=len(x),chi2=float(x@x),upper=float(chi2.sf(x@x,len(x))))
    return dict(n=len(a),admitted=int(a.sum()),expected=float(p.sum()),
                flat_gate=trial(null),constant_gate=trial(same),
                power=float(I@I/6),electric=float(D@D/6-len(a)),
                impulse=cost((D-I)/sqrt(6)),source_free=cost(D/sqrt(6)),
                settings=check(I),measured=check(X),
                answer=cost((y-mu)/sqrt(3)),blind=compare(np.zeros_like(y)),
                reverse=compare(v['reverse'][a]),flat=compare(v['flat'][a]))


def report(labelled=False):
    book = json.loads((HERE/'manifest.json').read_bytes())
    records = {}
    choices = {}
    for key,expected in book.items():
        info,tape,signs,got = spacing.receive(HERE/'records'/key)
        if got!=expected['receipts']:
            raise ValueError('different deliveries')
        coverage,v = first(info,tape,signs,labelled)
        records[key] = v
        choices[key] = dict(coverage=coverage,edges=v['edge'].tolist(),faces=v['face'].tolist(),
                            chart_index=v['chart'].tolist(),fewest=int(min(v['available'])),
                            accepted=v['face'][v['admit']].tolist(),score=score(v))
    groups = {}
    for label in ('L1','L2','all'):
        keep = [r for k,r in records.items() if label=='all' or k.startswith(label)]
        groups[label] = score({k:np.concatenate([row[k] for row in keep]) for k in keep[0]})
    return dict(panels=choices,groups=groups)


if __name__=='__main__':
    for name,labelled in [('survey_gate',False),('labelled_gate',True)]:
        out = report(labelled)
        (HERE/(name+'.json')).write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
        print(name,out['groups']['all'])
