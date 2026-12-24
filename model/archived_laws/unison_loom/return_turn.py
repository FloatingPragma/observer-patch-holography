"""Separate a central turn's immediate return from the other measured responses."""
import json

import numpy as np
from scipy.stats import norm

from . import balance, reader
from .latency import packet
from .law import HERE, BOOKINGS
from .score import WINDOW

H, S = reader.H, reader.S


def indices(B):
    e,g = np.nonzero(B)
    if not np.array_equal(e,np.repeat(np.arange(len(B)),2)):
        raise ValueError('need two distinct end rings per edge')
    return e,g,g.reshape(-1,2)[:,::-1].ravel()


def path(B,loops,lag=False,observed=False):
    """Change ONLY the central input from the other end of this seam in its return kick."""
    e,g,f = indices(B)
    z = (2*loops[:,:,1]-3*loops[:,:,3])/5
    sent = z[:-1,f]
    if lag:
        sent = sent - np.vstack([np.zeros_like(sent[:1]),sent[:-1]])
    a = H**2*np.sign(B[e,g])*B[e,f]
    # Phase needed to undo the previous outbound contribution.
    angle = sent*a
    var = np.zeros_like(angle)
    if observed:
        var[:] = a*a*balance.ALPHA/S
        if lag:
            var[1:] *= 2
    triple = (loops[1:,g,0]+1j*loops[1:,g,1])*(np.exp(1j*angle/3+var/18)-1)
    double = (loops[1:,g,2]+1j*loops[1:,g,3])*(np.exp(-1j*angle/2+var/8)-1)
    # Nominal electric mean minus altered one, per direction.
    return H*B[e,g]*(2*triple.imag-3*double.imag)/5


def difference(B,loops,**kwargs):
    d = path(B,loops,**kwargs).reshape(len(loops)-1,len(B),2).sum(axis=-1)
    return np.vstack([np.zeros_like(d[:1]),d]).cumsum(axis=0)


def variance_bound(B,W,lag):
    """Variance upper bound for the compensated loop correction alone."""
    e,g,f = indices(B)
    a = np.abs(H**2*B[e,f])
    v = balance.ALPHA/S
    count = 2 if lag else 1
    # Angles are bounded using |m3|<=3 and |m2|<=2.
    angle = 2.4*count*a
    def square_sum(x,indices):
        y = np.zeros((len(x),B.shape[1]))
        np.add.at(y.T,indices,x.T)
        return float(np.sum(y*y))

    weight = np.abs(H*B[e,g]*np.cumsum(W[::-1],axis=0)[::-1][1:,e])
    first = 0.
    mixed = 0.
    for k,c in [(3,.4),(2,.6)]:
        first += square_sum(weight*c*angle/k,g)/S
        # Distinct f have independent noise at one time, conditional on the design.
        mixed += np.sum((weight*c)**2*np.expm1(count*v*(a/k)**2))/S
    # After integrating out the current detector, each compensated exponential
    # has Lipschitz constant exp(var/2) in its angle.
    Lip = a*(.4*np.exp(count*v*(a/3)**2/2)+.6*np.exp(count*v*(a/2)**2/2))
    changed = count**2*v*square_sum(weight*Lip,f)
    return (np.sqrt(first)+np.sqrt(changed))**2+mixed


def whiten(template,B):
    """Inverse covariance weights under unmodified balance, conditional on the guide."""
    L = np.tri(len(template))
    p,T = np.linalg.eigh(L@L.T)
    q,U = np.linalg.eigh(B@B.T)
    weights = S/(.5+H*H*balance.ALPHA*np.outer(p,q))
    return T@((T.T@template@U)*weights)@U.T


def parts(key):
    info,tape,signs,j,o,c,z,B = packet(key)
    t = min(WINDOW,len(j)-1)
    contrast = (tape['lo']-tape['hi'])/2
    rec = reader.replay(info,dict(lo=contrast,hi=-contrast),signs,stop=t)
    means,forecast = rec['loop'],rec['electric']
    loops = tape['rate'][:t]
    e = (c[:t]+o[1:t+1])/2
    z0 = (2*means[:,:,1]-3*means[:,:,3])/5
    check = np.cumsum(j[:t]-H*z0@B.T,axis=0)
    if not np.allclose(check,forecast,rtol=0,atol=1.e-9):
        raise ValueError('inconsistent circulation sign')
    res = e-forecast
    raw = e-np.cumsum(j[:t]-H*z[:t]@B.T,axis=0)
    D = balance.design(info)[0][:-1]
    def divergence(x):
        return np.linalg.solve(D@D.T,D@x.T).T@D

    rows = {}
    for name in ['omit','delay']:
        lag = name=='delay'
        full = difference(B,means,lag=lag)
        measured = difference(B,loops,lag=lag,observed=True)
        long = divergence(full)
        for part,x in [('all',full),('divergence',long),('circulation',full-long)]:
            # x depends on the contrast and transfer design alone.
            variance = (x*x).sum()/(2*S)
            electric = (res*x).sum()
            W = whiten(x,B) if part!='divergence' else x*2*S
            power = (W*x).sum()
            u = H*np.cumsum(W[::-1],axis=0)[::-1]@B
            v = (W*W).sum()/(2*S)
            loop_var = (u*u).sum()*balance.ALPHA/S
            adj_var = variance_bound(B,W,lag)
            worst = v+(np.sqrt(loop_var)+np.sqrt(adj_var))**2
            rows[name+'_'+part] = [float(v) for v in
                [(x*x).sum(),electric,variance,(raw*W).sum(),v+loop_var,(measured*W).sum(),
                 ((c[:t]-forecast)*x).sum(),((o[1:t+1]-forecast)*x).sum(),len(x)*len(B),power,adj_var,worst]]
    return rows


def result(values):
    power,total,v,raw,v_raw,changed,c,o,n,wp,adj_var,worst = np.sum(values,axis=0)
    se = np.sqrt(v)/power
    retained = 1+total/power
    width = norm.ppf(.975)*se
    return dict(readings=int(n),retained=retained,se=se,interval=[retained-width,retained+width],
                no_change_z=total/np.sqrt(v),erase_z=(total+power)/np.sqrt(v),
                closing_z=(c+power)/np.sqrt(2*v),opening_z=(o+power)/np.sqrt(2*v),
                shift_rms=np.sqrt(power/n),power=power,
                raw_no_change_z=raw/np.sqrt(v_raw),raw_sd=np.sqrt(v_raw)/wp,
                measured_projection=changed/wp,projection_sd_bound=np.sqrt(adj_var)/wp,
                raw_delta=(raw+changed)/wp,raw_delta_sd_bound=np.sqrt(worst)/wp)


def run():
    rows = {f'L{l}-{s}':parts(f'L{l}-{s}') for l,s in BOOKINGS}
    table = {}
    for group in ['L1','L2','shorter',*rows]:
        subset = [r for k,r in rows.items() if k==group or k.startswith(group)
                  or (group=='shorter' and k.startswith('L2') and k!='L2-6093')]
        table[group] = {k:result([r[k] for r in subset]) for k in subset[0]}
    return dict(table=table,sums=rows)


if __name__=='__main__':
    data = run()
    (HERE/'return_turn.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    for group in ['L2','shorter','L1']:
        for k,x in data['table'][group].items():
            print(group,k,*(round(x[t],4) for t in ['retained','se','erase_z','closing_z',
                  'opening_z','raw_no_change_z','raw_sd','measured_projection']))
