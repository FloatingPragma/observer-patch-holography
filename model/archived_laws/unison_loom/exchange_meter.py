"""Two complementary tests with independent sign errors and arbitrary waits."""
import json
import numpy as np
from .exchange import reciprocal,HERE,KEYS,travel

ALPHA = .05/14
DISTANCES = [.5,.7,.8,.9,.95,1.]
ANGLE = {'L1':travel.RATE,'law':np.pi/6}
EPS = 1.e-8


def paired():
    rows = []
    groups = []
    for h,key in enumerate(KEYS):
        d = travel.prep(key)[-1]
        cert = json.loads((HERE/"exchange_calibration.json").read_bytes())[key]
        if len(d)!=cert["count"] or not cert["error"]<EPS/10:
            raise ValueError("uncertified detector precision")
        r = d[reciprocal(d)]
        rows.append(r)
        groups.extend([h]*len(r))
    data = np.vstack(rows)
    part = {key:np.asarray(groups)==i for i,key in enumerate(KEYS)}
    part.update(all=np.ones(len(data),bool),one=(data['age']==1).all(1),
                first=data['write'][:,0]==1,shorter=~part[KEYS[0]],
                home0=(data['origin']==0).any(1))
    return data,part


def tangent(d,theta):
    c = d['cross']*np.exp(-1j*d['age']*theta)
    s = theta*c.imag
    # p(z) = A + Re c exp(-i theta (z-1)), s is the derivative at 1.
    # After division by s, curvature is nonpositive throughout [0,2].
    ok = (abs(s)>.001)&(np.sign(s)*c.real*np.cos(theta)-
                       abs(c.imag)*np.sin(theta) > 1.e-5)
    keep = ok.all(1)
    scores = np.zeros((len(d),4))
    slopes = s[keep]
    square = (1/slopes**2).sum(1)
    weight = 1/square
    p = d['offset'][keep]+c.real[keep]
    reading = ((d['plus'][keep]-p)/slopes).sum(1)
    scores[keep] = np.column_stack([weight,weight*reading,
                 weight*np.sum(1/abs(slopes),axis=1),weight**2])
    return scores


def summarize(scores):
    sw,y,scale,ss = scores.sum(0)
    if sw==0:
        return None
    margin = np.sqrt(.5*np.log(1/ALPHA)/sw)+EPS*scale/sw
    upper = -y/sw+margin
    rms = np.sqrt(np.clip(upper-upper**2/4,0.,1.)) if upper<2 else 1.
    return dict(used=int((scores[:,0]>0).sum()),effective=sw*sw/ss,raw=-y/sw,
                margin=margin,upper=upper,rms=rms)


def extrema(a,z,stop,theta):
    # Full range for 0 <= u <= stop, with stop no larger than two.
    end = (z*np.exp(-1j*theta*stop)).real
    angle = np.angle(z)
    positive = (angle>=-1.e-12)&(angle<=theta*stop+1.e-12)
    negative = (angle<=-np.pi+theta*stop+1.e-12)|(angle>=np.pi-1.e-12)
    hi = np.where(positive,abs(z),np.maximum(z.real,end))
    lo = np.where(negative,-abs(z),np.minimum(z.real,end))
    return a+lo,a+hi


def instruments(d,theta,r):
    a = d['offset']
    z = d['cross']*np.exp(-1j*theta*(d['age']-1))
    ref = a+(z*np.exp(-1j*theta)).real
    lo,hi = extrema(a,z,np.sqrt(1-r*r),theta)
    centre = np.clip(np.clip(ref,lo,hi),1.e-5,1.-1.e-5)
    if np.any(ref<=0) or np.any(ref>=1):
        raise ValueError('singular reference')
    on = ref/centre
    off = (1-ref)/(1-centre)
    return a,z,on,off


def split(r,bins):
    # x and 2-x are the times available for the two final segments.
    # Round both up within each cell. Reverse the cell order on arm two.
    x = np.linspace(r,2-r,bins+1)[1:]
    return np.sqrt(np.maximum(0.,(x-r)*(x+r)))+1.e-11


def maximum(a,z,on,off,theta,r,bins=512):
    u = split(r,bins if r<1 else 1)
    # At fixed x allow any smaller proper duration in either direction.
    bound = np.empty(len(a))
    for start in range(0,len(a),100):
        sel = slice(start,start+100)
        def arm(i):
            lo,hi = extrema(a[sel,i,None],z[sel,i,None],u,theta)
            diff = on[sel,i,None]-off[sel,i,None]
            return (off[sel,i,None]+np.maximum(diff*hi,diff*lo)
                    +EPS*abs(diff)+1.e-12)
        bound[sel] = np.max(arm(0)*arm(1)[:,::-1],axis=1)
    return bound


def betting(d,theta,r,bins=512):
    a,z,on,off = instruments(d,theta,r)
    M = maximum(a,z,on,off,theta,r,bins)
    raw = np.log(np.where(d['plus'],on,off)).sum(1)
    # Expected score under the reference, computed without any signs.
    q = a+(z*np.exp(-1j*theta)).real
    expected = (q*np.log(on)+(1-q)*np.log(off)).sum(1)
    cost = np.log(M)
    keep = expected>cost
    # Treat uninformative settings as a factor of one.
    return np.column_stack([keep,(raw-cost)*keep,(expected-cost)*keep,
            (np.log(np.where(d['plus'],off,on)).sum(1)-cost)*keep])


def run():
    d,part = paired()
    result = {}
    for tag,theta in ANGLE.items():
        scores = tangent(d,theta)
        panels = {label:dict(n=int(keep.sum()),mean=summarize(scores[keep]),tests={})
                  for label,keep in part.items()}
        for r in DISTANCES:
            rows = betting(d,theta,r)
            for label,keep in part.items():
                used,log,expect,flipped = rows[keep].sum(0)
                panels[label]['tests'][str(r)] = dict(used=int(used),log=log,
                                         expected=expect,flipped=flipped)
        result[tag] = panels
        print(tag,panels['all'])
    return result


if __name__=='__main__':
    (HERE/'exchange_meter.json').write_text(json.dumps(run(),indent=2,allow_nan=False)+'\n')
