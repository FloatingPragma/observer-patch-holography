"""Two active writes, three nested checks of the drift. See DRIFT_TEST.md."""
import json

import numpy as np
from numpy.polynomial.hermite_e import hermegauss
from scipy.special import erf
from scipy.stats import binom, chi2, norm

from ..chime import ports, sphere
from ..unison_dwell.read import receive
from . import balance, reader
from .law import HERE, BOOKINGS

REFERENCE = 1/3
GRID = (-1/3, 0., 1/6, REFERENCE, 2/3)
ALPHA = .05/(3*len(GRID))
VAR = 1/reader.S
KNOTS = np.linspace(-1., 1., 257)


def measured(info, tape):
    """No force law, private variable, hand sign or simulation seed."""
    C = balance.loops(info, balance.design(info)[0])
    keep = np.zeros(C.shape[1], dtype=bool)
    occupied = np.zeros(len(C), dtype=bool)
    for j, edges in enumerate(C.T != 0):
        if not occupied[edges].any():
            keep[j] = True
            occupied |= edges
    z = np.sqrt(reader.S)*(tape['lo'][0]-tape['hi'][0])/2
    b = tape['rate'][1,:,2]+1j*tape['rate'][1,:,3]
    return dict(phi=z@C, close=tape['close'][0]@C,
                select=((tape['lo'][1]+tape['hi'][1])/2)@C,
                b=b, keep=keep, variance=VAR*(C*C).sum(axis=0))


def initial(info, opening):
    """Initial links and the first electric kick from the opening and contacts."""
    C = balance.loops(info, balance.design(info)[0])
    mesh = reader.layout(info)
    words = sphere._codes(info).reshape(mesh.n, -1, 3).astype(int)
    code = words[mesh.pair[:,0],0,mesh.slot[:,0]]
    j = code//3 % 3-code//27
    z = np.sqrt(reader.S)*opening/2
    U = reader.pulses(ports.H[mesh.port], z)
    _, gradient = reader.loops_and_gradient(mesh, U)
    E = j[:,None,None]*reader.Y - reader.H*gradient
    return C, mesh, z, U, E


def trace_curve(mesh, U, E, grid):
    """Only the two-dimensional blocks enter this ordered ring trace."""
    eig, V = np.linalg.eigh(-1j*E[:,3:,3:])
    values = np.zeros((len(grid),mesh.corners),complex)
    for start in range(0,len(grid),16):
        b = slice(start,start+16)
        phase = np.exp(1j*grid[b,None,None]*eig)
        advance = (V*phase[...,None,:])@reader.adjoint(V)
        links = U[:,3:,3:]@advance
        for f, edges, rev in mesh.rings:
            v = links[:,edges]
            v[:,rev] = reader.adjoint(v[:,rev])
            prod = v[:,:,0]
            for j in range(1,edges.shape[1]):
                prod = v[:,:,j]@prod
            values[b,f] = prod.trace(axis1=-1,axis2=-2)
    return values, np.max(abs(eig),axis=1)


def predicted(info, opening):
    """Optional extra calibration. Predict E₁ and doublet traces under each drift."""
    C, mesh, z, U, E = initial(info, opening)
    e = E[:,:3,:3].trace(axis1=1, axis2=2).imag
    r = e@C
    traces, sizes = trace_curve(mesh,U,E,np.r_[GRID,KNOTS])
    out = dict(r=r, curves=traces[len(GRID):].T, curvature=2*(sizes@abs(C))**2)
    for d,trace in zip(GRID,traces[:len(GRID)],strict=True):
        if np.max(abs((trace*np.exp(.5j*(z@C+d*r))).imag)) > 1.e-10:
            raise ArithmeticError('inconsistent determinant phase')
        out[d] = trace
    return out


def rival(d):
    return 0. if d == REFERENCE else REFERENCE


def success(mean, shift, sd, selector, order=64):
    """Alternative sign probability. Integrate just one real close-noise variable."""
    x, w = hermegauss(order)
    angle = shift[:,None]+sd[:,None]*x
    a = mean[:,None]/np.sqrt(2*VAR)
    m = erf(a*np.cos(angle))*erf(a*np.sin(angle))
    return (1+selector*(m@w)/np.sqrt(2*np.pi))/2


def signs(data, d):
    """Independent of the kick model. Only edge-disjoint measured rings."""
    a = data['keep']
    phase = data['phi'][a]+d*data['close'][a]
    selector = np.sign(np.sin((d-rival(d))*data['select'][a]))
    statistic = (data['b'][a]**2*np.exp(1j*phase)).imag*selector
    if np.any(statistic == 0):
        raise ArithmeticError('unresolved sign')
    n, wins = len(statistic), int(np.sum(statistic > 0))
    return dict(n=n, positive=wins, p=float(min(1.,2*binom.cdf(min(wins,n-wins),n,.5))))


def sign_power(data, model, d):
    """Separate design sensitivity under the supplied reference, conditional on selector."""
    a = data['keep']
    selector = np.sign(np.sin((d-rival(d))*data['select'][a]))
    p = success(abs(model[REFERENCE][a]), (d-REFERENCE)*model['r'][a]/2,
                d*np.sqrt(data['variance'][a])/2, selector)
    density = np.ones(1)
    for prob in p:
        density = np.convolve(density, [1-prob, prob])
    n, k = len(p), np.arange(len(p)+1)
    reject = 2*binom.cdf(np.minimum(k,n-k),n,.5) <= ALPHA
    return dict(expected_positive=float(p.sum()), power=float(density[reject].sum()))


def gaussian(z, shift):
    cut = norm.isf(ALPHA/2)
    return dict(z=float(z), p=float(2*norm.sf(abs(z))), reference_shift=float(shift),
                power=float(norm.sf(cut-shift)+norm.cdf(-cut-shift)))


def orientation(data, model, d):
    """Given the first impulse prediction, arbitrary real trace height per ring."""
    rotate = np.exp(.5j*(data['phi']+d*model['r']))
    value = data['b']*rotate
    w = value.real*np.sin((d-rival(d))*model['r'])
    scale = np.sqrt(VAR*(w@w))
    return gaussian((w@value.imag)/scale, (w@(model[REFERENCE]*rotate).imag)/scale)


def full(data, model, d):
    """Optional full trace calibration. The contrast depends on design only."""
    w = model[rival(d)]-model[d]
    difference = data['b']-model[d]
    scale = np.sqrt(VAR*np.vdot(w,w).real)
    row = gaussian(np.vdot(w,difference).real/scale,
                   np.vdot(w,model[REFERENCE]-model[d]).real/scale)
    loss = np.vdot(difference,difference).real/VAR
    return dict(**row, chi2=float(loss), df=2*len(w), upper=float(chi2.sf(loss,2*len(w))))


def sweep(data, model, alpha=.05):
    """Exploratory inversion on [-1,1] of one fixed trace projection."""
    w = model[REFERENCE]-model[0.]
    scale = np.sqrt(VAR*np.vdot(w,w).real)
    z = (w.conj()@(data['b'][:,None]-model['curves'])).real/scale
    delta = KNOTS[1]-KNOTS[0]
    pad = delta**2*(abs(w)@model['curvature'])/(8*scale)
    cutoff = norm.isf(alpha/2)+pad+1.e-7
    keep = ((np.minimum(z[:-1],z[1:]) <= cutoff) &
            (np.maximum(z[:-1],z[1:]) >= -cutoff))
    ids = np.flatnonzero(keep)
    parts = np.split(ids, np.flatnonzero(np.diff(ids)>1)+1)
    return dict(alpha=alpha, step=float(delta), interpolation=float(pad),
                outer=[[float(KNOTS[i[0]]),float(KNOTS[i[-1]+1])] for i in parts if len(i)])


def read(key, manifest):
    info,tape,_,receipt = receive(HERE/'records'/key)
    if receipt != manifest[key]['receipts'] or info['passes'] < 2:
        raise ValueError('wrong delivery or fewer than two writes')
    return (measured(info,tape), predicted(info,tape['lo'][0]-tape['hi'][0]),
            receipt[0]['active_sha256'])


def combine(rows):
    def stack(idx):
        return {k:np.concatenate([r[idx][k] for r in rows]) for k in rows[0][idx]}
    data, model = stack(0), stack(1)
    return dict(rings=len(data['b']), exploratory=sweep(data,model), comparisons=[
        dict(d=d, signs=signs(data,d), sensitivity=sign_power(data,model,d),
             orientation=orientation(data,model,d), full=full(data,model,d))
        for d in GRID])


def run():
    manifest = json.loads((HERE/'manifest.json').read_bytes())
    rows = {f'L{l}-{s}':read(f'L{l}-{s}',manifest) for l,s in BOOKINGS}
    panels = {k:dict(active_sha256=r[2], disjoint=np.flatnonzero(r[0]['keep']).tolist())
              for k,r in rows.items()}
    return dict(alpha_each=ALPHA, panels=panels, pooled=combine(list(rows.values())),
                by_level={l:combine([r for k,r in rows.items() if k.startswith(l)])
                          for l in ['L1','L2']})


if __name__ == '__main__':
    result = run()
    (HERE/'drift_test.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    for row in result['pooled']['comparisons']:
        print(row)
