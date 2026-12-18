"""Bound the duration of the impulse response using a separate electric meter."""
import json
from math import asin, ceil, log, pi, sqrt

import numpy as np
from scipy.ndimage import uniform_filter1d
from scipy.optimize import brentq
from scipy.stats import norm

from . import boundary, spacing, thermal
from .clock import HERE

TAIL = .025


def calibration(keys, count=spacing.COUNT, phases=spacing.PHASES):
    """Profile all L2 runs at one product and one free transfer phase."""
    grid = np.linspace(0.,spacing.LIMIT,count+1)
    blocks = []
    sizes = []
    for key in keys:
        _, mesh, u, force, winding, readings = spacing.settings(key)
        sizes.append(mesh.corners)
        blocks.extend(spacing.curves(mesh,u,force,winding,readings,grid))
    keep = np.ones(sizes[0],bool)
    if min(sizes) != max(sizes):
        raise ValueError('different ring counts')
    values, angles, cp, ca = spacing.likelihood(blocks,keep,phases)
    nominal = int(np.argmin(abs(grid-spacing.REFERENCE)))
    if abs(grid[nominal]-spacing.REFERENCE)>1.e-12:
        raise ValueError('reference missing from grid')
    base = spacing.loss(blocks,keep,nominal,1/18)
    ref = .5*(sum(np.sum(abs(y)**2) for _,_,y,_,_ in blocks)/3-base)
    best = int(values.argmax())
    angle = 2*pi*angles[best]/phases
    if abs(.5*(base-spacing.loss(blocks,keep,best,angle))-values[best]+ref)>spacing.MARGIN:
        raise ValueError('wrong reference')
    bound = (cp*grid[1]**2+ca*(2*pi/phases)**2)/8+spacing.MARGIN
    loss = ref-np.maximum(values[:-1],values[1:])-bound
    survivors = np.flatnonzero(loss <= -log(TAIL))
    i, j = int(survivors[0]),int(survivors[-1]+1)
    if not 0<i<nominal<j<count:
        raise ValueError('reference or profile range')
    return dict(grid=count, phases=phases, loops=sum(sizes), interval=[float(grid[i]),float(grid[j])],
                best_product=float(grid[best]), best_phase=float(angle), reference_chi2=base,
                gain=float(values[best]-ref), allowance=bound,
                lower_excluded=float(np.min(loss[:i])), upper_excluded=float(np.min(loss[j:])))


def span(k, product):
    x,y = [2*asin(k[i]*sqrt(product)/2) for i in (0,3)]
    return 4/sqrt(y*y-x*x)


def terms(data, m, degree=1, reverse=False, width=5):
    """Lag correlations conditional on the other meter. No second loop is used."""
    start = m+1
    p = thermal.BANDS[degree-1]
    k = data['k'][p][0]
    a = data['alpha'][p][0]*k**2/3
    output = data['close'][:-1,p]
    template = data['opening'][1:,p]
    if reverse:
        output, template = template, output
    w = uniform_filter1d(template,width,axis=0,mode='reflect')[start:]
    if not len(w):
        return None
    driver = (data['j']-data['loop'])[:-1,p]
    B = np.array([driver[start-j:len(driver)-j].T@w for j in range(m)])
    E = a*np.array([w[j:].T@w[:max(0,len(w)-j)] for j in range(m)])
    return dict(n=w.size, projection=float(np.sum(w*output[start:])), norm=float(np.sum(w*w)),
                B=B, E=E)


def upper_bound(B,E,scalar):
    m = len(B)
    def size(mats):
        if scalar:
            return abs(np.trace(mats,axis1=-2,axis2=-1))
        return np.linalg.svd(mats,compute_uv=False).sum(-1)
    driver = float(size(B).sum())
    noise = float(m*np.trace(E[0])+2*np.arange(m-1,0,-1)@size(E[1:]))
    return driver, noise


def result(data, m, degree=1, reverse=False, width=5):
    reports = {key:terms(d,m,degree,reverse,width) for key,d in data.items()}
    active = {k:d for k,d in reports.items() if d is not None}
    if not active:
        raise ValueError('no late samples')
    def total(key):
        return sum(d[key] for d in active.values())
    signal = total('projection')
    meter = 3*total('norm')
    def bound(scalar,common):
        if common:
            top, noise = upper_bound(total('B'),total('E'),scalar)
        else:
            top, noise = np.sum([upper_bound(d['B'],d['E'],scalar) for d in active.values()],axis=0)
        def score(g):
            return (signal-g*top)/sqrt(meter+noise*g*g)
        z = float(score(1.))
        cut = norm.isf(TAIL)
        gain = brentq(lambda g:score(g)-cut,0.,1+abs(signal)/top) if score(0)>cut else 0.
        residual = max(0.,signal-top-cut*sqrt(meter+noise))
        return dict(max_source=float(top), source_variance=float(noise), z=z,
                    upper=float(norm.sf(z)) if z>0 else 1., minimum_gain=float(gain),
                    missing_rms=float(residual/sqrt(total('n')*total('norm'))))
    return dict(first_write=m+2, lags=m, n=total('n'), closing=signal, meter_variance=meter,
                panels={k:dict(n=d['n'],projection=d['projection'],norm=d['norm']) for k,d in active.items()},
                scalar=bound(True,True), mixing=bound(False,True),
                separate=bound(True,False), separate_mixing=bound(False,False))


def larger():
    keys = json.loads((HERE/'manifest.json').read_bytes())
    return {k:boundary.read(k,v) for k,v in keys.items() if k.startswith('L2')}


def report():
    data = larger()
    fit = calibration(data)
    k = next(iter(data.values()))['k']
    duration = span(k,fit['interval'][0])
    m = ceil(duration)
    nominal = span(k,spacing.REFERENCE)
    analyses = dict(primary=result(data,m), reverse=result(data,m,reverse=True),
                    nominal=result(data,ceil(nominal)),
                    shorter=result({k:v for k,v in data.items() if k!='L2-6093'},m),
                    quadrupole=result(data,m,degree=2), raw=result(data,m,width=1))
    return dict(calibration=fit, maximum_diameter=duration, nominal_diameter=nominal, analyses=analyses)


if __name__ == '__main__':
    data = report()
    (HERE/'memory_range.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    print(data['calibration'],data['maximum_diameter'],data['nominal_diameter'])
    for name,item in data['analyses'].items():
        print(name,item['n'],*(round(item[k]['z'],4)
              for k in ('scalar','mixing','separate','separate_mixing')))
    print(data['analyses']['primary']['scalar'])
