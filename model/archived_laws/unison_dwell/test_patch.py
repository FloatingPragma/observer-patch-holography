from math import sqrt
from pathlib import Path

import numpy as np

from ..chime import sphere
from ..unison.round_screen import geometry, law
from . import patch, read

HERE = Path(__file__).parent


def test_protection_choices_cover_every_outside_load():
    for a,b in [(0,1),(2,1),(1,0),(1,1),(1,2)]:
        for swap in [False,True]:
            old = [a,b] if not swap else [b,a]
            ok = 0
            for bit in (0,1):
                v = np.array(old,dtype=np.uint8)
                sphere._pass(v,[np.array([[0,0,1,0,0]]).T],np.array([bit]))
                ok += int(v.tolist()==old)
            assert ok>=1
    assert patch.no_prefix_bound(4,2)==1.
    assert patch.no_prefix_bound(2**80,10)<1.e-20


def test_symbol_noise_and_thermal_input():
    h = law.H
    for k in [0., .0001, 1., 12/patch.ELL**2]:
        theta = 2*np.arcsin(h*sqrt(k)/2)
        # Three columns denote the initial x and p and a unit displacement
        # after the preceding drift.
        x = np.array([1.,0.,1.])
        p = np.array([0.,1.,-h*k/2])
        for j in range(30):
            p -= h*k*x/2
            assert abs(p[0]+sqrt(k)*np.sin((j+.5)*theta))<1.e-12
            assert abs(p[1]-np.cos((j+.5)*theta)/np.cos(theta/2))<1.e-12
            assert abs(p[2])<=sqrt(k)/np.cos(theta/2)+1.e-12
            x += h*p
            p -= h*k*x/2


def test_centroid_weights_and_cell_measure():
    errors = []
    for level in (2,3,4):
        faces = sphere.sphere(level)
        c = geometry.chart(faces)
        _,margin,coords,i = patch.lattice(faces)
        assert margin[i]==2**level//3
        slots = (c.edges==i).any(axis=1)
        errors.append(max(abs(c.area[i]-patch.ELL**2),np.max(abs(c.weight[slots]-1))))
        u = coords[c.edges[slots]]-coords[i]
        assert np.allclose(np.linalg.norm(u.sum(axis=1),axis=1),patch.ELL)
    assert errors[-1]<errors[1]<errors[0]
    X,Y = np.mgrid[-120:121,-120:121]
    r = 40.
    r2 = ((X+Y/2)**2+3*Y**2/4)*patch.ELL**2/r**2
    # The Gaussian integral checks the area factor; the theorem uses compact tests.
    assert abs((patch.CELL/r**2)*np.exp(-r2).sum()-np.pi)<.0004


def test_observed_cone_and_missing_comparisons():
    folder = HERE/'repeat'/'L2-4403'
    def test(x,y):
        return np.where(x*x+y*y<.25,np.exp(-1/np.maximum(1.e-9,1-4*(x*x+y*y))),0.)
    data = patch.sample(folder,1,[(0.,test)],support_radius=.5)
    assert data['available']
    i = data['centres'][0]
    log,tape,_,receipts = read.receive(folder)
    assert receipts==data['receipts']
    from ..unison.round_screen import receive
    J = receive.loads(log,{k:v for k,v in tape.items() if k!='lab'})[0]
    edges = geometry.chart(log['faces']).edges
    F = (J[edges[:,0]==i].sum()-J[edges[:,1]==i].sum())/patch.ELL
    check = sqrt(patch.CELL)/np.e*(tape['rate'][0,i,1]-F)
    assert abs(check-data['observations'][0][0])<1.e-12
    assert patch.sample(folder,1,[(1.,test)],support_radius=.5)['reason']=='edge of parent'
    assert patch.sample(folder,1,[(300.,test)],support_radius=.5)['reason']=='stop'
