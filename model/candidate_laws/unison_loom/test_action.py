"""Deterministic field tests on a small chart. No repair simulation or record fitting."""
from itertools import product
import json

import numpy as np
import pytest

from ..chime import ports, sphere
from ..unison_dwell.read import receive
from . import reader
from .connection import Mesh
from .law import HERE

H = 1/3
Y = 1j*np.diag([1/3]*3+[-1/2]*2)


def adj(x):
    return x.conj().swapaxes(-2, -1)


def exp(x):
    a,b = np.linalg.eigh(-1j*x)
    return (b*np.exp(1j*a)[...,None,:]) @ adj(b)


def inner(x, y):
    return np.vdot(x, y).real/5


def sample(rng, count):
    # An arbitrary element of the traceless block algebra.
    x = rng.normal(size=(count,5,5)) + 1j*rng.normal(size=(count,5,5))
    x[:,:3,3:] = x[:,3:,:3] = 0
    x = (x-adj(x))/2
    return x - np.trace(x, axis1=1, axis2=2)[:,None,None]*np.eye(5)/5


@pytest.fixture(scope='module')
def chart():
    # Construct all rings from oriented triangles independently of Mesh.
    faces = sphere.sphere(1).tolist()
    info = dict(level=1, faces=faces, neighbors=sphere.adjacency(faces),
                ballots=list(range(len(faces))))
    info['partners'] = [sorted(v, reverse=True) for v in info['neighbors']]
    mesh = Mesh(info)
    seam = {}
    for i,face in enumerate(faces):
        for k,a in enumerate(face):
            seam[a,face[k-1]] = i
    pairs = sorted((a,b) for a,b in seam if a < b)
    ends = np.array([sorted((seam[a,b],seam[b,a])) for a,b in pairs])
    np.testing.assert_array_equal(mesh.ends, ends)
    ids = {tuple(row): s for s,row in enumerate(ends)}
    rings = []
    for corner in sorted({k for a,b in pairs for k in (a,b)}):
        nxt = {u:seam[b,a] for (a,b),u in seam.items() if a == corner}
        u = min(nxt)
        ring = []
        for _ in range(len(nxt)):
            v = nxt[u]
            ring.append((ids[min(u,v),max(u,v)], 1 if u < v else -1))
            u = v
        assert u == min(nxt) and len(ring) == len(set(ring)) in (5,6)
        rings.append(ring)
    rng = np.random.default_rng(247)
    u = exp(.3*sample(rng,len(ends)))
    e = .25*sample(rng,len(ends))
    f = rng.integers(-1,2,len(ends))
    return mesh, rings, ends, u, e, f


def potential(u, rings):
    total = 0.
    for ring in rings:
        v = np.eye(5)
        for k,d in ring:
            v = (u[k] if d > 0 else adj(u[k])) @ v
        total += (1-np.trace(v).real/5)*6/len(ring)
    return total


def kinetic(a,b):
    angles = np.angle(np.linalg.eigvals(adj(a) @ b))
    assert np.max(abs(angles)) < np.pi/2
    return np.sum(angles**2)/(10*H)


def beta(a):
    return np.angle(np.linalg.det(a[:,:3,:3]))/6


def gauss(u, e, ends):
    g = np.zeros((ends.max()+1,5,5), complex)
    for (i,j),v,w in zip(ends,u,e,strict=True):
        g[i] += w
        g[j] -= v @ w @ adj(v)
    return g


def test_balanced_probes_and_central_units():
    eye = np.eye(5)
    psi = np.stack([(eye[i]+s*eye[j])/np.sqrt(2)
                    for i,j,s in product(range(3), (3,4), (-1,1))])
    weight = np.diag([6,6,6,4,4])
    np.testing.assert_allclose(weight @ psi.T @ psi/len(psi), eye, atol=1e-14)
    np.testing.assert_allclose((1j*ports.H).mean(axis=0), Y, atol=1e-14)
    assert inner(Y,Y) == pytest.approx(1/6)
    assert all(inner(Y,1j*h) == pytest.approx(1/6) for h in ports.H)
    w = exp(.5*sample(np.random.default_rng(731),1))[0]
    delta = (w-eye) @ psi.T
    target = 1-np.trace(w).real/5
    assert np.vdot(delta,weight @ delta).real/(10*len(psi)) == pytest.approx(target)
    assert abs(np.vdot(delta,delta).real/(2*len(psi))-target) > 1e-4
    shifted = w*np.exp(2j*np.pi/5)
    np.testing.assert_allclose(abs(psi @ w @ psi.T), abs(psi @ shifted @ psi.T), atol=1e-14)
    assert abs(np.trace(shifted-w).real/5) > .1


def test_variation_and_equations_of_motion(chart):
    mesh,rings,ends,u,e,f = chart
    g = mesh.force(u)
    rng = np.random.default_rng(812)
    eps = 2e-5
    for x in (sample(rng,len(ends)), f[:,None,None]*Y):
        v = exp(eps*x)
        slope = (potential(u @ v,rings)-potential(u @ adj(v),rings))/(2*eps)
        assert slope == pytest.approx(inner(g,x), abs=1.e-7)
    v,p = mesh.step(u.copy(), e.copy(), f)
    np.testing.assert_allclose(p,e + f[:,None,None]*Y - H*g,atol=1e-12,rtol=0)
    np.testing.assert_allclose(v,u @ exp(H*p),atol=1e-12,rtol=0)
    previous = u @ exp(-H*e)

    def action(offset, gain):
        middle = u @ offset
        return (kinetic(previous,middle)+kinetic(middle,v) -
                H*potential(middle,rings)+gain*(f @ beta(offset)))

    # A local variation of the central determinant. Wrong source sign must fail.
    x = f[:,None,None]*Y
    w = exp(eps*x)
    for gain in (1,-1):
        derivative = (action(w,gain)-action(adj(w),gain))/(2*eps)
        assert derivative == pytest.approx((gain-1)*inner(x,x), abs=1e-7)


def test_temporal_variation_enforces_charge_after_transfer(chart):
    mesh,_,ends,u,e,f = chart
    v,_ = mesh.step(u.copy(),np.zeros_like(e),f)
    i,j = ends.T
    q = np.bincount(i, weights=f, minlength=j.max()+1)-np.bincount(j, weights=f)

    def action(t, coefficient):
        return kinetic(t[j] @ u, v @ t[i]) - coefficient*(q @ beta(t))

    eps = 2e-5
    for x in (q[:,None,None]*Y, sample(np.random.default_rng(257), len(q))):
        t = exp(eps*x)
        for coefficient in (1,0):
            slope = (action(t,coefficient)-action(adj(t),coefficient))/(2*eps)
            target = (1-coefficient)*inner(q[:,None,None]*Y,x)
            assert slope == pytest.approx(target,abs=1e-7)


def test_independent_home_frames_and_gauss(chart):
    mesh,_,ends,u,e,f = chart
    v,p = mesh.step(u.copy(),e.copy(),f)
    low, high = ends.T
    frame = exp(sample(np.random.default_rng(415),high.max()+1))
    left, right = frame[low], frame[high]
    rotated, momentum = mesh.step(right @ u @ adj(left), left @ e @ adj(left), f)
    np.testing.assert_allclose(rotated, right @ v @ adj(left), atol=1e-11,rtol=0)
    np.testing.assert_allclose(momentum, left @ p @ adj(left), atol=1e-11,rtol=0)
    gain = np.bincount(low,weights=f,minlength=len(frame))-np.bincount(high,weights=f)
    diff = gauss(v,p,ends) - gauss(u,e,ends)
    np.testing.assert_allclose(diff,gain[:,None,None]*Y,atol=1e-11,rtol=0)
    assert np.max(abs(gain)) > 0


def test_nonlinear_work_and_trapezoid_error(chart):
    mesh,rings,_,u,e,f = chart
    v,p = mesh.step(u.copy(),e.copy(),f)
    g,b = mesh.force(u), mesh.force(v)
    def energy(w,r,k):
        raw = inner(r,r)/2+potential(w,rings)
        result = raw-H*inner(r,k)/2
        assert abs(result-raw) <= np.sqrt(3)*H*raw
        return result
    work = inner((e+p)/2, f[:,None,None]*Y)
    delta = energy(v,p,b)-energy(u,e,g)
    remainder = potential(v,rings)-potential(u,rings)-H*inner(p,g+b)/2
    assert delta-work == pytest.approx(remainder,abs=1e-11)
    speed = np.linalg.norm(p,ord=2,axis=(1,2))
    bound = H**3/12*sum(6/len(r)*sum(speed[i] for i,_ in r)**3 for r in rings)
    assert 1e-8 < abs(remainder) <= bound


def test_all_twelve_linearized_directions(chart):
    mesh,rings,ends,*_ = chart
    c = np.zeros((len(ends),len(rings)))
    for j,r in enumerate(rings):
        for i,sign in r:
            c[i,j] = sign
    a = np.array([len(r)/6 for r in rings])
    k = (c/a) @ c.T
    assert np.linalg.eigvalsh(k)[-1] <= 9+1e-12
    coeff = np.random.default_rng(150).normal(size=(len(ends),12))
    assert np.linalg.matrix_rank(k @ coeff) == 12
    x = np.einsum('ij,jkl->ikl',coeff,1j*ports.H)
    eps = 2e-6
    v = exp(eps*x)
    linear = (mesh.force(v)-mesh.force(adj(v)))/(2*eps)
    expected = np.einsum('ij,jkl->ikl',k,x)
    np.testing.assert_allclose(linear,expected,rtol=0,atol=2.e-8)


def test_log_domain_on_delivered_paths():
    """Compare two replays, including their sensitivity beyond the forecast cap."""
    total = 0
    for key, rec in json.loads((HERE/'manifest.json').read_text()).items():
        info,tape,_,receipts = receive(HERE/'records'/key)
        assert receipts == rec['receipts']
        m = reader.layout(info)
        mesh = Mesh(info)
        t = info['passes']
        words = sphere._codes(info).reshape(m.n,t,3)
        lower = words[m.pair[:,0],:,m.slot[:,0]].T.astype(int)
        gain = lower//3 % 3 - lower//27
        z = np.sqrt(1/3)*(tape['lo'][0]-tape['hi'][0])/2
        c = np.expm1(1j*z)[:,None,None]
        u = np.eye(5)+c*ports.P[m.port]+c.conj()*ports.Q[m.port]
        v = reader.pulses(ports.H[m.port],z)
        e,p = np.zeros_like(u),np.zeros_like(v)
        angles, gaps = [], []
        for f in gain:
            u,e = mesh.step(u,e,f)
            p += f[:,None,None]*Y-H*reader.loops_and_gradient(m,v)[1]
            v = v @ reader.drift(p)
            angles.append([np.max(abs(np.linalg.eigvalsh(-1j*H*a))) for a in (e,p)])
            gaps.append(np.max(abs(u-v)))
            total += len(u)
        print(key, 'max absolute angles',np.max(angles,axis=0),
              'max entry error through 24',max(gaps[:24]),'last',gaps[-1])
        assert np.max(angles) < np.pi
        assert max(gaps[:24]) < 1e-7
    assert total == 180720
