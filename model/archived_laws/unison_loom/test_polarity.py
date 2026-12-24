"""Independent replay of the observed menus and tests of the inferred geometry."""
from collections import Counter
from itertools import product
import json

import numpy as np
from flint import arb, ctx

from . import polarity as p, polarity_region as region, polarity_forecast as fc
from . import polarity_hidden as hidden, polarity_support as support
from .law import HERE


def data(name):
    return json.loads((HERE/f'polarity_{name}.json').read_bytes())


def test_count_from_full_pass():
    R = region.Region('L2-7093')
    d,m = R.d,R.d.mesh
    c = d.C[:,R.faces[0]]
    # Trace influence forwards from every sign. Enumerate even the signs
    # that will turn out to be irrelevant because of parity.
    seen = R.near[0,m.pair].any(1)
    active = np.zeros((m.n,len(c)),bool)
    use = np.zeros(len(c),bool)
    for stage in m.visits:
        for e in stage:
            i,j = m.pair[e]
            parents = active[i]|active[j]
            parents[e] = True
            if seen[e] or c[e].any():
                use |= parents
            active[i] = active[j] = parents
    unknown = use&~seen
    assert unknown.sum()==11
    words = np.tile(d.offers[1],(2**11,1))
    words[:,unknown] = np.array(list(product([0,1],repeat=11)))
    stock,gains = p.phase_choice.allocate(m,d.stock[1],words)
    # Reconstruct the starting load pairs of every comparison on every pass.
    work = np.tile(d.stock[1],(len(words),1))
    ok = np.ones(len(words),bool)
    for stage in m.visits:
        for e in stage:
            i,j = m.pair[e]
            if seen[e]:
                ok &= (work[:,[i,j]]==R.before[e]).all(1)
            work[:,i] += gains[:,e]
            work[:,j] -= gains[:,e]
    np.testing.assert_array_equal(work,stock)
    assert ok.sum()==1024 and all(hidden.flags(s)==3 for s in stock[ok])
    k,edges,law = R.count(0)
    assert k==11 and Counter(map(tuple,gains[ok][:,edges]))==law
    # Alter every omitted sign and contact. Keep the delivered outcome
    # attached solely for the separate final membership check.
    d.offers[1,~seen] ^= True
    R.before[~seen] = -1
    assert R.count(0)==(k,edges,law)


def test_odd_without_taken_branch():
    R = region.Region('L1-9092')
    d = R.d
    pair = next(p.survey(d,end=3))
    base = fc.prior(d)
    for q,f in enumerate(pair.corner):
        ring = d.C[:,f]!=0
        words = np.tile(d.offers[1],(2,1))
        words[:,ring] ^= words[0,np.flatnonzero(ring)[0]]
        words[1,ring] ^= True
        _,J = p.phase_choice.allocate(d.mesh,d.stock[1],words)
        n = J@d.C[:,f]
        assert pair.n[q]==n[1]-n[0]
        # Predict both conditional readings from a fully zeroed second turn.
        b = complex(*base[f])*np.exp(-1j*n/6)
        v = np.mean(b)
        assert abs(v)>1.e-12
        phase = v.conjugate()/abs(v)*np.sign(pair.height[q])
        np.testing.assert_allclose([pair.even[q],pair.odd[q]],
                [(d.doublet[2,f]*phase).real,-(d.doublet[2,f]*phase).imag],atol=1.e-10)
        np.testing.assert_allclose(-(b*phase).imag,
                np.array([-1,1])*2*pair.height[q]*np.sin(pair.n[q]/12),atol=1.e-10)


def quadrature(law):
    # Integrate first and second derivatives of the square-root likelihood
    # in the original observation coordinates. Products have degree at most 4.
    nodes = np.array(list(product([-1,0,1],repeat=6)))
    weight = np.where(nodes,1/6,2/3).prod(1)
    y = np.sqrt(3)*nodes.reshape(-1,3,2)
    n = np.array(list(law))/6
    pi = np.array(list(law.values()))/sum(law.values())
    b = np.einsum('xic,nic->xni',y,np.stack((np.cos(n),np.sin(n)),axis=2))
    tangent = np.einsum('xni,n->xi',b,pi)
    second = np.einsum('xni,xnj,n->xij',b,b,pi)-np.eye(3)
    second -= .5*tangent[:,:,None]*tangent[:,None,:]
    np.testing.assert_allclose(tangent.T@(weight[:,None]*second.reshape(len(y),9)),0,atol=1.e-14)
    g = weight@(tangent**2)
    return sum(weight@(second[:,i,i]*second[:,j,j]-second[:,i,j]**2)/(g[i]*g[j])
               for i,j in [(0,1),(1,2),(0,2)])


def test_curvature_independent_calculation():
    for k,v in data('region').items():
        for row in v['examples']:
            law = {tuple(t[:3]):t[-1] for t in row['table']}
            assert abs(quadrature(law)-row['geometry']['value'])<3.e-14
    for a in range(5):
        law = {(1,0,0):a,(0,1,0):4-a}
        t = np.tan(1/12)
        m = a/2-1
        value = -(1-m*m)*t**4/(1+m*m*t*t)**2
        assert abs(quadrature(law)-value)<1.e-14
        assert abs(region.geometry(law)['value']-value)<1.e-16


def test_access_support_and_sign():
    key = 'L1-9092'
    demo = hidden.example(key,53,1,31)
    assert demo==data('hidden')['two'][0]
    assert demo['n']==[-1,-1,0] and demo['first_import']==5
    assert demo['earliest_affected_import']==4 and demo['flags']==[3,3]
    cert = support.certify(key)
    assert cert['ratio_bound']<1 and cert['corners']==demo['reports']
    d = support.local(key)
    # Check the independent interval implementation against standard replay
    # at the original three settings, away from the constructed root.
    cols = cert['columns']
    source,_ = p.product_replay.record(key,3)
    base = p.product_replay.predict(source,0.,other=True)[2][2,d.local,2:]
    with ctx.workprec(160):
        J = support.evaluate(d,[arb(float(v)) for v in source.first[cols[:3]]],0,cols)
        a = [float(row[0].mid()) for row in J]
    np.testing.assert_allclose(2*np.array(a[:3])*np.exp(-1j*np.array(a[3:])),
                               base[:,0]+1j*base[:,1],atol=1.e-12)
    assert region.Region(key).row(31)['sign']==1


def test_same_sphere_controls():
    R = region.Region('L2-6093')
    for h,sign in [(0,0),(4,1),(67,-1)]:
        row = R.row(h,True)
        assert row['energy']!='0' and row['sign']==sign
        assert row in data('region')[R.d.key]['examples']
    rows = [r for v in data('region').values() for r in v['entries']]
    assert Counter(r[-1] for r in rows)=={-1:56,0:1020,1:88}
    assert sum(r[-1]==0 and r[-2]!='0' for r in rows)==915
    s = data('scores')['L2-ring']['all']
    assert s['odd']['nats']>100 and abs(s['before']['gain'])<.1
    assert s['gate_nats']<0 and s['no_circulation']==235
    v = data('forecast')['L2']
    assert abs(v['electric']-v['realized'])<np.sqrt(v['variance'])
    assert v['homes']==1035 and abs(v['loop'])<.004


def test_resolving_power():
    from .polarity_resolution import bound
    # Balanced, shared two-point variable on two coordinates. On each
    # channel the centered means are opposites with squared length 3*r.
    for ell in [1,3,5]:
        law = {(-ell,-ell,0):1,(ell,ell,0):1}
        r = 4*np.sin(ell/6)**2/3
        direct = np.exp(r)*np.sinh(r)**2
        np.testing.assert_allclose(float(bound(law).mid()),direct,rtol=1.e-13)
    assert bound({(a,b,1):1 for a,b in product([-1,1],repeat=2)})==0
    limits = data('resolution')
    items = [(arb(x),k,h) for k,rows in limits.items() if k!='sum' for h,x in rows]
    assert len(items)==144
    assert max(items,key=lambda r:float(r[0].mid()))[1:]==('L2-8093',171)
    assert all(v<arb('0.00005603') for v,_,_ in items)
    R = region.Region('L2-8093')
    law = {tuple(n):w for *n,w in R.row(171,True)['table']}
    assert arb('0.00005602')<bound(law)<arb('0.00005603')


def test_two_full_passes_one_home():
    from .polarity_null import contrasts
    R = region.Region('L2-6093')
    d,h = R.d,4
    m = d.mesh
    edges,_,spread,pair = contrasts(R,h)
    assert spread>0 and pair==data('null')[d.key]['examples'][0]
    flips = [85,89,235,418,433,434]
    exposed = R.near[h,m.pair].any(1)
    assert not exposed[flips].any()
    words = d.offers[1].copy()
    words[flips] ^= True
    stock,gains = p.phase_choice.allocate(m,d.stock[1],words[None])
    assert hidden.flags(stock)==3
    j = gains[0]
    work = d.stock[1].copy()
    for ids in m.visits:
        for e in ids:
            i,k = m.pair[e]
            if exposed[e]:
                np.testing.assert_array_equal(work[[i,k]],R.before[e])
                assert j[e]==d.gains[1,e]
            work[i] += j[e]
            work[k] -= j[e]
    np.testing.assert_array_equal(work,stock[0])
    np.testing.assert_array_equal(j[edges],pair['alternative'])
    assert sum(j[edges]**2)-sum(d.gains[1,edges]**2)==2
    A,_ = p.product_replay.record(d.key,3)
    _,close,b = p.product_replay.predict(A,0.)
    A.gain = A.gain.copy()
    A.gain[1] = j
    _,other,q = p.product_replay.predict(A,0.,other=True)
    np.testing.assert_allclose((other-close)[1],j-d.gains[1],atol=2.e-12)
    np.testing.assert_allclose(q[2,R.faces[h]],b[2,R.faces[h]],atol=2.e-12)
    assert np.max(abs(q[2]-b[2]))>.05
