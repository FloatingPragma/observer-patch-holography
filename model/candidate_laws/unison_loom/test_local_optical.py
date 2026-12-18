"""Check the envelope, available measurements and detector power independently."""
import json
import numpy as np
import pytest
from scipy.sparse.csgraph import shortest_path
from scipy.stats import norm

from . import local_optical as op, local_rate_inbox as inbox, local_rate as lr


def document():
    return json.loads((op.HERE/'local_optical.json').read_bytes())


def test_preparation_and_opposite_paths():
    result = document()
    for key,init in result['initial'].items():
        info,_,_,j,o,c,_,B = op.packet(key)
        C = np.sign(B)
        m,U,_,_ = lr.experiment(key,1)
        W,G = lr.cn.Mesh(info).evaluate(U)
        row = lr.cn.channels(W)
        z = (2*row[:,1]-3*row[:,3])/5
        np.testing.assert_allclose(init['signed'],z,rtol=0.,atol=3.e-15)
        np.testing.assert_allclose(B@z,lr.cn.central(G),rtol=0.,atol=4.e-15)
        if key=='L2-9093':
            np.testing.assert_array_equal(init['signed'],op.first_force(key))
        s = op.orientation(C)
        A = np.abs(C.T@C)
        np.fill_diagonal(A,0.)
        dist = shortest_path(A,directed=False,unweighted=True)
        opposite = (np.outer(z*s,z*s)<0)
        np.testing.assert_array_equal(init['length'],np.where(opposite,dist,np.inf).min(1))
        paths,targets = op.routes(C,z)
        assert targets==init['opposite']
        # Give every opening an independent positive multiplier.
        k = np.geomspace(1.e-2,10.,m.corners)
        x = k*abs(z)*np.max(abs(B),axis=0)
        np.testing.assert_allclose(paths@B@(k*z),x+x[targets],atol=1.e-14)
        with pytest.raises(ValueError,match='opposite'):
            op.routes(C,s)
        assert min(init['upper'])>1/3


def test_home_zero_independent_payload_and_cumulative_contrast():
    doc = document()
    for key,init in doc['initial'].items():
        if not key.startswith('L2'):
            continue
        info,raw,D = inbox.inputs(key)
        m = lr.reader.layout(info)
        slots = inbox.memory.chart(info)[2]
        # At home 0 retain only its own contacts and the first report
        # from every other origin. Earlier copies supply all first seams.
        masked = raw.copy()
        masked[1:,1:,:] = 255
        words = np.ascontiguousarray(masked[:,:,3:-2]).view('<f8')
        a,b = m.pair.T
        near = (D[0,b]<D[0,a]).astype(int)
        home = m.pair[np.arange(len(a)),near]
        e = np.arange(len(a))
        idx = (slots[home]==e[:,None]).argmax(1)
        pulse = (words[0,home,idx]-words[0,home,idx+3])/np.sqrt(12)
        U = lr.reader.pulses(lr.pr.ports.H[m.port],pulse)
        y = lr.reader.loops_and_gradient(m,U)[0]
        z = (2*y[:,1]-3*y[:,3])/5
        np.testing.assert_allclose(z,init['signed'],atol=4.e-15)
        C = inbox.balance.loops(info,inbox.balance.design(info)[0])
        B = 6*C/np.abs(C).sum(0)
        codes = masked[0,home,m.slot[e,near]].astype(int)
        j = (1-2*near)*(codes//3%3-codes//27)
        upper,check = op.calibrate(B,z,j,words[0,home,idx+18],doc['corners'])
        np.testing.assert_allclose(upper,init['upper'],rtol=2.e-11)
        # Direct matrix form using only home 0's own three later contacts.
        seams = slots[0]
        k = len(raw)-1
        t = k//2
        assert D[0,home].max()+1 <= k-t+1
        code = masked[:-1,0,:3].astype(int)
        order = np.array([int(m.slot[i,0]) for i in seams])
        assert np.all(a[seams]==0)
        contacts = (code//3%3-code//27)[:,order]
        L = np.tri(k)[-t:]
        P = np.eye(t)-np.ones((t,t))/t
        w = P@(words[-t-1:-1,0,18:21]-L@contacts)
        target = words[-t:,0,:6].reshape(t,2,3).mean(1)-L@contacts
        normw = np.sqrt(3)*np.linalg.norm(w)
        measured = (w*target).sum()/normw
        # Only within-window increments after the first entry matter.
        weights = abs((L.T@w)[-t+1:]@B[seams])
        def bound(g):
            q = np.exp(-np.arange(k-t+1,k)*g)
            return (12/5)*q@weights@upper/normw
        row = doc['records']['home0_2'][key]
        np.testing.assert_allclose(measured,row['z'],rtol=1.e-12)
        np.testing.assert_allclose(bound(doc['gamma']),row['modular'],atol=0.,rtol=2.e-11)
        np.testing.assert_allclose(bound(0.),row['steady'],rtol=2.e-11)
        assert row['readings']==3*t


def test_full_panel_and_signal_controls():
    doc = document()
    assert doc['corners']==sum(len(v['upper']) for v in doc['initial'].values())==816
    assert norm.sf(doc['initial_z'])*816 < .0100000001
    assert norm.sf(doc['cut'])*90 < .0400000001
    panel = doc['records']['all_2']
    assert panel['L2']['readings']==85440
    assert 27.52<panel['L2']['z']<27.54
    assert all(v['z']-v['modular']>9.6 for k,v in panel.items() if k.startswith('L2-'))
    for grp in doc['records'].values():
        for v in grp.values():
            if 'z' in v:
                assert v['z']-v['slow']<doc['cut'] and v['z']-v['steady']<doc['cut']
                assert v['reverse']<doc['cut']
    assert .0467<doc['records']['better_4']['L2-6093']['limit']<.0468
    # Noiseless matched reporters, constant post-transfer residual.
    data = list(op.packet('L2-6093'))
    cap = np.array(doc['initial']['L2-6093']['upper'])
    row = op.measure(data,cap,'all',2)
    score,var,tail,*_ = row
    g = panel['L2-6093']['limit']
    for shift,sign in [(0.,1.),(-1.e-6,-1.)]:
        bound = sum(x*np.exp(-i*(g+shift)) for i,x in enumerate(tail))
        assert sign*((score-bound)/np.sqrt(var)-doc['cut'])>0
    current = data[3].cumsum(0)
    data[5] = current+1.
    data[4] = np.vstack([np.zeros_like(current[:1]),current[:-1]+1.])
    assert op.measure(data,cap,'all',2)[:2]==(0.,0.)
