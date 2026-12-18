"""Check independent channel, calibration, missing row and noise predictions."""
import json
import numpy as np
from flint import arb,ctx

from . import local_rate as lr, local_rate_trial as trial, local_rate_fit as fit
from . import local_rate_hold as hold, local_rate_twin as twin
from . import local_rate_rank as proof, local_rate_trace as trace
from .impulse_order import orientation
from .phase_records import read


def doc(s):
    return json.loads((lr.HERE/f'local_rate_{s}.json').read_bytes())


def test_arbitrary_seam_and_face_derivative():
    for key in ['L1-9092','L2-7093']:
        src,_ = lr.pr.record(key,4)
        mesh = lr.cn.Mesh(src.info)
        m,U,E,j = lr.experiment(key,3)
        J,K = lr.jacobian(m,U,E,j)
        F = m.corners
        rng = np.random.default_rng(606)
        w = rng.normal(size=K.shape[1])
        def probe(s):
            b,d = 1+s*w[:F],1+s*w[F:]
            V,Q,z = trial.separate(mesh,U,E,j,b,d)
            return np.r_[lr.cn.central(Q),lr.cn.channels(mesh.loops(V)).ravel()]
        dy = (probe(1.e-5)-probe(-1.e-5))/2.e-5
        np.testing.assert_allclose(np.r_[J@w,K@w],dy,atol=5.e-9,rtol=0)
        # The one missing derivative is a weighted sum of phase increments.
        b = probe(0)[len(E):].reshape(F,4)
        u = b[:,2]+1j*b[:,3]
        r = K.reshape(F,4,-1)
        # A small doublet makes taking its argument ill-conditioned.
        # Check every entry via the determinant without dividing by it.
        C = read(key).C.astype(int)
        d = J.copy()
        d[:,F:] = np.diag(probe(0)[:len(E)])
        phase = -C.T@d/6
        np.testing.assert_allclose(((r[:,2]+1j*r[:,3])*u.conj()[:,None]).imag,
                                   abs(u[:,None])**2*phase,atol=1.e-13,rtol=0)
        np.testing.assert_allclose(orientation(C)@phase,0,atol=1.e-13)
        assert np.linalg.matrix_rank(K)==len(E)+F
        assert np.linalg.matrix_rank(r[:,2:].reshape(2*F,-1),tol=1.e-10)==2*F-1


def test_arb_minor_and_phase_anchor():
    key = 'L1-6092'
    with ctx.workprec(proof.BITS):
        m,U,E,gains = proof.initial(key)
        V,Q,d = proof.turn(m,U,E,gains[0])
        K = proof.matrix(m,V,d)
        J,M = lr.jacobian(*lr.experiment(key,1))
        mid = [[float(z.mid()) for z in row] for row in K.tolist()]
        np.testing.assert_allclose(mid,M,rtol=0,atol=5.e-13)
        row = doc('rank')[key][0]
        repro = proof.minor(K,row['omitted'])
        assert arb(repro['determinant']).overlaps(arb(row['determinant']))
        a = trace.certify(m,V,d)
        for k in ['period','triplet','anchored']:
            assert arb(a[k]).overlaps(arb(doc('trace')[key][0][k]))


def test_all_witnesses_and_control_laws():
    for key,rows in doc('rank').items():
        records = doc('checks')['histories'][key]
        ints = doc('trace')[key]
        assert len(records)==len(rows)==len(ints)==3
        for a,b,c in zip(rows,records,ints,strict=True):
            assert len(set(a['omitted']))==6 and abs(arb(a['determinant']))>0
            assert b['weights']['columns']==a['columns'] and b['weights']['df']==6
            assert b['doublet']+1==b['triplet']==b['clock']['columns']
            assert 2*(1+b['electric'])==b['triplet']
            assert c['seam']==1 and all(abs(arb(c[x]))>0 for x in ['triplet','anchored','period'])
        d = doc('twin')['twin'][key]
        assert abs(float(arb(ints[-1]['period']).mid())-d['slope'])<1.e-7
        assert abs(d['corner0'])>1.e-7 and d['doublet']<1.e-10 and d['triplet']>1.e-6
    witness = twin.twin('L2-6093')
    assert witness['doublet']<1.e-10 and witness['triplet']>1.e-4
    assert witness['corner0']>.0004


def test_five_calibration_derivatives():
    src,data,field,s = trial.prepare('L1-6092')
    deriv = fit.derivatives(src,field)
    # The zeroth slice reproduces the conditional means, not the readings.
    for a,b in zip(deriv,lr.pr.predict(src,0.,other=True),strict=True):
        np.testing.assert_allclose(a[0],b,atol=1.e-9)
    for i in range(5):
        v = np.eye(5)[i]*1.e-6
        up = fit.nonlinear(src,field,v,True)
        down = fit.nonlinear(src,field,-v,True)
        for a,b,c in zip(up,down,deriv,strict=True):
            np.testing.assert_allclose(((a-b)/2.e-6)[:8],c[i+1,:8],atol=1.e-7,rtol=1.e-6)
    np.testing.assert_allclose(deriv[2][1:5,:3],0.,atol=1.e-14)
    np.testing.assert_allclose(deriv[1][1:5,:2],0.,atol=1.e-14)


def test_score_normalization_and_projection():
    checks = doc('checks')
    assert checks['both']['weights']['df']==144
    scores = doc('trial')['scores']
    assert len(scores)==29
    for k,v in scores.items():
        assert max(v['check'].values())<1.e-5
        if k=='reference':
            continue
        s = v['L2']['all']
        assert abs(s['distance']-s['baseline']-s['z'])<1.e-10
        assert abs(s['nats']-s['distance']*(s['z']-s['baseline'])/2)<1.e-9
        assert (s['z']>3.1)==(k!='round 24')
    rng = np.random.default_rng(123)
    X = rng.normal(size=(60,5))
    w = np.arange(5)+1.
    val = hold.projected(X,X@w)
    assert abs(val['estimate']-1)<1.e-12
    assert abs(val['se']**2-np.linalg.inv(X.T@X)[0,0])<1.e-12
    # The independent estimate with separate nuisance coefficients agrees
    # with inverse-variance combination of the four projected estimates.
    obs = [u['measured']['all'] for u in doc('hold').values()]
    weights = [1/v['se']**2 for v in obs]
    z = doc('fit')['individual']
    mean = np.average([v['estimate'] for v in obs],weights=weights)
    np.testing.assert_allclose([mean,1/np.sqrt(sum(weights))],
                               [z['estimate'][0],z['se'][0]],rtol=1.e-7)


def test_receipt_cut_and_unseen_openings():
    from . import local_rate_inbox as li
    key = 'L2-9093'
    info,raw,D = li.inputs(key)
    m = lr.reader.layout(info)
    slots = li.memory.chart(info)[2]
    delay,frontier,seats,loop = li.panel(info,D)
    assert loop==0 and len(set(seats))==180 and np.all(delay[seats]==20)
    # All openings inside the selected frontier are first imported one
    # receiver step after issue, regardless of the actual payload.
    for h in range(m.n):
        distance = D[h,m.pair].min(1)
        assert np.all(distance<=delay[h])
        assert np.array_equal(distance==delay[h],frontier[h])
    h = int(seats[0])
    t = 9
    issue = t-1+delay[h]
    assert min(D[h,m.pair[0]])+t==issue+1
    unknown = np.arange(1,len(raw)+1)[:,None]+D[h]>issue
    altered = raw.copy()
    altered[unknown] = np.random.default_rng(12).integers(256,size=raw[unknown].shape,dtype=np.uint8)
    assert np.all(unknown[t-1,m.pair[0]])
    s,o,c = li.extract(info,altered,D[h],issue,m,slots)
    src,obs,ref,_ = trial.prepare(key)
    assert len(s.gain)==t-1
    np.testing.assert_array_equal(s.first,src.first)
    np.testing.assert_array_equal(s.gain,src.gain[:t-1])
    field = li.load_source(m,s,o,c)
    for x,y in zip(field,ref,strict=True):
        np.testing.assert_allclose(x,y,atol=1.e-13,rtol=0)
    pred = li.forecast(s,field)['ordinary']
    np.testing.assert_allclose(pred[-1],lr.pr.predict(src,0.,other=True)[0][t-1],atol=1.e-11,rtol=0)
    opening,close = li.delivered(raw,m,slots)
    np.testing.assert_array_equal(opening,obs[0])
    np.testing.assert_array_equal(close,obs[1])


def test_incoming_scores():
    result = doc('inbox')
    total = result['L2']
    parts = [d for k,d in result.items() if k!='L2']
    assert sum(d['scores']['n'] for d in parts)==total['n']==83520
    assert sum(d['latest_issue']+1-24 for d in parts)*480==total['n']
    assert all(len(d['listeners'])==320 and not d['loops'] for d in parts)
    assert all(row[1]<row[2] for d in parts for row in d['listeners'].values())
    assert abs(total['rmse']-np.sqrt(3))<.001
    assert total['copy']['rmse']>2.4 and total['no_transfer']['rmse']>1.89
    assert min(total[k]['z'] for k in ['0.001','-0.001'])>4.8
