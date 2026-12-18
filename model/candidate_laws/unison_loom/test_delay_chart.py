"""Check bearing recovery, order certificates, scores and clock alternatives."""
from copy import deepcopy
import json

import numpy as np

from . import delay_readings as dr, delay_chart as dc, delay_rank as rank
from . import delay_order as order, delay_clock as clock, delay_future as future


def saved(name):
    return json.loads((dr.HERE/f'delay_{name}.json').read_bytes())


def test_delays_and_omissions():
    data = saved('readings')
    cert = saved('rank')
    y = dc.table(data,'loops')[0]
    assert np.count_nonzero(y==45)==29
    for block in (y[:24],y[24:]):
        u,v,_ = rank.recover(block[::-1])
        np.testing.assert_allclose(dc.geometry(),rank.frame(u,v),atol=1.e-10)
    for meter in ['loops','electric']:
        for stop in ['observed','odds','template']:
            y = dc.table(data,meter,stop)[0]
            r = cert[f'{meter}_{stop}']['pool']
            for rows,d,kind in [(True,2,'plane'),(False,3,'fixed_time')]:
                z = dc.centre(y) if rows else y-y.mean(axis=0)
                values = np.linalg.svd(z,compute_uv=False)
                limit = np.linalg.norm(values[d:])/np.sqrt(y.size)
                assert 0<=limit-r[kind]['rms_lower']<1.e-5
                assert rank.floor(y,d,rows)['upper']==r[kind]['upper'] or abs(
                    rank.floor(y,d,rows)['rms_lower']-limit)<1.e-5
            a = dc.design(dc.geometry())
            p = np.empty_like(y)
            for j in range(12):
                q = np.arange(12)!=j
                # Refit every time. No diagonal leverage formula.
                p[:,j] = a[j]@np.linalg.lstsq(a[q],y[:,q].T,rcond=None)[0]
            assert abs(dc.rms(p-y)-r['chart']['leave_one_upper'])<1.e-9
            assert abs(dc.rms(p-y)/1.5-rank.upper(y,u,v)['rms_upper'])<1.e-9
            assert r['chart']['rms_upper']<r['plane']['rms_lower']
    # A row-constant table and the extracted detector noise do not recover the graph.
    assert cert['loops_noise']['recovered'] is None
    assert cert['loops_template']['recovered'] is not None
    assert cert['loops_observed']['matched']==48
    assert cert['loops_observed']['pool']['chart']['rms_upper']<3.5
    assert cert['loops_observed']['pool']['fixed_time']['rms_lower']>3.63
    assert all(cert['loops_observed'][str(i)]['plane']['rms_lower']>4.8
               for i in range(4))


def verify_patterns(q,y,all_signs=False):
    if q['gap']==0:
        return
    cols = q['detectors']
    assert len(q['pairs'])==2**(len(cols)-1)-int(not all_signs)
    for mask,(i,k) in enumerate(q['pairs'],int(not all_signs)):
        for bit,j in enumerate(cols):
            assert (1 if (1<<bit)&mask else -1)*(y[i,j]-y[k,j])>=q['gap']


def test_exact_order():
    doc = saved('order')
    files = saved('readings')
    u,v = np.array(doc['units']),np.array(doc['golden'])
    unit = u+v*((1+np.sqrt(5))/2)
    g = dc.geometry()
    np.testing.assert_allclose(unit@unit.T/(1+(1+np.sqrt(5))**2/4),g@g.T,atol=1.e-10)
    loop = dc.table(files,'loops')[0]
    for tag,y in [('observed',loop),('odds',dc.table(files,'loops','odds')[0]),
                  *enumerate(np.split(loop,4))]:
        r = doc[tag] if isinstance(tag,str) else doc['individual'][tag]
        for entry in r['splits'].values():
            verify_patterns(entry,y)
        if isinstance(tag,str):
            verify_patterns(r['resolved'],y)
            verify_patterns(r['all_signs'],y,True)
            for i,k in r['resolved']['pairs']:
                assert np.all(y[[i,k]][:,r['resolved']['detectors']]<=44)
        chart = r['chart']
        assert order.verify(y,u,v,chart['points'],chart['gap'])==chart['comparisons']
        x = np.array(chart['points'])
        predicted = x[:,0,None]-x[:,1:]@unit.T
        i,k,j = np.where(y[:,None]-y[None,:]>=chart['gap'])
        assert (predicted[i,j]-predicted[k,j]).min()>1.
        assert len(i)==chart['comparisons']
    assert doc['observed']['chart']['comparisons']==7115
    assert doc['observed']['resolved']['gap']>=9
    assert doc['odds']['all_signs']['gap']>=6
    assert order.splits(loop,4,resolved=True)==doc['observed']['resolved']


def test_clock_and_censoring():
    cert = saved('clock')
    panel = cert['loops_observed']
    y = dc.table(saved('readings'),'loops')[0]
    opp = np.argmin(dc.geometry()@dc.geometry().T,axis=1)
    _,x = clock.endpoints(y,opp)
    for k,g in cert['rates'].items():
        bound = clock.limit(x,g)
        np.testing.assert_allclose(bound['all'],panel[k]['all'],atol=1.e-7)
        keep = x[:,:,1]<=44
        if g!=0:
            expected = -np.log(np.mean(np.exp(-g*x[keep]),axis=1))/g
        else:
            expected = x[keep].mean(axis=1)
        np.testing.assert_allclose(clock.central(x[keep],g),expected,atol=1.e-8)
    assert panel['resolved']['writes']==5.
    assert np.all(x[10,1]-x[10,3]>=10)
    assert panel['modular']['maximum']>13.4


def test_half_write_omission():
    db = saved('readings')
    u,v,_ = rank.recover(dc.table(db,'loops')[0][:24])
    for band,sign in [('slow',1),('other',-1)]:
        design = dc.design(rank.frame(u,sign*v))
        for held in range(12):
            ids = np.delete(np.arange(12),held)[::-1]
            times = np.full((2,11),10)
            times[:,np.argmin(u[held,ids])] = [12,8]
            delay = future.map_times(times,ids,held,u,v,band)
            np.testing.assert_array_equal(delay,[9.5,10.5])
            np.testing.assert_array_equal(future.lag(delay[:,None])[:,0,0],[16,15])
            # Compare the algebraic formula with the full fit away from rounding.
            basis = np.eye(11)
            np.testing.assert_allclose(future.map_times(basis,ids,held,u,v,band),
                                       design[held]@np.linalg.pinv(design[ids]),atol=1.e-13)


def test_no_target_or_future_inputs():
    db = saved('readings')
    cal = saved('future')
    rows = [q for name,run in db.items() if name in dr.KEYS[-2:] for q in run['questions']]
    u,v,_ = rank.recover(dc.table(db,'loops')[0][:24])
    for meter in ['loops','electric']:
        panel = cal[meter]
        check = future.experiment(db,meter)
        for k in future.NAMES:
            assert abs(check['brier'][k]-panel['brier'][k])<1.e-7
            assert check['calibration'][k]['hits']==panel['calibration'][k]['hits']
            assert check['calibration'][k]['count']==panel['calibration'][k]['count']
        early = future.read_prefix(rows,meter)
        altered = deepcopy(rows)
        for q in altered:
            for sample in q[meter]:
                sample['reading'][24:] = [999.]*20
                sample['observed'] = -8
            q['truth'] ^= 1
        np.testing.assert_array_equal(early,future.read_prefix(altered,meter))
        score = future.forecast(early,u,v,panel['calibration'])
        for held in range(12):
            forged = early.copy()
            forged[:,held] = np.where(early[:,held]==0,6,-early[:,held])
            alt = future.forecast(forged,u,v,panel['calibration'])
            for name in score:
                np.testing.assert_array_equal(score[name][:,held],alt[name][:,held])
        assert panel['noise']['slow']>.25
        assert panel['brier']['slow']<panel['brier']['common']
    signal = cal['loops']['direction']['slow']
    assert signal['normalized']>7 and signal['signs']>3


def test_sharp_antipodal_bounds():
    doc,db = saved('order'),saved('readings')
    xyz = dc.geometry()
    for rule,radius in [('observed',4),('odds',2)]:
        y = dc.table(db,'loops',rule)[0]
        info = doc[rule]
        cross = info['reversal']
        a,b,c,d = cross['columns']
        np.testing.assert_allclose(xyz[[a,c]]+xyz[[b,d]],0.,atol=1.e-10)
        rows = y[cross['rows']][:,[a,b,c,d]]
        assert np.max(rows)<=44
        np.testing.assert_array_equal(rows,cross['labels'])
        delta = (rows[0]-rows[1])*[1,1,-1,-1]
        assert min(delta)==2*radius==cross['gap']
        chart = info.get('tight',info['chart'])
        assert chart['gap']==2*radius+1
        u,v = np.array(doc['units']),np.array(doc['golden'])
        count = order.verify(y,u,v,chart['points'],chart['gap'])
        assert count==chart['comparisons']
        points = np.array(chart['points'])
        unscaled = u+(.5+.5*np.sqrt(5))*v
        raw = points[:,0,None]-points[:,1:]@unscaled.T
        approx = np.where(raw[:,None]<=raw[None,:]+1.e-8,y[:,None]-radius,-np.inf).max(axis=0)
        assert np.max(abs(approx-y))==radius
