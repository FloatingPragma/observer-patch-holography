"""Cross-check repeated signed contrasts on the measured Loom intervals."""
import json

import numpy as np
import pytest

from . import repeated_source as rs


def test_recover_first_launch_and_later_law():
    key = 'L2-9093'
    data = rs.collect(key, limit=6)
    report = json.loads((rs.HERE/'polarity_clock.json').read_bytes())[key]
    assert len(report) == 10
    assert np.array_equal(np.flatnonzero(data['ambiguous'][2]), [r['home'] for r in report])
    for row in report:
        assert abs(data['source'][2,row['home']]-row['energy']) < 1.e-12
    R = rs.polarity_region.Region(key)
    with pytest.raises(ValueError):
        R.select(1)
    with pytest.raises(ValueError):
        R.select(len(R.d.stock))
    # Rebuild a later kinetic contrast by replaying the complete field
    # for every legal alternative on the three rings.
    k,h = np.argwhere(data['ambiguous'][3:])[0]
    launch = int(k+3)
    R.select(launch)
    _,edges,law = R.count(h)
    src,_ = rs.product_replay.record(key, launch)
    src.gain = src.gain.copy()
    actual = src.gain[-1,edges]
    C = R.d.C[edges][:,R.faces[h]]
    def energy(v):
        src.gain[-1,edges] = v
        out = rs.product_replay.predict(src, 0., other=True)[1][-1,edges]
        return out@out/12
    base = energy(actual)
    for same in (True,False):
        test = data if same else rs.collect(key,limit=6,same_loops=False)
        use = {v:w for v,w in law.items() if not same or np.array_equal(v@C,actual@C)}
        alt = sum(w*energy(v) for v,w in use.items())/sum(use.values())
        assert abs(base-alt-test['source'][launch,h]) < 1.e-11


def test_reset_partition_and_late_coverage():
    key = 'L2-9093'
    _,_,signs,*_ = rs.pc.packet(key)
    t,n = signs.shape
    assert t == 44
    source = np.sin(np.arange(t*n)).reshape(t,n)
    rows, misses, late = rs.spans(key,source,np.ones_like(signs,bool))
    assert not misses and not late.any()
    assert rows['terms'].sum() == t*n
    # Independent chronology from the previous trigger at the origin.
    for row in rows:
        h = row['origin']
        k = t if row['seal'] else row['end']-1
        before = np.flatnonzero(signs[:k,h])
        first = before[-1]+1 if len(before) else 0
        stop = t if row['seal'] else k+1
        assert first == row['start'] and stop-first == row['terms']
        assert abs(row['shift']-source[first:stop,h].sum()) < 1.e-12
    rows, missed, late = rs.spans(key,source[:6],np.ones_like(signs[:6],bool))
    assert missed > 0 and rows['terms'].sum()+missed == 6*n
    assert abs(rows['shift'].sum()+late.sum()-source[:6].sum()) < 1.e-10
    with pytest.raises(ValueError):
        rs.spans(key,source,np.zeros_like(signs,bool))


def test_receipt_cannot_reopen_the_journal(monkeypatch):
    R = rs.polarity_region.Region('L2-6093')
    expected = R.count(4)
    def forbidden(*args):
        raise AssertionError('read beyond the supplied packet')
    monkeypatch.setattr(rs.polarity_region.sphere, '_codes', forbidden)
    prefix = rs.polarity_region.Region.from_tuples(R.d,R.info,R.words[2])
    assert prefix.count(4) == expected
    with pytest.raises(ValueError):
        prefix.select(3)


def test_increment_by_increment_without_summing():
    """Apply nonuniform, signed pulses at the homes before any transfers."""
    from ..chime import ports, sphere
    from . import reader, connection

    key = 'L2-9093'
    info, tape, signs, j, *_ = rs.pc.packet(key)
    mesh = reader.layout(info)
    link = connection.Mesh(info)
    code = sphere._codes(info).reshape(mesh.n,-1,3).astype(int)
    # A test panel with both signs and large cancellations. It exercises
    # every origin, including those with no calibrated kinetic source.
    k, h = np.indices(signs.shape)
    z = ((3*h+5*k)%13-6)/17
    rows, _, _ = rs.spans(key,z,np.ones_like(signs,bool))
    psi = np.tile(reader.RESET,(mesh.n,1))
    out = []
    for t in range(len(signs)):
        diff = tape['lo'][t]-tape['hi'][t]
        a = np.expm1(1j*diff/np.sqrt(12))[:,None,None]
        turn = np.eye(5)+a*ports.P[mesh.port]+a.conj()*ports.Q[mesh.port]
        if t == 0:
            U, E = turn.copy(), np.zeros_like(turn)
        w = code[mesh.pair[:,0], t, mesh.slot[:,0]]
        move = (j[t] != 0) & (abs(w//27-w//9%3) == 1)
        psi[:,3:] *= np.exp(1j*z[t,:,None])
        out.extend(reader.hands(mesh,psi,turn,U,move,signs[t]!=0,True))
        U,E = link.step(U,E,j[t])
    active = rows[~rows['seal']]
    pred = rs.pc.clock.plus(active,np.pi/6*active['age']-active['shift'])
    np.testing.assert_allclose(pred,out,rtol=0.,atol=1.e-7)
    with np.load(rs.HERE/'records'/key/'versions.npz') as book:
        delivery = book['seal']-len(signs)
    psi[:, 3:] *= np.exp(-1j*np.pi/6*delivery[:,None])
    result = abs(psi[:,0]+np.where(np.arange(mesh.n)%2,-1j,1)*psi[:,3])**2/2
    tail = rows[rows['seal']]
    pred = rs.pc.clock.plus(tail,np.pi/6*tail['age']-tail['shift'])
    np.testing.assert_allclose(pred,result,rtol=0.,atol=1.e-11)


def test_signed_box_limits():
    r = np.zeros(5,rs.FIELDS)
    r['age'] = [1,2,3,7,9]
    r['offset'] = .5
    r['cross'] = [.29j,.3+.2j,-.4j,.1,-.2j]
    r['plus'] = [1,0,1,1,0]
    r['shift'] = [-.1,.2,-.25,1.1,-.7]
    a,d = r['age'],-r['shift']
    x,y = np.array([.524, 4.]),np.array([.15,-3.])
    w,h = .02,.15
    upper = rs.seal_rates.phase_bound(r,a,d,x,y,w,h)
    for i,j,z in zip(x,y,upper,strict=True):
        for theta in i+w*np.linspace(-1,1,7):
            for lam in j+h*np.linspace(-1,1,7):
                p = rs.pc.clock.plus(r,a*theta+d*lam)
                assert np.log(np.where(r['plus'],p,1-p)).sum() <= z
    out = rs.cover(r,depth=3)
    assert any(lo <= 0 <= hi for lo,hi in out['response'])
    assert any(lo <= np.pi/6 <= hi for lo,hi in out['turn'])
