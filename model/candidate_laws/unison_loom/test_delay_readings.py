"""Second decoder for the twelve timing questions and their hidden decisions."""
from hashlib import sha256
import json
import math

import numpy as np
from scipy.linalg import expm
from scipy.special import erf, erfinv

from . import connection, reader, delay_readings as dr
from .latency import packet


def serial(x):
    """Enumerate starts explicitly, using the unrounded record for each observed contrast."""
    cut = math.log(40*len(x))
    for i in range(1,len(x)+1):
        score = np.cumsum(x[:i][::-1])
        cost = np.arange(1,i+1)/2
        up,down = max(score-cost),max(-score-cost)
        if max(up,down)>=cut:
            return i if up>=down else -i
    return 0


def independent(info,z,flux,*,native=False):
    from ..chime import ports
    mesh = connection.Mesh(info)
    ids = reader.layout(info).port
    inc = np.expm1(1j*z)[:,None,None]
    links = np.eye(5)+inc*ports.P[ids]+inc.conj()*ports.Q[ids]
    electric = np.zeros_like(links)
    loops,readings = [],[]
    for q in flux:
        face,grad = mesh.evaluate(links)
        loops.append(connection.channels(face))
        if native:
            links,electric = mesh.step(links,electric,q,grad)
        else:
            # A contrast of order 5e-9 can amplify platform differences in
            # the eigenvectors. Exponentiate the full generator directly.
            electric = electric + q[:,None,None]*connection.Y - connection.H*grad
            links = links @ expm(connection.H*electric)
        readings.append(connection.central(electric))
    return dict(loops=np.array(loops),electric=np.array(readings))


def test_delivered_readings():
    assert sha256((dr.HERE/'manifest.json').read_bytes()).hexdigest()==(
        'e3258697510fb6aa50601e39b25d72e198b694b72623e49ffa0cb7fb54b80902')
    data = json.loads((dr.HERE/'delay_readings.json').read_bytes())
    for key,run in data.items():
        info,tape,_,j,_,c,_,B = packet(key)
        t = min(len(j),44)
        assert run['writes']==t
        d = (tape['lo'][0]-tape['hi'][0])/np.sqrt(12)
        active = ((B!=0).astype(int).T@(B!=0))>0
        near = np.eye(len(active),dtype=int)[:12]
        if key.startswith('L2'):
            # sectors by floods through length two. At radius one only the
            # home direction is present. At two exclude ambiguous borders.
            near = ((near@active)@active)>0
        closest = near & (near.sum(axis=0)==1)
        assert np.all(closest.sum(axis=1)==(11 if key.startswith('L2') else 1))
        assert [np.flatnonzero(a).tolist() for a in closest]==run['corner_sets']
        incident = (closest@(B!=0).T)>0
        unique = incident & (incident.sum(axis=0)==1)
        assert [np.flatnonzero(a).tolist() for a in unique]==run['seam_sets']
        targets = {'loops':tape['rate'][:t],'electric':c[:t]}
        for q in run['questions']:
            edges = q['sites']
            assert np.flatnonzero(B[:,q['source']]).tolist()==edges
            u = erf(np.abs(d[edges])/np.sqrt(2))
            bits = (u>=.5).astype(int)
            assert bits[0]==q['truth']
            settings = []
            for i in (0,1):
                phase = d.copy()
                residual = np.ldexp(np.floor(np.ldexp(u%.5,40))+.5,-40)
                phase[edges] = np.sign(d[edges])*np.sqrt(2)*erfinv(residual+.5*(bits^bits[0]^i))
                forecast = independent(info,phase,j[:t])
                native = independent(info,phase,j[:t],native=True)
                for channel in targets:
                    np.testing.assert_allclose(forecast[channel],native[channel],atol=1.e-6,rtol=0.)
                settings.append(forecast)
            for name,raw in targets.items():
                a,b = [p[name] for p in settings]
                for index,ids in enumerate(run['corner_sets' if name=='loops' else 'seam_sets']):
                    row = q[name][index]
                    delta = (b[:,ids]-a[:,ids]).reshape(t,-1)
                    mag = np.linalg.norm(delta,axis=1)
                    tiny = mag<=1.e-10
                    delta[tiny] = 0.
                    delta[tiny,0] = 1.
                    vec = delta/np.linalg.norm(delta,axis=1)[:,None]
                    x = ((raw[:,ids]-(a[:,ids]+b[:,ids])/2).reshape(t,-1)*vec).sum(axis=1)/np.sqrt(3)
                    np.testing.assert_allclose(row['half_gap'],mag/np.sqrt(12),atol=1.e-6)
                    np.testing.assert_allclose(row['reading'],x,atol=1.e-6)
                    assert serial(x)==row['observed']
                    score = np.cumsum((((raw-b)[:,ids]**2-(raw-a)[:,ids]**2).reshape(t,-1)).sum(axis=1)/(-6))
                    hit = np.flatnonzero(np.abs(score)>=np.log(19))
                    assert row['odds']==(0 if not len(hit) else (hit[0]+1)*np.sign(score[hit[0]]))


def test_force_and_prefix_controls():
    files = json.loads((dr.HERE/'delay_readings.json').read_bytes())
    for key in ['L1-7092','L2-9093']:
        checked = dr.trial(key)
        for q,v in zip(checked['questions'],files[key]['questions'],strict=True):
            for meter in ['loops','electric']:
                for j,k in zip(q[meter],v[meter],strict=True):
                    for stat in ['noise','template','observed','odds']:
                        assert j[stat]==k[stat]
