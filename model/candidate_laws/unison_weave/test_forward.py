"""Chronology checks on two fixed Weave bookings. No new experimental data."""
import json

import numpy as np
import pytest

from ..chime import ports, sphere
from ..unison import candidate
from ..unison.round_screen import law as arc
from ..unison_dwell.read import receive
from . import hands, law


def serial(info, tape):
    """Independent scheduler, load update and spectral exponential at each contact."""
    faces = np.asarray(info['faces'])
    n = len(faces)
    links = sphere.adjacency(faces)
    partners = [sorted(row,key=lambda j: -info['ballots'][j]) for row in links]
    assert partners==info['partners']
    # Execute a ready pair only when both endpoint lists name one another.
    remaining = [list(row) for row in partners]
    contacts = []
    while any(remaining):
        ready = [(i,r[0]) for i,r in enumerate(remaining)
                 if r and i<r[0] and remaining[r[0]][0]==i]
        assert ready
        for i,j in reversed(ready):
            contacts.append((i,j))
            remaining[i].pop(0)
            remaining[j].pop(0)
    sides = [tuple(sorted(set(faces[i])&set(faces[j]))) for i,j in contacts]
    index = {s:k for k,s in enumerate(sorted(sides))}
    colour = law.colours(info['level'])
    port = [law.FACE[(colour[u]^colour[v])-1] for u,v in sides]
    slots = [index[s] for s in sides]
    spectrum, vectors = np.linalg.eigh(ports.H[port])
    loads = list(info['initial_loads'])
    launch = np.array([1,0,0,1,0],complex)/np.sqrt(2)
    psi = np.tile(launch,(n,1))
    prob = []
    for lo,hi in zip(tape['lo'],tape['hi'],strict=True):
        psi[:,3:] *= np.exp(-1j*np.pi/6)
        theta = (lo[slots]-hi[slots])/np.sqrt(12)
        gates = (vectors*np.exp(1j*spectrum*theta[:,None])[:,None,:])@vectors.conj().transpose(0,2,1)
        asked = set()
        for (i,j), t, u in zip(contacts,theta,gates,strict=True):
            a,b = loads[i],loads[j]
            x = (a+b)//2+int(t>0)*((a+b)%2)
            loads[i],loads[j] = x,a+b-x
            left,right = u@psi[i],u.conj().T@psi[j]
            if x!=a:
                asked.update((i,j))
                if abs(a-b)==1:
                    left,right = right,left
            psi[i],psi[j] = left,right
        row = np.full(n,np.nan)
        for k in asked:
            row[k] = abs(psi[k,0]+(-1j)**(k%2)*psi[k,3])**2/2
            psi[k] = launch
        prob.append(row)
    assert loads==info['final_loads']
    return np.array(prob)


@pytest.mark.parametrize('key',['L1-7302','L2-7303'])
def test_forward_vs_receiver_and_controls(key):
    info,tape,signs,receipts = receive(law.HERE/'records'/key)
    stored = json.loads((law.HERE/'manifest.json').read_bytes())[key]
    assert receipts==stored['receipts']
    table = serial(info,tape)
    np.testing.assert_array_equal(np.isfinite(table),signs!=0)
    paths = hands.paths(info,tape,signs)
    assert [(s.write-1,s.end) for s in paths]==list(zip(*np.nonzero(signs)))
    predicted = hands.probability(paths)
    np.testing.assert_allclose(predicted,table[signs!=0],atol=1.e-12,rtol=0)
    # No sign values, absolute seam means, rates or closing outcomes required.
    contrast = tape['lo']-tape['hi']
    stripped = dict(lo=contrast/2,hi=-contrast/2)
    flipped = hands.paths(info,stripped,-signs)
    np.testing.assert_array_equal(hands.probability(flipped),predicted)
    quiet = np.array([s.crossings==0 for s in paths])
    local = hands.paths(info,stripped,-signs,carry=False)
    stay = hands.probability(local)
    np.testing.assert_allclose(stay[quiet],predicted[quiet],atol=1.e-12)
    assert np.max(abs(stay[~quiet]-predicted[~quiet]))>.1
    assert np.max(abs(hands.probability(paths,'reverse')-predicted))>.1
    # A fixed-home clock starts again on the prior read at this same address.
    previous = np.zeros(len(info['faces']),int)
    ages = []
    for s in paths:
        ages.append(s.write-previous[s.end])
        previous[s.end] = s.write
    assert ages==[s.age for s in local]
    assert ages!=[s.age for s in paths]
    phase = np.pi*np.array(ages)/6
    odd = np.array([s.end%2 for s in local])
    clock = (1+np.where(odd,-np.sin(phase),np.cos(phase)))/2
    np.testing.assert_allclose(clock,hands.probability(local,'plain'),atol=1.e-14)


def test_forward_replay_two_legal_layerings():
    """Diagnostic of the simulator before its reset and signed drive, on an archive seed."""
    folder = law.HERE/'records'/'L1-7302'
    info,tape,signs,_ = receive(folder)
    expected = hands.probability(hands.paths(info,tape,signs))
    schedules = []
    for latest in (False,True):
        forecasts = []

        class Trace(law.Weave):
            def __init__(self,log,flag,source):
                super().__init__(log,flag,source)
                self.layers = sphere._layers(self.order,log['partners'],reverse=latest)
                schedules.append([ids.tolist() for ids,*_ in self.layers])

            def interact(self,codes,lo,hi,flux):
                self.record_active = True
                signed = super().interact(codes,lo,hi,flux)
                self.record_active = False
                # Receiver's sign must mark each incoming unit, even if it moves on.
                i,j = self.order.T
                for k,(left,right) in enumerate(zip(i,j)):
                    idx = self.idx[k]
                    receiver = left if flux[idx]>0 else right
                    assert signed[idx]==flux[idx]*self.pending[receiver]
                return signed

            def read(self,ask):
                if self.record_active:
                    i = np.flatnonzero(ask)
                    amp = self.word[i,0]+(-1j)**(i%2)*self.word[i,3]
                    forecasts.extend(abs(amp)**2/2)
                return super().read(ask)

        log,actual,book = candidate.simulate(1,7302,meter=arc.Arc(),exchange=Trace)
        np.testing.assert_allclose(forecasts,expected,rtol=0,atol=1.e-12)
        assert log==json.loads((folder/'home.json').read_bytes())
        for column in tape:
            np.testing.assert_array_equal(actual[column],tape[column])
        with np.load(folder/'versions.npz',allow_pickle=False) as archive:
            for key in archive:
                np.testing.assert_array_equal(book[key],archive[key])
    assert schedules[0]!=schedules[1]
