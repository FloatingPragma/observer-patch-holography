"""Independent six-level instrument and failure-ledger checks."""
from copy import deepcopy
import gzip
import json
import math

import numpy as np
import pytest

from model.candidate_laws.mamenas_visser import candidate as law
from . import headline
from . import measure as m


def total(vectors):
    return sum(np.vdot(x,x).real for x in vectors)


def full_stock_face(theta, sharp):
    """Three actual C^6 stocks. Apply physical SWAP signs and both endpoint projectors."""
    v, host = m.archived_stocks()
    mark, clear = np.r_[np.zeros(3),v], np.r_[host,np.zeros(3)]
    paths = [np.einsum("i,j,k->ijk", mark, clear, clear).astype(complex)]
    records = []
    sector = np.repeat([0,1],3)
    masks = [sector.reshape((1,)*i + (6,) + (1,)*(2-i)) for i in range(3)]
    for (a,b), angle in zip(((0,1),(1,2),(2,0)), theta, strict=True):
        survivors, rejected = [], []
        phase = np.exp(1j*angle*(masks[b]-masks[a]))
        for stock in paths:
            crossed = np.swapaxes(stock, a, b)*phase
            rejected.append((stock-crossed)/2)
            passed = (stock+crossed)/2
            if sharp:
                for i in (0,1):
                    for j in (0,1):
                        projected = passed*(masks[a]==i)*(masks[b]==j)
                        if np.any(projected):
                            survivors.append(projected)
            else:
                survivors.append(passed)
        records.append(total(rejected))
        paths = survivors
    locations = [total([v*mask for v in paths]) for mask in masks]
    return np.array(records+locations)


def test_full_six_level_flux_and_rechart():
    for q in (0,0.5,-1,1,2):
        for k in (0,1,4,8,16):
            for wire in m.WIRES:
                angles = m.links(k, wire)
                for sharp in (False, True):
                    expected = m.flux_probabilities(q, angles, sharp)
                    full = full_stock_face(q * np.asarray(angles), sharp)
                    np.testing.assert_allclose(full, expected, atol=2e-14)
                    np.testing.assert_allclose(full.sum(), 1, atol=2e-14)
                    np.testing.assert_allclose(full, m.flux_probabilities(q, m.links(k,"primary"), sharp),
                                               atol=2e-14)


def test_sector_instrument_phase_identity():
    # No assumption about internal orbital polarization or other spectator entanglement.
    n = np.repeat([0,1],3)
    identity = np.eye(36)
    swap = identity.reshape(6,6,36).swapaxes(0,1).reshape(36,36)
    a, b = np.meshgrid(n,n,indexing="ij")
    words = (2*a+b).ravel()
    phases = (b-a).ravel()
    for angle in (0.37,-2.18,math.pi/4):
        dress = np.exp(1j*angle*phases)[:,None] * swap
        for h in (1,-1):
            for source in range(4):
                for settled in range(4):
                    s1,s2 = np.ix_(words==settled,words==source)
                    left = (identity+h*dress)[s1,s2]
                    right = (identity+h*swap)[s1,s2]
                    scalar = np.exp(1j*angle*phases[words==settled][0]) if settled!=source else 1
                    np.testing.assert_allclose(left, scalar*right, atol=2e-14)


def test_native_full_mixed_read_and_closed_matrix():
    v, host = m.archived_stocks()
    _, faces = m.source()
    ids = set(edge for _,l,r in m.route_menu(faces) for edge in (*l,*r))
    for edge in ids:
        v6, u6 = np.r_[np.zeros(3),v], np.r_[host,np.zeros(3)]
        stock = np.outer(v6,u6)
        for sign in (1,-1):
            turned = sum(law.seam_kraus(edge, 0.0 if sign==1 else math.sqrt(2)))
            state = turned @ ((stock+sign*stock.T)/2) @ turned.T
            for i,j in ((0,1),(1,0)):
                branch = state[3*i:3*i+3, 3*j:3*j+3]
                weight = np.vdot(branch,branch).real
                np.testing.assert_allclose(weight,0.25,atol=2e-14)
                marked = (branch@branch.conj().T if i else branch.T@branch.conj())/weight
                expected = (m.rotation(edge) @ v) if sign==-1 else v
                np.testing.assert_allclose(marked,np.outer(expected,expected),atol=2e-14)


def test_ledgers_reject_lost_starts_and_false_fringe():
    raw = json.loads(gzip.decompress((m.HERE / "counts.json.gz").read_bytes()))
    broken = deepcopy(raw)
    first = next(iter(broken["labs"][0]["native"].values()))
    first[0][0][0] -= 1
    with pytest.raises(AssertionError):
        headline.decode(broken)
    broken = deepcopy(raw)
    matter = broken["labs"][0]["matter"]
    matter["primary/0/1/sharp"] = matter["primary/0/1/delayed"]
    with pytest.raises(AssertionError):
        headline.decode(broken)
