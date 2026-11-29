"""Actual native ports and returned quantum registers for the nuclear experiment."""
from collections import defaultdict
from fractions import Fraction
from itertools import product

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model import carrier
from ...row_30.retained_cycle.__main__ import cycle


def formation():
    """Integer-labelled red/blue amplitudes before each actual signed comparison."""
    path = list(cycle())
    assert path[:3] == [0, 1, 5]
    for board in (carrier.cell(), carrier.federation(2)):
        for cell in range(board.cells):
            assert all(12*cell+b in board.neighbours[12*cell+a] for a,b in zip(path,path[1:]+path[:1]))
    for a,b in zip(path,path[1:]+path[:1]):
        operators=law.seam_kraus((a,b),0)
        assert np.array_equal(operators[0][:,:3],np.eye(6)[:,:3]) and not np.any(operators[1][:,:3])
    wave = defaultdict(int)
    for d, r, b in product(range(6), range(2), range(2)):
        a, c = 2*d+r, 2*((d+2) % 6)+b
        wave[a, c] += (-1)**d
        wave[c, a] += (-1)**d
    denominator = sum(a*a for a in wave.values())
    refused = []
    for parity in (1, 0):
        for a in range(parity, 12, 2):
            b = (a+1) % 12
            site = list(range(12))
            site[a], site[b] = b, a
            swapped = {(site[i], site[j]): c for (i,j), c in wave.items()}
            keys = wave.keys() | swapped.keys()
            positive = {k: wave.get(k,0)+swapped.get(k,0) for k in keys}
            denominator *= 4
            refused.append(Fraction(sum((wave.get(k,0)-swapped.get(k,0))**2 for k in keys), denominator))
            wave = {k: v for k,v in positive.items() if v}
    assert wave[0,1] == wave[1,0] != 0
    bins = [Fraction(0)] * 3
    for (a,b), amplitude in wave.items():
        category = 0 if {a,b} == {0,1} else 1 if a//2 == b//2 else 2
        bins[category] += Fraction(amplitude**2, denominator)
    assert sum(bins + refused) == 1 and bins[0] == Fraction(1,384)
    return path, refused, bins


def commissioned():
    """Order the calibrated (1,5) phase modes by increasing reference energy."""
    unitary = sum(law.seam_kraus((1,5), np.sqrt(2)))
    phases, columns = np.linalg.eig(unitary[:3,:3])
    order = np.argsort(-np.angle(phases))
    basis = columns[:,order]
    np.testing.assert_allclose(basis.conj().T @ basis, np.eye(3), atol=1e-13)
    angles = np.angle(phases[order][0] * phases[order].conj())
    np.testing.assert_allclose(angles, [0, angles[1], 2*angles[1]], atol=1e-13)
    return basis, angles


def sparse_initial(entries):
    wave = np.zeros(81,complex)
    for labels, amplitude in entries:
        wave[np.ravel_multi_index(labels,(3,)*4)] += amplitude
    return wave.reshape(9,9)


def retained(edge, basis, like_minus, *, weak=0, park_turn=False):
    """Course-grain only like-sign tuples with identical posted contrast."""
    ident = np.eye(9)
    swap = np.eye(9).reshape(3,3,9).swapaxes(0,1).reshape(9,9)
    plus, minus = (ident+swap)/2, (ident-swap)/2
    native = law.seam_kraus(edge, np.sqrt(2))[0][:3,:3]
    local = np.eye(3) if park_turn else basis.conj().T @ native @ basis
    active = np.kron(local,local)
    idle = like_minus[0]*like_minus[1]
    branches = [("+", plus+weak*minus)]
    for probability, turn in ((idle,ident),(1-idle,active)):
        if probability:
            branches.append(("-", np.sqrt(probability*(1-weak**2)) * (turn @ minus)))
    np.testing.assert_allclose(sum(k.conj().T@k for _,k in branches), ident, atol=1e-13)
    return branches


def pulse_read(basis, layout, *, mixture=False, park_turn=False, levels=(1,2), upper_fraction=.5):
    """Joint core, two cold stocks and a matched two-contact service calendar."""
    first_level, second_level = levels
    assignment = sorted({(first_level,second_level),(second_level,first_level)})
    placement = [(j,k,0,0) if layout=="joined" else (j,0,k,0) for j,k in assignment]
    count=len(placement)
    weights = [(1/count, sparse_initial([(w,1)])) for w in placement] if mixture else [
        (1, sparse_initial([(w,1/np.sqrt(count)) for w in placement]))]
    # Like stocks have independent copies of the actual local mixtures.
    mismatch=upper_fraction*(1-upper_fraction)
    like = [(mismatch,mismatch),(0,0)] if layout == "joined" else [(mismatch,0),(mismatch,0)]
    first, second = [retained((0,1), basis, ends, park_turn=park_turn) for ends in like]
    joint = {s+t:np.zeros(81) for s,t in product("+-",repeat=2)}
    for prior, wave in weights:
        for s, ka in first:
            for t, kb in second:
                outgoing = (ka @ wave @ kb.T).ravel()
                joint[s+t] += prior*abs(outgoing)**2
    levels = np.array([sum(w) for w in product(range(3),repeat=4)])
    energy = np.bincount(levels,weights=sum(joint.values()),minlength=9)
    assert abs(sum(energy)-1)<1e-12
    return joint, energy


def ramsey_records(basis):
    """Interfere the travelled payload with a cold standard through the same native turn."""
    W=law.seam_kraus((1,5),np.sqrt(2))[0][:3,:3]
    eig=basis.conj().T @ W @ basis
    reader=eig[0,0]*eig.conj().T
    all_four=np.kron(np.kron(reader,reader),np.kron(reader,reader))
    joined=sparse_initial([((1,2,0,0),1/np.sqrt(2)),((2,1,0,0),1/np.sqrt(2))]).ravel()
    split=sparse_initial([((1,0,2,0),1/np.sqrt(2)),((2,0,1,0),1/np.sqrt(2))]).ravel()
    initial=np.zeros(27,complex)
    initial[np.ravel_multi_index((1,2,0),(3,)*3)]=1/np.sqrt(2)
    initial[np.ravel_multi_index((2,1,0),(3,)*3)]=1/np.sqrt(2)
    hot=np.diag([0,1,1])
    captured=np.zeros((27,27),complex)
    for _,K in retained((1,5),basis,(.25,0)):
        wave=np.kron(np.eye(3),K)@initial
        wave=np.kron(np.eye(9),hot)@wave
        captured+=np.outer(wave,wave.conj())
    resolved={}
    for j in (1,2):
        sel=np.kron(np.diag(np.eye(3)[j]),np.eye(9))
        selected=sel@captured@sel
        resolved[j]=(np.trace(np.kron(np.eye(9),reader)@selected),np.trace(selected).real)
    return np.diag(reader), np.vdot(joined,all_four@joined), np.vdot(split,all_four@split),resolved


def source_effects(basis, weak=0):
    """Check transfer effects on the full six-level instrument, incl. spectators by tensoring identity."""
    physical = np.zeros((6,3),complex)
    physical[:3,:] = basis
    g, r, b = physical.T
    # Embed the entire local three-mode input with a fresh cold receiver.
    V = np.column_stack([np.kron(x,g) for x in (g,r,b)])
    swap = np.eye(36).reshape(6,6,36).swapaxes(0,1).reshape(36,36)
    plus, minus = (np.eye(36)+swap)/2, (np.eye(36)-swap)/2
    branches = []
    for label, comp, contrast in (("+",plus+weak*minus,0),("-",np.sqrt(1-weak**2)*minus,np.sqrt(2))):
        branches.extend((label,k @ comp) for k in law.pair_kraus(law.seam_kraus((1,5), contrast)))
    # Like outcomes may change, but the cold receiver's pure BB stock is always plus.
    proj = [np.outer(x,x.conj()) for x in (g,r,b)]
    p=(1-weak)/2
    largest=0.
    joint={}
    for j,k in product(range(3),repeat=2):
        effect=np.kron(proj[j],proj[k])
        row={}
        for sign in "+-":
            samples=[K@V for lab,K in branches if lab==sign]
            row[sign]=sum(A.conj().T@effect@A for A in samples)
        prediction=np.zeros((3,3))
        if (j,k)==(0,0): prediction[0,0]=1
        if j and not k: prediction[j,j]=1-p
        if k and not j: prediction[k,k]=p
        largest=max(largest,np.max(abs(sum(row.values())-prediction)))
        joint[j,k]=row
    other=law.SECTORS[1]
    for E in (np.kron(other,np.eye(6)),np.kron(np.eye(6),other)):
        largest=max(largest,max(np.linalg.norm((K@V).conj().T@E@(K@V)) for _,K in branches))
    assert largest<1e-12
    outcome={}
    for sign,j,k,h in product("+-",range(3),range(3),range(3)):
        # h is the untouched daughter at port 0; j is port 1; k is receiver 5.
        hot=3-h if h else 0
        value=.5*joint[j,k][sign][hot,hot].real if h else 0.
        outcome[(sign,h,j,k)]=value
    assert abs(sum(outcome.values())-1)<1e-12
    # Reuse a detected receiver: native swap back has the same probability by endpoint exchange.
    assert all(np.allclose(K@swap,swap@K,atol=1e-13) for _,K in branches if np.linalg.norm(K@V)>1e-14)
    return outcome, largest


def direct_history(basis, name):
    """Advance the actual survivor density, with a fresh ground at each visit.

    Unlike the renewal forecast this computation never receives a hazard.
    Indices on each returned pair are emitting site first, receiving site second.
    """
    weak=.5 if name=="weak" else 0.
    ops=[K for _,K in retained((1,5),basis,(.25,0),weak=weak)]
    if name=="fresh_delivery":
        # Fresh AB marginals give a fair sign for orthogonal incoming levels.
        # On the delivered operands there is no sign projection.
        W=basis.conj().T @ law.seam_kraus((1,5),np.sqrt(2))[0][:3,:3] @ basis
        ops=[np.eye(9)/np.sqrt(2),np.kron(W,W)/np.sqrt(2)]
    ground=np.diag([1.,0.,0.])
    hot=np.eye(3)-ground
    # Amplitude source s -> output emitting site i with receiving level k.
    blocks=[[K.reshape(3,3,3,3)[:,k,:,0] for K in ops] for k in range(3)]
    extended=[[np.kron(np.eye(3),B) for B in row] for row in blocks]
    wave=np.zeros(9,complex)
    wave[5]=wave[7]=1/np.sqrt(2)   # (daughter,emitter) = (r,b) or (b,r)
    live=np.outer(wave,wave.conj())
    hits=np.zeros((12,3,3))
    survival=[]
    for t in range(12):
        read=[sum(B@live@B.conj().T for B in row) for row in extended]
        for k in (1,2):
            hits[t,:,k]=np.diag(read[k]).real.reshape(3,3).sum(axis=1)
        live=read[0]
        survival.append(np.trace(live).real)
        assert abs(hits[:t+1].sum()+survival[-1]-1)<1e-12
    def evolve(rho):
        return sum(K@rho@K.conj().T for K in ops)
    cal=[np.trace(np.kron(np.eye(3),hot) @ evolve(np.kron(np.diag(np.eye(3)[j]),ground))).real
         for j in range(3)]
    if name=="fresh_delivery":
        # Two identical cold stocks give a positive AB sign with certainty.
        cal[0]=np.trace(np.kron(np.eye(3),hot)@np.kron(ground,ground)).real
    initial=np.kron(np.diag([0.,.5,.5]),ground)
    detect=np.kron(np.eye(3),hot)
    captured=detect@evolve(initial)@detect
    weight=np.trace(captured).real
    recapture=None
    if weight>1e-13:
        captured/=weight
        emitter=np.trace(captured.reshape(3,3,3,3),axis1=1,axis2=3)
        read_hot=np.kron(hot,np.eye(3))
        recapture=[np.trace(read_hot@evolve(np.kron(emitter,ground))).real,
                   np.trace(read_hot@evolve(captured)).real]
    return np.asarray(hits),np.asarray(survival),np.asarray(cal),recapture
