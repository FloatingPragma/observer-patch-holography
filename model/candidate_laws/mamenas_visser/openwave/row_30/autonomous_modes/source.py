"""Ordinary product delivery and the independent, pre-existing formation itinerary."""
import base64
from functools import cache

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model.carrier import federation
from model.experiments.mamenas_visser_formation.deep import schedule
from model.experiments.mamenas_visser_formation.reference import BASE, operators, word
from ..native_record.routing import owner_ring

BLANK = np.array([1, 0, 0], complex)
MARK = np.array([0, 1, 1j], complex) / np.sqrt(2)
ID = np.eye(3, dtype=complex)


@cache
def setup(level):
    board = federation(level)
    ring = owner_ring(board, 8 << level)
    gateways = set(x for edge in board.external for x in edge)
    pairs = np.array([[s for s in range(12*c,12*c+12) if s not in gateways][:2] for c in ring])
    groups, _ = schedule(board)
    inner = groups[:-1]
    # The primary one-shot formation word revisits each disjoint gateway four
    # times. Grouping commuting disjoint contacts changes no addressed term.
    outer = groups[-1]
    return board, ring, pairs, inner, outer


def itinerary(level):
    _, _, _, inside, outside = setup(level)
    for sweep in range(4):
        for group in (inside if sweep % 2 == 0 else inside[::-1]):
            yield sweep, group
        for _ in range(4):
            yield sweep, outside


def encode(array):
    a = np.asarray(array,dtype=np.uint8)
    return {"bits": int(a.size), "little_packed_base64":
            base64.b64encode(np.packbits(a,bitorder="little").tobytes()).decode()}


def decode(record):
    vals = np.frombuffer(base64.b64decode(record["little_packed_base64"]), dtype=np.uint8)
    return np.unpackbits(vals,bitorder="little")[:record["bits"]]


@cache
def turn(p, q, sector):
    W = sum(operators(p,q,1,1))
    return W[3*sector:3*sector+3,3*sector:3*sector+3]


def local_response(U, indices):
    # Physical transition |v><u| stays in the laboratory's original axes.
    a = (U[indices] @ BLANK).conj() @ BLANK
    b = (U[indices] @ MARK) @ MARK.conj()
    return np.prod(a*b,axis=1)


def run_ordinary_word(level, width, rng):
    board, ring, pairs, _, _ = setup(level)
    sites = pairs[:,:width]
    n = len(ring)
    sector = np.array([(word(BASE+level,s//12,0) >> (s%12)) & 1 for s in range(board.n)])
    sector[pairs.ravel()]=0
    occupation=np.zeros(board.n)
    occupation[sites.ravel()]=1/(2*n)
    initial=((1-occupation[:,None,None])*np.outer(BLANK,BLANK.conj()) +
             occupation[:,None,None]*np.outer(MARK,MARK.conj()))
    purity=(1-occupation)**2+occupation**2
    rho=initial.copy()
    frames=np.broadcast_to(ID,(board.n,3,3)).copy()
    act=np.zeros(board.n,dtype=int)
    previous_sweep=-1
    cuts={0: (local_response(frames,sites),act[pairs[:,0]].copy(),frames[sites].copy())}
    signs=[[],[],[]]
    counts=[0,0,0,0]
    for sweep, group in itinerary(level):
        if sweep != previous_sweep:
            if sweep==2:
                cuts[1]=(local_response(frames,sites),act[pairs[:,0]].copy(),frames[sites].copy())
            previous_sweep=sweep
        for p,q,a,b,_ in group:
            overlap=np.einsum("nij,nji->n",rho[a],rho[b]).real*(sector[a]==sector[b])
            aa,bb,ab=[rng.random(len(a))<np.clip((1-val)/2,0,1)
                      for val in (purity[a],purity[b],overlap)]
            for out,data in zip(signs,(aa,bb,ab),strict=True):
                out.append(data)
            active=ab & ~(aa & bb)
            counts[sweep]+=int(active.sum())
            ends=np.concatenate((a[active],b[active]))
            for tag in (0,1):
                chosen=ends[sector[ends]==tag]
                if chosen.size:
                    matrix=turn(p,q,tag)
                    frames[chosen]=matrix@frames[chosen]
                    rho[chosen]=frames[chosen]@initial[chosen]@frames[chosen].conj().transpose(0,2,1)
            act[ends]+=1
    cuts[2]=(local_response(frames,sites),act[pairs[:,0]].copy(),frames[sites].copy())
    return cuts, {"order":"sweep, formation grouping, p/q gateway group, ascending physical endpoints",
                  "active_counts_per_sweep":counts,"signs_minus_bits_aa_bb_ab":[encode(np.concatenate(bits)) for bits in signs],
                  "sector_one_ports":int(sector.sum())}


def matched_transfer(local, incoming, reading, moves=0):
    # Each translated pattern is a physically distinct product ket. Apply an
    # optional actual cyclic permutation of the aperture before native service.
    n=len(local)
    source=np.exp(2j*np.pi*incoming*np.arange(n)/n)/np.sqrt(n)
    if moves:
        moved=np.empty(n, complex)
        for old in range(n):
            moved[(old+moves)%n]=source[old]
        source=moved
    reference=np.exp(2j*np.pi*reading*np.arange(n)/n)
    return np.vdot(reference,local*source)/n


def averaged(x,a,b):
    h=(x[a]+x[b])/2
    x[a]=h
    x[b]=h


def retained_steps(level, wave):
    """Full plus branch on the actual federation, with the first-minus mass at every offer."""
    field=wave.copy()
    first=[]
    cut={0:(complex(np.vdot(wave,field)),float(np.vdot(field,field).real),0)}
    last=-1
    for sweep,group in itinerary(level):
        if last != sweep and sweep==2:
            cut[1]=(complex(np.vdot(wave,field)),float(np.vdot(field,field).real),len(first))
        last=sweep
        for _,_,a,b,_ in group:
            # Mixing a genuinely occupied edge into its antisymmetric subspace.
            first.extend((np.abs(field[a]-field[b])**2/2).tolist())
            averaged(field,a,b)
    cut[2]=(complex(np.vdot(wave,field)),float(np.vdot(field,field).real),len(first))
    return cut,np.asarray(first)


def source_wave(level, winding):
    board, ring, pairs, _,_=setup(level)
    out=np.zeros(board.n,complex)
    out[pairs[:,0]]=np.exp(2j*np.pi*winding*np.arange(len(ring))/len(ring))/np.sqrt(len(ring))
    return out

def pulse_probabilities(frames,translate):
    # Each detector projects onto an independently serviced local marked ray
    # on each port of the tested cluster. The actual localized preparation
    # is supplied to the recorded ordinary port word prior to that comparison.
    n,width=frames.shape[:2]
    initial=np.broadcast_to(BLANK,(n,width,3)).copy()
    initial[0]=MARK
    if translate:
        tmp=initial.copy()
        for j in range(n):
            initial[(j+1)%n]=tmp[j]
    delivered=np.einsum("ijab,ijb->ija",frames,initial)
    analyzers=frames@MARK
    overlaps=np.einsum("ija,ija->ij",analyzers.conj(),delivered)
    probabilities=np.prod(abs(overlaps)**2,axis=1)
    if abs(probabilities.sum()-1)>1e-12:
        raise ValueError("localized source left the independently calibrated material chart")
    return np.round(probabilities,12)


def retained_ancillaries(level, wave, rng):
    """Addressed self-stock signs on an actual positive AB tape; every such sign books zero."""
    v=wave.copy()
    norm=float(np.vdot(v,v).real)
    aa,bb=[],[]
    for _,group in itinerary(level):
        for _,_,a,b,_ in group:
            # Condition the global one-mark branch on earlier positive AB outcomes
            # even at disjoint ports; the independent ancillas see its local marginal.
            loss=abs(v[a]-v[b])**2/2
            prior=norm-np.r_[0.,np.cumsum(loss[:-1])]
            pa,pb=abs(v[a])**2/(1+prior),abs(v[b])**2/(1+prior)
            aa.append(rng.random(len(pa))<pa*(1-pa))
            bb.append(rng.random(len(pb))<pb*(1-pb))
            norm-=float(loss.sum())
            averaged(v,a,b)
    return {"conditional_all_AB_plus_probability":(1+norm)/2,
            "aa_minus":encode(np.concatenate(aa)), "bb_minus":encode(np.concatenate(bb))}
