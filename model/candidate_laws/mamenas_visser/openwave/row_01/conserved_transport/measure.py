"""Acquire orbital coincidences, two-slot forces, rotor interference and a remote field."""
import argparse
from functools import cache
import gzip
import json
import math
from pathlib import Path

import numpy as np
from scipy.linalg import block_diag

from model.candidate_laws.mamenas_visser import candidate as law
from model.candidate_laws.mamenas_visser.openwave.observer_metrology.charge import balance
from model.candidate_laws.mamenas_visser.openwave.row_20.charge_transfer import __main__ as field
from model.candidate_laws.mamenas_visser.openwave.row_20.comparison_green.instrument import PROJ


HERE = Path(__file__).resolve().parent
SHOTS, FIELD_SHOTS = 2**22, 2**36
SEEDS = (910441,910442)
EDGE = (0,1)
STOCKS = ("gateway_all","gateway_100","gateway_011","isotropic")
COHORTS = [(s,"retained","cartesian") for s in STOCKS] + [
    ("gateway_all","retained","fourier"),("gateway_all","delivered","cartesian"),
    ("isotropic","delivered","cartesian"),("isotropic","retained","offset")]


def reservoir(name):
    if name=="isotropic":
        return np.eye(6)/6
    cases,_ = field.sources()
    first,second = cases["neutral_100"]["word"],cases["positive_011"]["word"]
    words = {"gateway_all":first+second,"gateway_100":first,"gateway_011":second}[name]
    rays = [field.embed(bit,v) for bit,v in words]
    return sum(np.outer(v,v.conj()) for v in rays)/len(rays)


def branches(rho, approach, basis, edge=EDGE):
    """tag axes here only compute the physical sector-controlled pointer probabilities."""
    incident = np.kron(rho,rho)
    eye = np.eye(3,dtype=complex)
    f = np.exp(2j*math.pi*np.outer(range(3),range(3))/3)/np.sqrt(3)
    left = block_diag(f,f.conj()) if basis=="fourier" else np.eye(6)
    right = block_diag(eye[:,[1,2,0]],eye[:,[1,2,0]]) if basis=="offset" else left
    read = np.kron(left,right)
    self_plus = (1+np.trace(rho@rho).real)/2
    outcomes = np.zeros((8,3,3,2,2))
    for code in range(8):
        aa,bb,ab = ((code>>i)&1 for i in (2,1,0))
        sign = PROJ[0 if ab else 1]
        post = sign@incident@sign
        if approach=="delivered":
            post = float(np.trace(post).real)*incident
        contrast = math.sqrt(2) if aa+bb-2*ab>0 else 0.
        u = sum(law.seam_kraus(edge,contrast))
        rotation = np.kron(u,u)
        diag = np.diag(read.conj().T@rotation@post@rotation.conj().T@read).real
        # The registered local sector pinch commutes with these sector/label
        # diagonals and the sector-controlled rotor reads used below.
        probability = (self_plus if aa else 1-self_plus)*(self_plus if bb else 1-self_plus)
        outcomes[code] = probability*diag.reshape(2,3,2,3).transpose(1,3,0,2)
    if abs(outcomes.sum()-1)>1e-12 or outcomes.min() < -1e-13:
        raise ArithmeticError("incomplete returned outcome law")
    return np.maximum(outcomes,0)


def draw(rng,p,n=SHOTS):
    p=np.asarray(p,float)
    if abs(p.sum()-1)>2e-12 or p.min() < -1e-12:
        raise ValueError("invalid probability law")
    p=np.maximum(p,0)
    return rng.multinomial(n,p.ravel()/p.sum()).reshape(p.shape)


@cache
def momentum(kick):
    wave = balance.kick_probabilities(0,kick)
    if abs(wave[kick%balance.ROTOR]-1)>1e-12:
        raise ValueError("physical impulse is not the registered integer-bin kick")
    return kick


def stopped_records(material,mobile):
    table={}
    for code,j,k,a,b in np.ndindex(material.shape):
        for swap,chance in ((False,.5),(True,.5)) if mobile else ((False,1.),):
            c,d = (b,a) if swap else (a,b)
            # Sign-averaged retained SWAP transfers unlike labels with probability
            # one half for every orbital input. Momentum and sectors commute.
            key=(code,j,k,momentum(a+c),momentum(b+d),momentum(2*c),momentum(2*d))
            table[key]=table.get(key,0.)+float(material[code,j,k,a,b])*chance
    return table


def herald(key):
    return key[0]%2==0 and key[1]==key[2]


def sparse_counts(table,rng):
    keys=list(table)
    hits=draw(rng,[table[k] for k in keys])
    return [list(k)+[int(n)] for k,n in zip(keys,hits) if n]


def phase_scan(table,rng,selected,region,strength=1):
    # Conditional impulse c multiplies the angle-basis position-1 amplitude
    # relative to position 0 of the identical 41-position Fourier rotor.
    masses={}
    for key,p in table.items():
        gate=herald(key) and (selected!="crossed" or key[3:5]==(1,1))
        q=(key[3] if region=="left" else key[3]+key[4])/2
        if region=="against_full":
            q-=2
        q*=strength
        masses[gate,q]=masses.get((gate,q),0.)+p
    rows=[]
    intervals=48 if abs(strength)>1 else 24
    for j in range(intervals+1):
        angle=math.tau*j/intervals
        banks=[]
        for quadrature in (1,-1j):
            response=np.zeros((2,2))
            for (flag,q),p in masses.items():
                phase=np.exp(2j*math.pi*(balance.ROTOR*angle*q/math.tau)/balance.ROTOR)
                positive=(1+(quadrature*phase).real)/2
                response[int(flag)]+=p*np.asarray((positive,1-positive))
            banks.append(draw(rng,response).tolist())
        rows.append(banks)
    return rows


def remote(table,rng,mode):
    mass=np.zeros((2,3))
    for key,p in table.items():
        mass[int(herald(key)),(key[3]+key[4])//2]+=p
    # Inject one randomly chosen actual output. Adding both calibrated slots
    # gives the whole pair. Measured input spectra have support at 0,1,2.
    evolution=field.averaged("delivered" if mode=="delivered" else "retained")
    meter=np.maximum(field.meter((0,1))[:,0],0)
    result=[]
    for port in (1,8):
        for emitter in (0,3):
            joint=np.zeros((2,3,2))
            for (flag,q),prob in np.ndenumerate(mass):
                marked=0. if mode=="source_off" else q/2*evolution[port,emitter]
                for t,mix in enumerate((1-marked,marked)):
                    pointer=balance.kick_probabilities(0,3*t-1)[np.asarray([-1,2])%balance.ROTOR]
                    joint[flag]+=prob*mix*meter[t,:,None]*pointer
            result.append({"port":port,"emitter":emitter,"counts":draw(rng,joint,FIELD_SHOTS).tolist()})
    return result


def acquire():
    labs=[]
    for seed in SEEDS:
        rng=np.random.default_rng(seed)
        rows=[]
        for source,approach,basis in COHORTS:
            m=branches(reservoir(source),approach,basis)
            fixed=stopped_records(m,False)
            moving=stopped_records(m,True)
            row={"source":source,"approach":approach,"basis":basis,
                 "fixed":sparse_counts(fixed,rng),"moving":sparse_counts(moving,rng)}
            if (source,approach,basis) in (("gateway_all","retained","cartesian"),
                                           ("isotropic","delivered","cartesian")):
                row["phases"]={"total":phase_scan(fixed,rng,"all","total"),
                               "against_full":phase_scan(fixed,rng,"all","against_full"),
                               "left":phase_scan(fixed,rng,"all","left"),
                               "left_during_crossing":phase_scan(moving,rng,"crossed","left")}
            if (source,approach,basis)==("gateway_all","retained","cartesian"):
                row["field"]={mode:remote(fixed,rng,mode) for mode in ("retained","delivered","source_off")}
                new_rng=np.random.default_rng(seed+10)
                for name,g in (("rotor_off",0),("rotor_reversed",-1),("rotor_double",2)):
                    row["phases"][name]=phase_scan(fixed,new_rng,"all","total",strength=g)
            rows.append(row)
        detector=np.maximum(field.meter((0,1))[:,0],0)
        standard=[draw(rng,p,FIELD_SHOTS).tolist() for p in detector]
        force={name:draw(rng,balance.kick_probabilities(0,bin_value)).tolist()
               for name,bin_value in (("empty",0),("one_mark",2),("two_marks",4),("one_hole",-2))}
        labs.append({"seed":seed,"sources":rows,"remote_clock_standards":standard,"force_standards":force})
    return {"shots":SHOTS,"remote_shots":FIELD_SHOTS,"clock_ages":field.AGES,
            "clock_edges":len(field.EDGES),"labs":labs,"force_bins":"two per unit in two slots"}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write",action="store_true")
    args=parser.parse_args()
    from .headline import summarize
    data=acquire()
    raw=json.dumps(data,separators=(",",":")).encode()
    result=summarize(data)
    if args.write:
        (HERE/"counts.json.gz").write_bytes(gzip.compress(raw,mtime=0))
        (HERE/"results.json").write_text(json.dumps(result,indent=2)+"\n")
    elif (gzip.decompress((HERE/"counts.json.gz").read_bytes())!=raw or
          json.loads((HERE/"results.json").read_text())!=json.loads(json.dumps(result))):
        raise ValueError("development replay differs")
    print(result["station_summaries"])


if __name__=="__main__":
    main()
