"""Direct half-bin boundary-flux Ramsey experiment on the same f/e release."""

import argparse
from functools import cache
from hashlib import sha256
import json
import math
from pathlib import Path
import random

import numpy as np

from . import instrument as ex
from .__main__ import clean, twist

HERE = Path(__file__).resolve().parent
DESIGN = "5fbfed4baecb8e1df6cadae90902784bfa645a287632c70c789b0ac2c33fd2d2"
SHOTS = 2**42
FAMILY = 512


@cache
def operator(phi, gauge, connected):
    guide, coin, _, _ = ex.apparatus(2, "active")
    n = len(guide["cells"])
    result = np.zeros((2*n, 2*n), complex)
    for x in range(n):
        for rail in range(2):
            input_ = np.zeros((n, 2), complex)
            input_[x, rail] = 1
            moved = 4*ex.evolve(input_, coin, guide, transport=connected)
            for y in range(n):
                d = (y-x+n//2) % n-n//2
                winding = (d-(y-x))//n
                phase = np.exp(-1j*phi*(d/n if gauge=="uniform" else winding))
                result[2*y:2*y+2, 2*x+rail] = phase*moved[y]
    if np.linalg.norm(result.conj().T@result-np.eye(2*n)) > 1e-11:
        raise ArithmeticError("twisted route loses conditional norm")
    return result


def field(phi, gauge, connected):
    guide, _, spin, _ = ex.apparatus(2, "active")
    n = len(guide["cells"])
    mask = np.exp(1j*phi*np.arange(n)/n)
    gdiag = np.repeat(mask, 2)
    uniform = operator(phi, "uniform", connected)
    local = operator(phi, "wrap", connected)
    residual = float(np.max(abs(local-gdiag[:, None]*uniform*gdiag.conj()[None, :])))
    if residual > 1e-12:
        raise ArithmeticError("local wrap and distributed flux are inequivalent")
    state = ex.cyclic(n, 0)*(mask if gauge=="wrap" else 1.)
    # A sharp projector on this actual site-addressed mark accepts 1/n.
    success = abs(np.vdot(state, np.eye(n)[0]))**2
    embed = np.kron(state[:, None],np.eye(2))
    period = operator(phi,gauge,connected)
    block = embed.conj().T @ period @ embed
    if np.linalg.norm(period@embed-embed@block)>1e-12:
        raise ArithmeticError("changed support of registered input")
    component = ex.bands(block)["upper"] @ spin
    weight = np.vdot(component,component).real
    selected = embed @ component / math.sqrt(weight)
    signal = np.vdot(selected,period@selected)
    return float(success), float(weight), complex(signal), residual


def bank(rng, original, filter_p, band_p, wire, signal, axis):
    terminal_a = .25
    contrast = signal.real if axis=="X" else -signal.imag
    names, probabilities = [], []
    for idx,law in enumerate(original):
        released=law[1,2]
        marked=released*filter_p*band_p
        terminal=wire*marked/4
        pairs=[("no_release",law.sum()-released),("address_filter_refused",released*(1-filter_p)),
               ("lower_band",released*filter_p*(1-band_p)),("first_divider",.375*marked),
               ("wire_timeout",.625*(1-wire)*marked),("second_divider",.09375*wire*marked),
               ("plus",terminal*(1+terminal_a**2+2*terminal_a*contrast)),
               ("minus",terminal*(1+terminal_a**2-2*terminal_a*contrast))]
        for name,p in pairs:
            names.append(f"AB{('plus','minus')[idx]}/{name}");probabilities.append(float(p))
    if abs(math.fsum(probabilities)-1)>2e-12 or min(probabilities)<-1e-14:
        raise ArithmeticError("incomplete one-period Ramsey record")
    counts=[]; left=SHOTS
    for j,mass in enumerate(probabilities[:-1]):
        weight=max(0.,mass)
        c=rng.binomialvariate(left, min(1.,weight/math.fsum(probabilities[j:]))) if weight and left else 0
        counts.append(c);left-=c
    counts.append(left)
    plus=counts[6]+counts[14];minus=counts[7]+counts[15];terminal=plus+minus
    visibility=2*terminal_a/(1+terminal_a**2)
    center=(plus-minus)/(terminal*visibility)
    radius=math.sqrt(2*math.log(2*FAMILY/.01)/terminal)/visibility
    return {"labels":names,"draws":counts,"estimated_component":center,
            "interval":[center-radius,center+radius]}


def run():
    if sha256((HERE/"TWIST_DESIGN.md").read_bytes()).hexdigest()!=DESIGN:
        raise ValueError("changed follow-up design")
    src, _=ex.source("hot")
    guide,coin,_,_=ex.apparatus(2,"active");n=len(guide["cells"])
    gamma=math.acos(np.trace(coin).real/2)
    shift=twist(gamma)["changed_boundary_phase_difference"]
    nominal=math.acos(math.cos(gamma)*math.cos(math.pi/n))-gamma
    wire=math.exp(guide["primitives"]*math.log1p(-2**-20))
    labs=[]
    for seed in (912733,912737):
        rng=random.Random(seed);studies={}
        for arm,gauge in (("native","uniform"),("native","wrap"),("planted","uniform"),
                          ("disconnected","wrap"),("dephased","uniform")):
            records={}
            for k in (0,1,-1):
                phi=k*math.pi
                initial,p,signal,error=field(phi,gauge,arm!="disconnected")
                if arm=="planted" and k:
                    signal *= np.exp(-1j*shift)
                if arm=="dephased":
                    signal = 0j
                x,y=(bank(rng,src,initial,p,wire,signal,ax) for ax in ("X","Y"))
                if arm=="dephased":
                    if any(not b["interval"][0] <= 0 <= b["interval"][1] for b in (x,y)):
                        raise ArithmeticError("wrong dephasing control")
                    angle=None
                else:
                    if min(x["interval"]+y["interval"])<=0:
                        raise ArithmeticError("unresolved one-period phase quadrant")
                    angle=[math.atan2(y["interval"][0],x["interval"][1]),
                           math.atan2(y["interval"][1],x["interval"][0])]
                records[str(k)]={"X":x,"Y":y,"phase_interval":angle,
                                 "gauge_operator_max_error":error,"upper_band_weight":p}
            if arm!="dephased":
                reference=records["0"]["phase_interval"]
                for key in ("1","-1"):
                    z=records[key]["phase_interval"]
                    diff=[z[0]-reference[1],z[1]-reference[0]]
                    records[key]["difference_from_zero_flux"]=diff
                    target=0. if arm=="disconnected" else nominal+(shift if arm=="planted" else 0.)
                    if not diff[0] <= target <= diff[1]:
                        raise ArithmeticError("changed boundary difference misses prediction")
                    if arm!="disconnected":
                        other=nominal+(0. if arm=="planted" else shift)
                        if diff[0] <= other <= diff[1]:
                            raise ArithmeticError("half-step failed to discriminate the alternatives")
            studies[f"{arm}/{gauge}"]=records
        labs.append({"seed":seed,"studies":studies})
    files=[HERE/f for f in ("TWIST_DESIGN.md","twist.py","instrument.py","__main__.py","results.json")]
    return {"schema":"oph.mv.same-emission-half-flux.v1","trials_per_original_bank":SHOTS,
            "mean_family":FAMILY,"enrolled_sites":n,"bare_difference":nominal,
            "planted_extra_phase":shift,"alternative_difference":nominal+shift,"labs":labs,
            "sources":{f.name:sha256(f.read_bytes()).hexdigest() for f in files}}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument("--write",action="store_true")
    data=(json.dumps(clean(run()),indent=2,allow_nan=False)+"\n").encode();target=HERE/"twist.json"
    if parser.parse_args().write:
        target.write_bytes(data)
    elif target.read_bytes()!=data:
        raise SystemExit("half-bin exposure changed")
    print(sha256(data).hexdigest())
