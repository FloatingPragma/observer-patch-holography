"""Acquire original-start detector records for the ordinary and sign-complete federation."""
import base64
import hashlib
import math
from pathlib import Path
import zlib

import numpy as np

from ...clock_readout import angle_read, material_hand, run_cli, signed_error
from .source import (matched_transfer, pulse_probabilities, retained_ancillaries, retained_steps,
                     run_ordinary_word, setup, source_wave)

HERE=Path(__file__).resolve().parent
DESIGN="9cf251ac2780aaa1ad43afcc16992efec5ec82b3c2e56acc64c4527f8b1fce6f"
SEEDS=(300781,300787)
SHOTS=2**30
FAMILY=8192
RADIUS=signed_error(SHOTS,FAMILY)
MODES=(0,1,-1,2)


def signs(rng,x):
    p=(1+float(x))/2
    if not -2e-13<=p<=1+2e-13:
        raise ValueError("unphysical signed detector mean")
    c=int(rng.binomial(SHOTS,np.clip(p,0,1)))
    return [c,SHOTS-c]


def xy(rng,z):
    return {"X":signs(rng,z.real),"Y":signs(rng,z.imag)}


def observed(b):
    return complex(*[(a[0]-a[1])/SHOTS for a in (b["X"],b["Y"])])


def packed(arr):
    vals=np.asarray(arr,dtype="<u4")
    return {"uint32_count":len(vals),"zlib_little_uint32_base64":base64.b64encode(
        zlib.compress(vals.tobytes(),9)).decode()}


def unpack(record):
    vals=np.frombuffer(zlib.decompress(base64.b64decode(record["zlib_little_uint32_base64"])),dtype="<u4")
    if len(vals)!=record["uint32_count"]:
        raise ValueError("truncated signed disposition bank")
    return vals


def spatial(rng,n,w):
    # Each pair of successive translated patterns has off-diagonal 1/(2N).
    coeff=np.exp(2j*np.pi*w*np.arange(n)/n)/np.sqrt(n)
    z=sum(coeff[j].conjugate()*coeff[(j+1)%n] for j in range(n))/n
    b=xy(rng,z)
    phase=angle_read({k:{"draws":c} for k,c in b.items()},FAMILY)
    return {"banks":b,"phase_99":phase}


def phase_difference(left,right):
    z,w=observed(left),observed(right)
    err=np.sqrt(2)*RADIUS
    if min(abs(z),abs(w))<=err:
        return None
    phi=float(np.angle(z/w))
    radius=math.asin(err/abs(z))+math.asin(err/abs(w))
    return [phi-radius,phi+radius]


def ordinary(seed,level,width,clock):
    tape_rng=np.random.default_rng([seed,level,width,1])
    read_rng=np.random.default_rng([seed,level,width,2])
    cuts,tape=run_ordinary_word(level,width,tape_rng)
    n=len(setup(level)[1])
    banks={}
    for t,(local,active,frames) in cuts.items():
        rest=xy(read_rng,matched_transfer(local,0,0))
        modes={}
        for q in MODES:
            native=xy(read_rng,matched_transfer(local,q,q))
            moved=xy(read_rng,matched_transfer(local,q,q,int(t>0)))
            side=xy(read_rng,matched_transfer(local,q,q+1))
            delta=(observed(native)-observed(rest))*np.sqrt(n)
            radius=2*np.sqrt(n)*RADIUS
            changed=(observed(moved)-observed(rest))*np.sqrt(n)
            modes[str(q)]={"native":native,"one_physical_translation_before_word":moved,
                           "one_harmonic_offset_receiver":side,
                           "native_minus_rest_phase_radians_99":phase_difference(native,rest),
                           "native_minus_rest_XY_99":[[x-radius,x+radius] for x in (delta.real,delta.imag)],
                           "control_minus_rest_XY_99":[[x-radius,x+radius] for x in (changed.real,changed.imag)]}
        # Count the localized pulse in a privately calibrated, co-serviced polarization
        # chart at all aperture sites. Each branch has its independently orthogonal blank.
        pulse={}
        for k in (0,int(t>0)):
            probabilities=pulse_probabilities(frames,k)
            pulse[str(k)] = read_rng.multinomial(SHOTS,probabilities).tolist()
        banks[str(t)]={"independent_standing":rest,"clock_active_counts_by_owner":active.tolist(),
                       "mean_local_elapsed_triplet1_radians_99":[float(active.mean()*x) for x in clock],
                       "normalized_mean_XY": [float(x) for x in (local.mean().real,local.mean().imag)],
                       "calibrated_localized_arrival_by_address_native_and_translated":pulse,"moving":modes}
    return {"tape":tape,"spatial":{str(q):spatial(read_rng,n,q) for q in MODES},"cuts":banks}


def all_sign_bank(rng,raw,cut,t):
    coh,norm2,n_events=cut[t]
    all_plus=(1+norm2)/2
    first=raw[:n_events]/2
    if abs(all_plus+sum(first)-1)>4e-13:
        raise ValueError("first-negative dispositions and positive branch do not account for every start")
    out={}
    for axis,signal in (("X",coh.real),("Y",coh.imag)):
        weights=np.maximum(np.r_[(all_plus+signal)/2,(all_plus-signal)/2,first],0.)
        counts=rng.multinomial(SHOTS,weights/weights.sum())
        fair=rng.binomial(counts[2:],.5)
        totals=[int(counts[0]+sum(fair)),int(counts[1]+sum(counts[2:]-fair))]
        out[axis]={"all_plus_then_signed":counts[:2].tolist(),"any_first_minus_then_plus":packed(fair),
                   "any_first_minus_then_minus":packed(counts[2:]-fair),"signed_all_starts":totals,
                   "first_minus_total":int(sum(counts[2:]))}
    return out


def retained(seed,level):
    rng=np.random.default_rng([seed,level,0,3])
    n=len(setup(level)[1])
    result={}
    for q in MODES:
        wave=source_wave(level,q)
        cut,first=retained_steps(level,wave)
        records={str(t):all_sign_bank(rng,first,cut,t) for t in (0,1,2)}
        measures=[]
        for t in (1,2):
            a=records[str(t)]["X"]["signed_all_starts"]
            measures.append((a[0]-a[1])/SHOTS)
        a,b=measures
        residual=b-2*a*a+1
        radius=(1+4*abs(a))*RADIUS+2*RADIUS**2
        phases={str(t):[cut[t][0].real,cut[t][0].imag,cut[t][1]] for t in (0,1,2)}
        # Unitary control on actual aperture positions, read with the same global receiver.
        compact=wave[setup(level)[2][:,0]]
        transported=compact.copy()
        controls={}
        for t in (1,2):
            transported=np.concatenate((transported[-1:],transported[:-1]))
            controls[str(t)]={"idle":xy(rng,np.vdot(compact,compact)),
                              "directed_permutation":xy(rng,np.vdot(compact,transported))}
        side_rng=np.random.default_rng([seed,level,q%len(wave),5])
        result[str(q)]={"sampled_complete_side_tape_on_positive_AB":retained_ancillaries(level,wave,side_rng),
                       "spatial":spatial(rng,n,q),"signed_histories":records,
                       "complex_return_and_positive_mark_survival":phases,
                       "cosine_recurrence_residual_99":[residual-radius,residual+radius],
                       "exact_residual_lower_bound":1-cut[1][0].real**2,"controls":controls}
    return result


def run():
    """Use full-graph ordinary and sharp-retained observers on a prior formation schedule."""
    if hashlib.sha256((HERE/"DESIGN.md").read_bytes()).hexdigest()!=DESIGN:
        raise ValueError("changed prospective design")
    labs={}
    for seed in SEEDS:
        cr=np.random.default_rng([seed,9,0,4])
        native=material_hand((0,1),1,np.sqrt(2),1,cr,SHOTS)
        clock=angle_read(native,FAMILY)
        boards={}
        for level in range(3):
            board,ring,pairs,_,_=setup(level)
            boards[str(board.cells)]={"owners":ring,"source_aperture":pairs.tolist(),
                "ordinary":{str(width):ordinary(seed,level,width,clock) for width in (1,2)},
                "retained":retained(seed,level)}
        labs[str(seed)]={"clock":native,"one_active_triplet1_radians_99":clock,"boards":boards}
    matched=resolved=total=0
    worst=0.
    for lab in labs.values():
        for board in lab["boards"].values():
            for data in board["ordinary"].values():
                for t in ("1","2"):
                    for q in ("1","-1","2"):
                        m=data["cuts"][t]["moving"][q]
                        total+=1
                        matched+=all(lo<=0<=hi for lo,hi in m["native_minus_rest_XY_99"])
                        resolved+=any(lo>0 or hi<0 for lo,hi in m["control_minus_rest_XY_99"])
                        worst=max(worst,*[max(abs(a),abs(b)) for a,b in m["native_minus_rest_XY_99"]])
    rr=[m["cosine_recurrence_residual_99"] for lab in labs.values() for b in lab["boards"].values()
        for q,m in b["retained"].items() if q!="0"]
    return {"schema":"oph.mv.row30.autonomous-modes.v1","primary_design_sha256":DESIGN,
            "shots":SHOTS,"simultaneous_signed_radius":RADIUS,"labs":labs,"summary":{
            "moving_matched_to_rest":int(matched),"moving_comparisons":int(total),
            "changed_translation_resolved":int(resolved),"worst_normalized_quadrature_difference_99":worst,
            "retained_moving_recurrences_rejected":sum(lo>0 for lo,_ in rr),
            "retained_moving_tests":len(rr),"smallest_retained_residual_lower_99":min(a for a,b in rr)}}


if __name__=="__main__":
    run_cli(__file__,run)
