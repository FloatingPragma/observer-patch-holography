"""Independent site, spin, complete-loop, and linewidth checks. No producer imports."""
import argparse
import base64
import cmath
from collections import deque
import itertools
import json
import math
from pathlib import Path
import zlib

import numpy as np
from scipy import sparse
from scipy.optimize import linear_sum_assignment


def close(x,y,limit=8e-10):
    np.testing.assert_allclose(x,y,atol=limit,rtol=0)


def gamma(s):
    phi=(1+math.sqrt(5))/2
    return (math.pi*phi/20)*s*np.sqrt(4+s*s)


def graph(root,cells):
    name={1:0,20:0,80:1,320:2}[cells]
    folder=root/"model/executable_model/carriers"
    with np.load(folder/f"FEDERATION_LEVEL{name}.npz") as archive:
        edges=archive["edges"]
    if cells==1:
        edges=edges[np.max(edges,axis=1)<12]
    a,b=edges.T
    adj=sparse.csr_matrix((np.ones(2*len(a)),(np.r_[a,b],np.r_[b,a])),shape=(12*cells,12*cells))
    adj.sort_indices()
    parent={0:None}; depth={0:0}; q=deque([0])
    while q:
        a=q.popleft()
        for b in adj.indices[adj.indptr[a]:adj.indptr[a+1]]:
            if b not in parent:
                parent[b]=a; depth[b]=depth[a]+1; q.append(b)
    dist=max(depth.values())
    a=min(v for v,d in depth.items() if d==dist)
    path=[]
    while a is not None:
        path.append(int(a))
        a=parent[a]
    colors=[]
    for a,b in sorted(map(tuple,edges)):
        for seen in colors:
            if a not in seen and b not in seen:
                seen.update((a,b))
                break
        else:
            colors.append({a,b})
    return adj,path[::-1],len(edges) if cells==1 else len(colors)


def aged(adj,k,age):
    step=(sparse.eye(adj.shape[0])+(adj-sparse.diags(adj.sum(1).A1))/(2*k)).tocsr()
    v=np.zeros(adj.shape[0]);v[0]=1;total=np.zeros_like(v)
    for _ in range(age):
        total+=v;v=step@v
    return total/age


def layers(n):
    eye=np.eye(n)
    hard=eye.copy()
    permutation=eye.copy()
    changed=eye.astype(complex)
    for parity in (0,1):
        for j in range(parity,n-1,2):
            d=eye[j]-eye[j+1]
            swap=eye-np.outer(d,d)
            p=(eye+swap)/2
            hard=p@hard
            changed=(p+1j*(eye-p))@changed
            permutation=swap@permutation
    return hard,permutation,changed


def match(a,b):
    c=abs(np.asarray(a)[:,None]-b); i,j=linear_sum_assignment(c)
    assert c.shape[0]==c.shape[1] and max(c[i,j])<2e-8


def flux(z):
    return (1-z)/(2*np.sqrt(z))


def width(r):
    return 2*np.arcsin(np.clip(flux(r),0.,1.))


def hard_poles(matrix,phases):
    values=np.linalg.eigvals(matrix*np.exp(1j*phases))
    return values[abs(values)>1e-9]


def signed4(d,n):
    return complex(*[(d[a][0]-d[a][1])/n for a in ("X","Y")])


def hard_test(board,prob,hard,npilots,shots,uniform_source):
    result={}
    for lab,trial in board["runs"].items():
        values=[]; reads=[]; errors=[]
        for arm,h in (("source",prob),("uniform",np.full(len(prob),1/board["n_ports"]))):
            d=trial[arm]
            if lab=="mean":
                setting=np.sqrt(2)*h
            else:
                counts=np.array([x["minus_AA_BB_AB"] for x in d["complete_banks"]])
                setting=np.sqrt(np.clip((4*counts[:,2]-2*counts[:,0]-2*counts[:,1])/npilots,0,2))
                close(setting,[x["posted_s"] for x in d["complete_banks"]])
            phase=-gamma(setting)
            close(phase,d["local_phase"])
            vals=hard_poles(hard,phase)
            values.append(vals)
            match(vals,[r*cmath.exp(1j*p) for p,r,_ in d["poles_phase_radius_HWHM"]])
            for p,r,w in d["poles_phase_radius_HWHM"]:
                close(width(r),w,1e-9)
            if lab!="mean":
                v=np.eye(len(hard),dtype=complex)[:,0]
                for t in range(1,7):
                    v=hard@(np.exp(1j*phase)*v)
                    if t in (1,3,6):
                        sample=d["mobile"][str(t)]
                        close(v[0],complex(*sample["signed_return"]))
                        assert abs(v[0]-signed4(sample["XY_plus_minus_other_refusal"],shots))<2e-5
                read=d["late_mode_clock"]
                true=vals[np.argmax(abs(vals))]
                entire=(true*np.exp(-1j*read["reference_phase_per_cycle"]))**read["wait"]
                close(entire,complex(*read["signed_return"]),1e-9)
                measure=signed4(read["XY_plus_minus_other_refusal"],shots)
                radius=math.sqrt(4*math.log(2*4096/.01)/shots)
                assert abs(measure-entire)<radius
                reads.append(measure); errors.append(radius)
        vals,uniform=values
        detuning=np.angle(vals)-np.angle(uniform[np.argmax(abs(uniform))])
        widths=width(abs(vals))
        clear=detuning[-detuning>widths]
        close(sorted(clear),sorted(trial["comparison"]["resolved_detunings"]))
        deepest=float(min(detuning));target=deepest/4
        result[lab]={"resolved_count":len(clear),"deepest":deepest,"deepest_width":float(widths[np.argmin(detuning)]),
            "longest_detuning":float(detuning[np.argmax(abs(vals))]),"longest_width":float(widths[np.argmax(abs(vals))]),
            "quarter_relative_error_of_nearest_resolved":float(min(abs(clear-target))/abs(target)) if len(clear) else None}
        if lab!="mean":
            t=trial["source"]["late_mode_clock"]["wait"]
            delta=cmath.phase(reads[0]*reads[1].conjugate())/t
            angle_error=sum(math.asin(e/abs(z)) for z,e in zip(reads,errors))/t
            low=max(0.,abs(reads[0])-errors[0])**(1/t); high=min(1.,abs(reads[0])+errors[0])**(1/t)
            result[lab]["held_measured_detuning_interval"]=[delta-angle_error,delta+angle_error]
            result[lab]["held_measured_attraction_minus_width_interval"]=[
                float(-delta-angle_error-width(low)),float(-delta+angle_error-width(high))]
            if uniform_source and board["n_ports"]==3840 and abs(delta)>angle_error:
                raise ValueError("substituting a uniform source fails the late travelling-mode comparison")
    return result


def twirl():
    rotations=[]
    for perm in ((0,1,2),(1,2,0),(2,0,1)):
        for signs in itertools.product((1,-1),repeat=3):
            if np.prod(signs)==1:
                rotations.append(np.diag(signs)@np.eye(3)[:,perm])
    for i,j in itertools.product(range(3),repeat=2):
        E=np.outer(np.eye(3)[i],np.eye(3)[j])
        close(sum(R@E@R.T for R in rotations)/12,np.eye(3)*int(i==j)/3)
    # A public sign plus a reported sector destination selects ±identity/2
    # on the transported three-level data, even when correlated with a spectator.
    I=np.eye(6); swap=np.eye(36).reshape(6,6,36).swapaxes(0,1).reshape(36,36)
    for hole in I[3:]:
        start=np.stack([np.kron(x,hole) for x in I[:3]],axis=1)
        moved=np.stack([np.kron(hole,x) for x in I[:3]],axis=1)
        for sign in (1,-1):
            op=(np.eye(36)+sign*swap)/2
            close(moved.T@op@start,sign*np.eye(3)/2)
            close(start.T@op@start,np.eye(3)/2)
    first=I[:,:3]; second=I[:,3:]
    original=np.kron(first,second)
    arrived=swap@original
    native=[np.kron(P@P.T,Q@Q.T) for P,Q in itertools.product((first,second),repeat=2)]
    for sign in (1,-1):
        coherent=(np.eye(36)+sign*swap)@original/2
        for final,target in ((original,.5),(arrived,sign*.5)):
            blocks=[final.T@K@coherent for K in native]
            active=[B for B in blocks if np.linalg.norm(B)>1e-12]
            assert len(active)==1
            close(active[0],target*np.eye(9))
        # The pre-read zero-turn channel still erases coherence between two sector
        # words. The explicit sector disposition read makes that earlier dephasing
        # observationally redundant for the registered instrument.
        v=coherent[:,0]
        r=np.outer(v,v)
        assert np.linalg.norm(r-sum(K@r@K.T for K in native))>.3
    return {"global_orientation_group":12,"encoded_tracial_primitive_move_chance":1/18,
            "pure_blank_key_conditioned_ready_chance":0}


def posted(lab,arm,n):
    bank=lab[arm]
    a,b,c=np.array([p["AA_BB_AB_minus"] for p in bank]).T
    s=np.sqrt(np.clip((4*c-2*a-2*b)/n,0,2))
    ph=-gamma(s)
    close(ph,[p["phase"] for p in bank])
    return ph


def observed(bank,n):
    ns=np.array([n-k for k in bank["refusals"]])
    return complex(*(2*np.array(bank["plus"])/ns-1)),min(ns)


def cycle_test(board,perm,mix,source):
    n=len(perm)
    close(perm.argmax(axis=0),board["forward"])
    close(np.linalg.matrix_power(perm,n),np.eye(n))
    shots=source["ramsey_starts"]; raw=source["raw_starts"]
    answer={}
    for name,lab in board["labs"].items():
        phase=posted(lab,"central_banks",source["self_and_cross_starts"])
        ref=posted(lab,"uniform_banks",source["self_and_cross_starts"])
        shift=float(np.mean(phase-ref))
        for phi in (phase,ref):
            transfer=perm*np.exp(1j*phi)
            close(np.linalg.matrix_power(transfer,n),np.eye(n)*cmath.exp(1j*sum(phi)))
            match(np.linalg.eigvals(transfer),np.exp(1j*(np.sum(phi)+2*np.pi*np.arange(n))/n))
        for arm,phi in (("central_banks",phase),("uniform_banks",ref)):
            for j,x in enumerate(lab[arm]):
                xy=complex(*[2*p/shots-1 for p in x["parked_XYplus"]])
                assert abs(xy-cmath.exp(1j*phi[j]))<math.sqrt(4*math.log(2*4096/.01)/shots)
        operators=[m*np.exp(1j*phase) for m in (perm,perm.T)]
        eigensystems=[np.linalg.eig(U) for U in operators]
        held={}
        for label,row in lab["lines"].items():
            k=int(label)
            target=cmath.exp(1j*(sum(phase)+2*math.pi*k)/n)
            waves=[]
            for vals,vectors in eigensystems:
                v=vectors[:,np.argmin(abs(vals-target))]
                waves.append(v*np.exp(-1j*np.angle(v[0])))
            for t in (0,n+1):
                va,vb=(np.linalg.matrix_power(U,t)@v for U,v in zip(operators,waves))
                for key,coef in (("X",1),("Y",-1j)):
                    obs=row[f"{key}_address_plus_then_minus_t{t}"]
                    assert sum(obs)==raw
                    expected=np.r_[abs(va+coef*vb)**2/4,abs(va-coef*vb)**2/4]
                    assert np.max(abs(np.asarray(obs[:-1])/(raw-obs[-1])-expected))<math.sqrt(math.log(2*8192/.01)/(2*(raw-obs[-1])))
            for arm,ph in (("source",phase),("uniform",ref)):
                z,num=observed(row[arm+"_one_clock_XYplus"],shots)
                expected=cmath.exp(1j*(np.sum(ph)+2*np.pi*k)/n)
                assert abs(z-expected)<math.sqrt(4*math.log(2*4096/.01)/num)
            for tt,block in row["source_over_uniform_XYplus"].items():
                t=int(tt)
                got,num=observed(block,shots)
                eps=math.sqrt(4*math.log(2*4096/.01)/num)
                assert abs(got-cmath.exp(1j*t*shift))<eps
                if t==8*n+1:
                    actual=(cmath.phase(got)+2*np.pi*round((t*shift-cmath.phase(got))/(2*np.pi)))/t
                    held[k]=(actual,math.asin(eps/abs(got))/t)
        ratios=[abs(held[k][0]-held[0][0]*f)/(held[k][1]+f*held[0][1]) for k,f in ((1,.25),(2,1/9))]
        assert min(ratios)>1
        anchored=lambda vals:np.mod(np.angle(vals)+np.pi/2,2*np.pi)-np.pi/2
        d=np.sort(anchored(np.linalg.eigvals(mix*np.exp(1j*phase)))-min(anchored(np.linalg.eigvals(mix*np.exp(1j*ref)))))
        close(d,lab["changed_pointer"]["source_minus_reference_sorted"])
        tape=zlib.decompress(base64.b85decode(lab["movement"]["raw_tape_b85_zlib"]))
        assert len(tape)==sum(lab["movement"]["counts"])
        assert sum(b>=5 for b in tape)==2*n*6*(n-1)
        # Each completed unlike-sector move has interior stays and signed terminal move.
        last=0
        for j,word in enumerate(tape,1):
            assert word<7
            if word>=5:
                assert j-last<=source["attempt_cap"]
                last=j
        assert last==len(tape)
        words=bytes.fromhex(lab["example_raw_source_word_bytes_hex"])
        assert len(words)==128*n
        for word in words:
            a,b,c,like,cross=[(word>>j)&1 for j in range(5)]
            assert word<32 and (not like or a!=b) and (not cross or c==1)
            assert min(2,max(0,4*cross-2*like))==2*cross
        for m,record in lab["renewed_source"].items():
            for axis,ix in (("X",0),("Y",1)):
                counts=record["activation_counts_total_plus_by_B"][axis]
                assert sum(c for c,_ in counts)==raw
                theo=sum(c*((np.exp(-1j*gamma(np.sqrt(2))*k).real,np.exp(-1j*gamma(np.sqrt(2))*k).imag)[ix])
                         for k,(c,_) in enumerate(counts))/raw
                obs=2*sum(v for _,v in counts)/raw-1
                assert abs(theo-obs)<.025
        answer[name]={"common_signed_offset":shift,"separation_from_quarter_ninth_in_simultaneous_halfwidths":ratios,
                      "selected_pointer_control_below_uniform":int(sum(d<-1e-10))}
    return answer


def run(root,uniform=False):
    base=root/"model/candidate_laws/mamenas_visser/openwave"
    hard=json.loads((base/"observer_metrology/booking_calibration/OW31.json").read_text())
    cycle=json.loads((base/"row_31/spectral_audit/results.json").read_text())
    out={"twirl":twirl(),"boards":{}}
    for cells in ("1","20","80","320"):
        adj,route,k=graph(root,int(cells))
        d=hard["boards"][cells];c=cycle["boards"][cells]
        assert route==d["route"] and route[1:]==c["hosts"]
        h=aged(adj,k,d["age_offers"])[route[1:]]
        close(h,d["local_tag_probabilities"]);close(h,c["source_profile"])
        slots={p:i for i,p in enumerate(route[1:])}
        for path in c["moves_per_link"]:
            assert len(path)==6
            for a,b in path:
                assert adj[a,b] and slots.get(a) is not None and slots.get(b) is None
                slots[b]=slots.pop(a)
        host,perm,mix=layers(len(h))
        assert set(slots)==set(route[1:])
        assert [slots[p] for p in route[1:]]==perm.argmax(axis=1).tolist()
        out["boards"][cells]={"stopped":hard_test(d,h,host,hard["pilots_per_bank"],hard["parked_and_mobile_shots"],uniform),
                              "completed":cycle_test(c,perm,mix,cycle)}
    return out


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    parser.add_argument("--uniform-source",action="store_true")
    args=parser.parse_args()
    try:
        data=run(args.root,args.uniform_source)
    except ValueError as error:
        raise SystemExit(str(error)) from error
    print(json.dumps(data,indent=2,allow_nan=False))
