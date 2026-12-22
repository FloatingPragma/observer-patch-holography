"""Independent native graph, complete phase census, detector and control audit."""
import argparse
import cmath
import json
import math
from pathlib import Path

import numpy as np
from scipy import linalg,sparse

BASE="model/candidate_laws/mamenas_visser/openwave"
ANGLE=math.pi/5


def graph(root,cells):
    name={1:0,20:0,80:1,320:2}[cells]
    path=root/f"model/executable_model/carriers/FEDERATION_LEVEL{name}.npz"
    with np.load(path) as z: edges=z["edges"]
    if cells==1: edges=edges[np.max(edges,axis=1)<12]
    size=12*cells
    i,j=edges.T
    adj=sparse.csr_matrix((np.ones(2*len(i)),(np.r_[i,j],np.r_[j,i])),shape=(size,size))
    return len(i),sparse.diags(np.asarray(adj.sum(axis=1)).ravel())-adj


def field(s):
    golden=(1+math.sqrt(5))/2
    return -(math.pi*golden/20)*s*np.sqrt(4+s*s)


def canonical_high(lap):
    """Orthogonal projection of named address zero, independent of eigenvectors."""
    n=lap.shape[0]
    count=n//12
    internal=lap[:12,:12].toarray()
    np.fill_diagonal(internal,5.)
    identity=np.eye(12);target=5-math.sqrt(5)
    projector=identity
    for level in (0.,6.,5+math.sqrt(5)):
        projector=projector@((internal-level*identity)/(target-level))
    np.testing.assert_allclose(projector@projector,projector,atol=2e-14)
    global_p=sparse.kron(sparse.identity(count),sparse.csr_matrix(projector),format="csr")
    origin=global_p[:,0].toarray().ravel()
    lo,hi=lap.nonzero()
    keep=(lo<hi)&(lo//12!=hi//12)
    lo,hi=lo[keep],hi[keep]
    if len(lo):
        ix=np.arange(len(lo))
        gateway=sparse.coo_matrix((np.r_[np.ones(len(lo)),-np.ones(len(lo))],
                                  (np.r_[ix,ix],np.r_[lo,hi])),shape=(len(lo),n)).tocsr()
        gram=(gateway@global_p@gateway.T).toarray()
        correction=linalg.pinvh(gram)@(gateway@origin)
        origin-=global_p@(gateway.T@correction)
        assert max(abs(gateway@origin))<8e-13
    wave=origin/np.linalg.norm(origin)
    assert np.linalg.norm(lap@wave-target*wave)<3e-12
    return wave


def high_launch_counts(lap,board):
    p=board["high_free_launch"]
    scale=p["amplitude_scale"]
    assert p["reference_address"]==0 and scale==2**36
    expected=np.rint(scale*canonical_high(lap)).astype(np.int64)
    assert expected.tolist()==p["signed_address_coefficients"]
    digits=[int(x) for x in expected]
    den=2*sum(x*x for x in digits)
    i,j=lap.nonzero()
    points=[(digits[a]-digits[b])**2 for a,b in zip(i,j,strict=True) if a<b]
    first=sum(points)/(den*len(points))
    second=sum(k*k for k in points)/(den**2*len(points))
    z=1+(cmath.exp(1j*ANGLE)-1)*first
    wrong=(1-math.cos(ANGLE))*(first-second)
    for lab in board["labs"].values():
        r=lab["separated_free"][2]
        assert abs(r["laplacian_q2"]-2*len(points)*first)<5e-11
        measured,angular_radius=contrast(r["one_clock"])
        assert abs(measured-z)<abs(measured)*math.sin(angular_radius)
        for counts in r["one_clock"].values():
            plus,minus,m,refuse=counts
            n=plus+minus+m
            err=math.sqrt(2*wrong*math.log(2*16384/.01)/n)+2*math.log(2*16384/.01)/(3*n)
            assert abs(m/n-wrong)<err
    return [first,second]


def classified(lap,h,e,quick):
    n=len(h)
    neutral=field(math.sqrt(2)/n)
    half=np.exp(.5j*(field(np.sqrt(2)*h)-neutral))
    # Similarity by the half field makes a symmetric complex matrix. Use
    # the full native signed return, with positive gradient-clock handedness.
    f=sparse.eye(n,dtype=complex)+(np.exp(1j*ANGLE)-1)/(2*e)*lap
    k=sparse.diags(half)@f@sparse.diags(half)
    if quick and n>300:
        return None
    roots=linalg.eigvals(k.toarray(order="F"),check_finite=False,overwrite_a=True)
    phase=np.angle(roots)
    if max(h)-min(h)==0:
        assert min(phase)>-3e-12
    width=2*np.arcsin(np.clip((1-abs(roots))/(2*np.sqrt(abs(roots))),0,1))
    intervals=[]
    # Merge by left endpoint, independently of the order of centre phases.
    for lo,hi in sorted(zip(phase-width,phase+width,strict=True)):
        if not intervals or lo>intervals[-1][1]: intervals.append([lo,hi,1])
        else:
            intervals[-1][1]=max(intervals[-1][1],hi)
            intervals[-1][2]+=1
    return {"below":int(sum(phase < -1e-12)),"own":int(sum(phase+width < -1e-12)),
            "bands":[int(m) for _,hi,m in intervals if hi < -1e-12]}


def contrast(rec):
    result=[];ns=[]
    for xy in ("X","Y"):
        f,b,w,r=rec[xy];keep=f+b+w
        assert f+b+w+r==2**59 and abs(keep/2**59-1/64)<2e-9
        result.append((f-b)/keep);ns.append(keep)
    z=complex(*result)
    eps=math.sqrt(4*math.log(2*16384/.01)/min(ns))
    return z,math.asin(eps/abs(z))


def native_gate(data):
    for bank in data.values():
        g=bank['grant_code_real_imag']
        matrix=8*(np.asarray(g)[:,:,0]+1j*np.asarray(g)[:,:,1])
        u=np.eye(3,dtype=complex)
        v=np.array([0,1,-1])/math.sqrt(2)
        u+=(np.exp(1j*ANGLE)-1)*np.outer(v,v)
        np.testing.assert_allclose(matrix,u,atol=3e-12)
        for label,a in bank["preparations"].items():
            assert sum(a["words"])==2**23 and len(a["words"])==37
            grant=a["words"][bank["word_labels"].index("-1,1;-1,0")]
            assert sum(a["granted_position"])==grant
        pos=bank['preparations']['left']['granted_position']
        assert abs(pos[2]/sum(pos)-math.sin(ANGLE/2)**2)<.008


def mediator(rec):
    stats=[]
    for station in rec["mediator"]["stations"].values():
        phases={}
        for name,mode in station["modes"].items():
            c=mode["preparations"]["left"]["terminal_plus_complement_other_live_unready"]["parity_Y"]
            measured=(c[0]-c[1])/(c[0]+c[1])
            if name=="dephased": predicted=0.
            else:
                u=mode["u"]
                z=cmath.exp(1j*mode["angular_calibration"]["circular_phase"])
                # Two observed negative comparisons reduce to u*z I + Swap,
                # with parity phases from its eigenvalues on even and odd words.
                a,b=u*z+1,u*z-1
                predicted=(2*a.conjugate()*b).imag/(abs(a)**2+abs(b)**2)
            rad=math.sqrt(2*math.log(2*16384/.01)/(c[0]+c[1]))
            assert abs(measured-predicted)<rad
            phases[name]=round(measured,7)
        stats.append(phases)
    for n,ring in rec["spatial"]["rings"].items():
        n=int(n)
        for q,row in enumerate(ring["momentum_spectra"]["1"]):
            assert abs(row["energy"]-(1-math.cos(2*math.pi*q/n)))<3e-12
        assert all(abs(table[0]['binding'])<1e-11 for k,table in ring['momentum_spectra'].items() if k!='1')
    supplements=rec["composition"]
    for lab,gates in supplements["two_gate_observed"].items():
        for name,gate in gates.items():
            phase=rec["mediator"]["stations"][lab]["modes"][name]["angular_calibration"]["circular_phase"]
            u=cmath.exp(1j*phase)
            # Direct original-start evolution. Even and odd compare to the
            # same vacuum amplitude; odds on two successive adjacent bonds.
            a,b=(u+1)/108,(u-1)/108
            v=np.array([1+0j,0,0])
            for i,j in ((0,1),(1,2)):
                h=(v[i]-v[j])/2
                v=a*v
                v[i]+=(b-a)*h
                v[j]-=(b-a)*h
            assert abs(np.vdot(v,v).real-gate["original_two_return_probability"])<5.1e-14
            for xy,ph in (("X",1),("Y",1j)):
                c=gate["ramsey_exit_1_2"][xy];keep=sum(c[-3:])
                assert sum(c)==2**38 and abs(keep/2**38-np.vdot(v,v).real)<3e-9
                expected=(abs(v[1]+ph.conjugate()*v[2])**2-abs(v[1]-ph.conjugate()*v[2])**2)/(2*np.vdot(v,v).real)
                assert abs((c[-3]-c[-2])/keep-expected)<.06
    for n,ring in supplements["moving_ring"].items():
        n=int(n)
        assert abs(ring["balanced_full_sweep_vacuum_log10_original_probability"]+n*math.log10(5832))<1e-10
        for armset in ring["labs"].values():
            for arm in armset.values():
                phases=[]
                for pt in arm["pilot_banks"]:
                    a,b,c=pt["input_minus_AA_BB_AB"]
                    s=math.sqrt(max(0,2*(2*c-a-b)/2**44))
                    assert abs(s-pt["setting"])<2e-12
                    phases.append(field(s))
                predicted=np.exp(1j*np.array(phases)).mean()
                measured=complex(*[(c[0]-c[1])/2**50 for c in
                                   (arm["wave_clock_original_XY"]["X"],arm["wave_clock_original_XY"]["Y"])])
                assert abs(predicted-measured)<4e-7
    return stats


def occupation(lap,h,record):
    n=len(h)
    assert max(h)-min(h)>1e-6
    i,j=lap.nonzero()
    edges=[(a,b) for a,b in zip(i,j,strict=True) if a<b]
    # Connected graph, each odd edge has a disjoint partner. The peripheral
    # fixed-space proof then reduces to the uniform projector and identity.
    assert len(edges)>2*int(max(lap.diagonal())) and record["each_edge_has_disjoint_partner"]
    for data in record["modes"].values():
        for lab in data["labs"].values():
            pre=lab["preparation_radius_counts"];post=lab["one_gate_radius_counts"]
            assert sum(pre)==2**30 and sum(post)+lab["one_gate_refused"]==2**30
            assert max(abs(np.array(pre)/sum(pre)-data["preparation_radial_weights"]))<.0002
            assert max(abs(np.array(post)/sum(post)-data["after_one_grant_radial_weights"]))<.0008
    if n!=12: return
    d=np.diag(np.exp(1j*field(np.sqrt(2)*h)))
    channel=np.zeros((n*n,n*n),complex)
    for i,j in edges:
        v=(np.eye(n)[i]-np.eye(n)[j])/math.sqrt(2)
        propagation=(np.eye(n)+(cmath.exp(1j*ANGLE)-1)*np.outer(v,v))@d
        channel+=np.kron(propagation.conjugate(),propagation)/len(edges)
    spec=np.sort(abs(linalg.eigvals(channel)))
    assert abs(spec[-1]-1)<2e-12 and abs(spec[-2]-record["finite_channel_second_modulus"])<2e-11
    assert record["inferred_density_distance_vs_uniform"]["100000"]<1e-6


def sorted_sweep(edges,p):
    """Direct chronological product, without a rotating interaction picture."""
    n=len(p); op=np.eye(n,dtype=complex); d=np.exp(1j*p)
    for a,b in edges:
        op=d[:,None]*op
        update=(np.exp(1j*ANGLE)-1)*(op[a]-op[b])/2
        op[a]+=update;op[b]-=update
    np.testing.assert_allclose(op.conj().T@op,np.eye(n),atol=3e-14)
    return op


def fixed_agenda(root,lap,h,board,data):
    n=len(h);i,j=lap.nonzero()
    edges=sorted((a,b) for a,b in zip(i,j,strict=True) if a<b)
    assert data["survived_after_each_edge"][0]==2**35 and data["survived_after_each_edge"][-1]==0
    assert len(data["survived_after_each_edge"])==len(edges)+1
    for lab,row in data["source_runs"].items():
        if lab=="ideal": ph=field(np.sqrt(2)*h); un=np.full(n,field(math.sqrt(2)/n))
        else:
            def observed(role):
                bank=board["labs"][lab][role+"_booking"]
                s=np.sqrt(np.clip((4*np.asarray(bank["ABminus"],float)-2*np.asarray(bank["AAminus"],float))/2**58,0,2))
                return field(s)
            ph,un=observed("source"),observed("uniform")
        mean=np.mean(un)
        gap=linalg.eigvals(sorted_sweep(edges,un-mean))
        origin=min(gap,key=lambda z:abs(z-1))
        cut0=np.max(np.angle(gap[abs(gap-origin)>1e-8]/origin)%(2*math.pi))-2*math.pi
        cap=len(edges)*max(abs(un-ph))
        assert 2*cap < -cut0 and abs(cap-row["source_phase_motion_cap"])<2e-10
        vals=linalg.eigvals(sorted_sweep(edges,ph-mean))
        phases=(np.angle(vals/origin)%(2*np.pi))-2*np.pi
        xs=sorted(x for x in phases if cut0+1e-9<x<-1e-9)
        lo=sorted(x for x in xs if x>=-cap-1e-10)
        np.testing.assert_allclose(xs,row["all_gap_phases"],atol=3e-10,rtol=0)
        np.testing.assert_allclose(lo,[s["phase"] for s in row["lowest_gap_modes"]],atol=3e-10,rtol=0)
        assert len(xs)-len(lo)==row["other_edge_count"]
        if n==240:
            assert len(lo)==4 and len(xs)-len(lo)==7
            assert min(abs(x/lo[0]-.25) for x in lo[1:])<.006
            assert min(abs(x/lo[0]-1/9) for x in lo[1:])>.05
        if lab!="ideal":
            for s in row["lowest_gap_modes"]:
                assert sum(s["fresh_mode_radius_counts"])==2**27
                assert all(sum(s[k])==2**27 for k in ("first_edge","other_edge"))


def check_archived_roots(pairs,cells,recorded):
    assert len(pairs)==12*cells
    areas=[]
    for phase,mod in pairs:
        width=2*math.asin(max(0,(1-mod)/(2*math.sqrt(mod))))
        areas.append((phase-width,phase+width))
    merged=[]
    for l,r in sorted(areas):
        if not merged or l>merged[-1][1]: merged.append([l,r,1])
        else:
            merged[-1][1]=max(merged[-1][1],r)
            merged[-1][2]+=1
    subset=[x for x in merged if x[1]<-1e-12]
    np.testing.assert_allclose(subset,recorded["isolated_below_edge_bands"],atol=2e-12,rtol=0)


def audit(root,quick):
    loc=root/BASE
    raw=json.loads((loc/"row_31/bulk_dispersion/results.json").read_text())
    med=json.loads((loc/"observer_metrology/mediated_exchange/RESULTS.json").read_text())
    occ=json.loads((loc/"row_31/bulk_dispersion/occupation.json").read_text())
    fixed=json.loads((loc/"row_31/bulk_dispersion/fixed_calendar.json").read_text())
    raw_roots=json.loads((loc/"row_31/bulk_dispersion/root_spectra.json").read_text())
    history=json.loads((loc/"row_31/bulk_dispersion/free_launch_history.json").read_text())
    assert history["former_full_primary_sha256"]=="03b1b2dabfcb0b65d9dc402d78951b340f2545bd8716d07c0181b81c5158c28d"
    previous=history["original_high_setting_by_cell_count"]["80"]
    alternative=history["alternate_960_site_replay_before_launch_calibration"]
    changes=sum(a!=b for lab in previous for xy in ("X","Y")
                for a,b in zip(previous[lab]["one_clock"][xy],alternative[lab]["one_clock"][xy],strict=True))
    assert changes==12
    native_gate(raw["local_gate"])
    out={"mediated":mediator(med),"boards":{}}
    for key,board in raw["boards"].items():
        cells=int(key);edges,lap=graph(root,cells);n=lap.shape[0]
        assert board["ports"]==n and board["seams"]==edges
        # Independent iteration of the actual published finite age and source.
        steps=board["age"];menu=30 if cells==1 else 8
        transition=(sparse.eye(n)-lap/(2*menu)).tocsr()
        v=np.zeros(n);v[0]=1.;h=np.zeros(n)
        for _ in range(steps): h+=v;v=transition@v
        h/=steps
        np.testing.assert_allclose(h,board["source_profile"],atol=2e-12,rtol=0)
        moments=high_launch_counts(lap,board)
        occupation(lap,h,occ[key])
        if key in fixed: fixed_agenda(root,lap,h,board,fixed[key])
        if n==12:
            # Replace the real source by the uniform control, retaining every
            # edge. A claimed negative clock pole would make this trial fail.
            sterile=classified(lap,np.full(n,1/n),edges,False)
            assert sterile["below"]==0 and sterile["own"]==0 and sterile["bands"]==[]
        census=classified(lap,h,edges,quick)
        recorded=board["all_roots"]
        check_archived_roots(raw_roots[key],cells,recorded)
        retained={1:(1,1,[1]),20:(4,4,[1,3]),80:(23,20,[1,3]),320:(90,80,[1,3])}
        expected=retained[cells]
        assert recorded["all_finite_roots"]==n
        assert (recorded["below_uniform"],recorded["own_width_below_uniform"],
                [b[2] for b in recorded["isolated_below_edge_bands"]])==expected
        if census:
            assert census["below"]==recorded["below_uniform"] and census["own"]==recorded["own_width_below_uniform"]
            assert census["bands"]==[x[2] for x in recorded["isolated_below_edge_bands"]],(key,census,recorded)
        by_lab={}
        for lab,value in board["labs"].items():
            free=[]
            for row in value["free_modes"]+value["separated_free"]:
                z,d=contrast(row["one_clock"]);expected=row["laplacian_q2"]/(2*edges)
                g=row["odd"]/row["gradient_starts"]
                assert abs(g-expected)<7*math.sqrt(max(1e-14,g)*(1-g)/row["gradient_starts"])+4e-11
                assert abs(z-(1+(cmath.exp(1j*ANGLE)-1)*expected))<=abs(z)*math.sin(d)
                free.append((cmath.phase(z),d,row["laplacian_q2"]))
            d0,e0,q0=free[1]
            rejection=[abs(w-d0*math.sqrt(q/q0))/(e+e0*math.sqrt(q/q0)) for w,e,q in free[2:]]
            off,do=contrast(value["uniform_edge_clock"])
            lines=[]
            for row in value["low_source_modes"]:
                z,d=contrast(row["one_clock"])
                delta=cmath.phase(z/off)
                assert abs(delta-row["phase"])<d+do
                lines.append((delta,d+do))
            ratios=[abs(lines[i][0]-lines[0][0]/((i+1)**2))/
                    (lines[i][1]+lines[0][1]/((i+1)**2)) for i in (1,2)]
            by_lab[lab]={"highest_linear_exclusion":round(max(rejection),3),
                         "quarter_ninth_halfwidths":[round(x,3) for x in ratios]}
        out["boards"][key]={"independent_census":census,"canonical_high_edge_moments":moments,"counts":by_lab}
    return out


if __name__=="__main__":
    p=argparse.ArgumentParser(__doc__)
    p.add_argument("root",type=Path)
    p.add_argument("--all-roots",action="store_true")
    args=p.parse_args()
    print(json.dumps(audit(args.root.resolve(),not args.all_roots),indent=2))
