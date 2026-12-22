#!/usr/bin/env python3
"""Independent OW-17 reduction. Run with the repository root as the single path."""
import argparse
from itertools import product
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy.stats import beta

STUDY = Path("model/candidate_laws/mamenas_visser/openwave/row_17/material_daughters")
Q = np.eye(3)
WORDS = list(product(range(3), repeat=3))
PAIRS = ((0, 1), (0, 2), (1, 2))
RISK = 0.01 / 65536
N = 2**21


def check(value, description):
    if not value:
        raise ValueError(description)


def close(a, b, name, tolerance=3e-11):
    if not np.allclose(a, b, rtol=0, atol=tolerance):
        raise ValueError(name)


def sampled(count, total, prediction, label):
    if prediction in (0., 1.):
        check(count == total * prediction, label)
    elif total:
        radius = math.sqrt(math.log(2/RISK)/(2*total))
        check(abs(count/total - prediction) <= radius, label)


def permutation(dim):
    index = [j*dim+i for i,j in product(range(dim),repeat=2)]
    return np.eye(dim**2)[index]


def turn(axis, angle):
    unit = Q[axis]
    a,b,c = unit
    skew = np.array([[0,-c,b],[c,0,-a],[-b,a,0]])
    return np.eye(3)*math.cos(angle) + (1-math.cos(angle))*np.outer(unit,unit) + math.sin(angle)*skew


def logical_instrument(angle):
    """All terminal contractions including phase and the parked noncommuting alternative."""
    even = (np.eye(9)+permutation(3))/2
    operator = even
    stages = [np.trace(even).real/9]
    for axis in (0,1):
        change = np.kron(turn(axis, angle), Q)
        operator = change.T @ even @ change @ operator
        stages.append(float(np.linalg.norm(operator)**2/9))
    fourier = np.exp(-2j*np.pi*np.outer(range(3),range(3))/3)/math.sqrt(3)
    maps = {}
    for k,l in product(range(3),repeat=2):
        contracted = np.kron(fourier[k],fourier[l]) @ operator
        maps[f"{k}{l}"] = contracted.reshape(3,3).T/math.sqrt(3)
    return operator,stages,maps


def native_tests(law, carrier, d):
    board = carrier.federation(0)
    faces = {tuple(x) for x in d["geometry"]["six_faces"]}
    check(len(faces)==6 and faces <= set(board.faces()),"nuclear faces outside native carrier")
    check({(12,13,17),(18,19,20)} <= set(board.faces()), "resource donors are not faces")
    links = {(12,19),(13,19),(13,20),(13,21),(18,19),(19,20)}
    check(links <= set(board.seams), "source or readout misses physical neighbouring ports")
    check(d["geometry"]["target"]==13 and d["geometry"]["target_face"]==[12,13,17],"wrong target")
    check(d["geometry"]["initial_words"]==["110"]*2+["100"]*4,"different nuclear inventory")
    check(sum(map(int,"".join(d["geometry"]["initial_words"])))==8,"parent charge")
    # Independent signed cyclic charts wash out every off-diagonal matrix unit.
    rotations = [Q[:,np.roll([0,1,2],j)] @ np.diag([a,b,a*b])
                 for j in range(3) for a,b in product((-1,1),repeat=2)]
    for i,j in product(range(3),repeat=2):
        unit=np.outer(Q[i],Q[j])
        close(sum(u@unit@u.T for u in rotations)/12,(i==j)*Q/3,"booking chart tracial average")
    mixed=Q/3
    self_negative=np.trace(((np.eye(9)-permutation(3))/2)@np.kron(mixed,mixed)).real
    close(self_negative**2,1/9,"two independently prepared negative flags")
    identity = np.eye(6)
    E, O = identity[:,:3], identity[:,3:]
    ports = np.kron(E,O)
    opposite = np.kron(O,E)
    f = permutation(6)
    operators = law.pair_kraus(law.seam_kraus((1,8),0.))
    for sign in (1,-1):
        after = (np.eye(36)+sign*f) @ ports / 2
        maps = [k @ after for k in operators]
        close(maps[1],ports/2,"opposite-sector survivor memory")
        close(maps[2],sign*opposite@permutation(3)/2,"opposite-sector transported identity")
        close([np.linalg.norm(maps[j]) for j in (0,3)],0,"extra marked exit")
    native_gap = sorted(-np.angle(np.linalg.eigvals(sum(law.seam_kraus((7,6),math.sqrt(2)))[:3,:3])))
    # On the 27-dimensional target, the four bases bound determinant overlap for any density.
    tensor_words=list(product(range(3),repeat=3))
    epsilon=np.array([round(np.linalg.det(Q[list(w)]))/math.sqrt(6) for w in tensor_words])
    root=np.exp(2j*np.pi/3)
    axes=[Q]+[np.array([[root**(j*t*t+t*k) for k in range(3)]
                         for t in range(3)])/math.sqrt(3) for j in range(3)]
    collisions=np.diag([sum(w[i]==w[j] for i,j in PAIRS) for w in tensor_words])
    witness=np.zeros((27,27),complex)
    for u in axes:
        frame=np.kron(u,np.kron(u,u))
        witness+=frame@collisions@frame.conj().T
    correction=witness-3*(np.eye(27)-np.outer(epsilon,epsilon))
    check(min(np.linalg.eigvalsh(correction))>-3e-13,"spectral three-pair/four-basis determinant bound")
    for axis in range(3):
        u=turn(axis,.781)
        close(np.kron(u,np.kron(u,u))@epsilon,epsilon,"signed nuclear determinant is a scalar")
    jzero=[np.eye(3)-np.outer(v,v) for v in Q]
    close(sum(jzero),2*Q,"sum of Cartesian nonzero events on a spin-one vector")
    diagonal, stages, final = logical_instrument(math.pi)
    diag = np.zeros(9); diag[[0,4,8]]=1
    close(diagonal,np.diag(diag),"ideal three-sign sharp joint support")
    close(stages,[2/3,4/9,1/3],"cumulative admission under all three signs")
    for key,kraus in final.items():
        phase = np.exp(-2j*np.pi*sum(map(int,key))*np.arange(3)/3)
        close(kraus,np.diag(phase)/(3*math.sqrt(3)),"phase-preserving teleport on arbitrary target")
    return native_gap


def calibration(law, n):
    b = n["calibration"]
    for edge,prefix,name in (((1,9),"","posted_s"),((7,8),"outgoing_clock_","outgoing_clock_posted_s")):
        aa,bb,ab=b[prefix+"minus_AA_BB_AB"]
        posting=math.sqrt(max(0.,(4*ab-2*aa-2*bb)/2**44))
        close(posting,b[name],"contrast from independent minus counts")
        m=sum(law.seam_kraus(edge,posting))[:3,:3]
        angle=math.acos(float(np.clip((np.trace(m).real-1)/2,-1,1)))
        if not prefix:
            if b["eight_turn_angle"]:
                close(b["eight_turn_angle"],8*angle,"live accumulated rotation")
        else:
            close(angle,b["outgoing_first_triplet_gap"],"fundamental outgoing gap")
            for j,banks in b["clock_fundamental_XY_plus_minus"].items():
                for bank,phase in zip(banks,(math.cos(int(j)*angle),math.sin(int(j)*angle))):
                    check(sum(bank)==N,"Ramsey denominator")
                    sampled(bank[0],N,(1+phase)/2,"outgoing independent Ramsey record")
    return b["eight_turn_angle"]


def raw_cdf(t, weight, linked):
    if not linked:
        return weight*(1-(17/18)**t)
    n=t-32
    return weight*sum(math.comb(h-1,2)*(1/9)**3*(8/9)**(h-3)*(1-(17/18)**(n-h))
                      for h in range(3,n))


def ready_walk(bank,originals,cross,weight):
    current=originals
    checks=iter(bank["self_signs_until_ready"])
    for pos,neg in bank["link_cross_signs"]:
        check(next(checks)[3]==current==pos+neg,"originals at prepared sign")
        current=pos
    if bank["nine_fourier_bins"]:
        tags=bank["nine_fourier_bins"]
        check(sum(tags)==current,"all nine terminal tags")
        pending=np.array([tags[int(k[0])*3+int(k[1])] for k in bank["keys"]])
    else:
        pending=np.array([current])
    check(int(pending.sum())==bank["enrolled_cross"],"retained Fourier admissions")
    totals=0*pending
    active=np.array([row["swap"] for row in cross],dtype=bool)
    for t,record in enumerate(bank["cross_sign_exit_by_attempt_and_key"],1):
        counts=np.asarray(record)
        check(next(checks)[3]==int(pending.sum()),"ready denominator on each booked crossing")
        close(counts.sum(axis=1),pending,"missing sign or survivor")
        arrivals=counts[:,active].sum(axis=1)
        pending-=arrivals;totals+=arrivals
        if str(t) in bank["stops"]:
            s=bank["stops"][str(t)]
            check(sum(totals)==s["first_hits"]==originals-s["right_censored_originals"],"first-ever arrivals")
            check(sum(pending)==s["still_waiting_after_link"],"pending within accepted cohort")
            sampled(int(sum(totals)),originals,weight*(1-2**-t),"ready-opportunity distribution")
    check(next(checks,None) is None,"unconsumed readiness bank")
    close(totals,bank["first_hits_by_key"],"cumulative disjoint Fourier exits")
    return int(totals.sum())


def upper(k,n):
    if k==n: return 1.
    return -math.expm1(math.log(RISK)/n) if k==0 else float(beta.ppf(1-RISK,k+1,n-k))


def determinant(counts):
    check(counts.shape==(4,27),"missing determinant basis or triple")
    excess=0.
    for row in counts:
        for i,j in PAIRS:
            k=sum(int(v) for v,word in zip(row,WORDS) if word[i]==word[j])
            excess+=upper(k,int(row.sum()))
    return max(0.,1-excess/3)


def terminal(t,hits):
    check(t["original_first_hits"]==hits,"charge exit count")
    for sign,read in t["rotor_bins_by_field_orientation_parent_daughter_charged_neutral"].items():
        close(read,np.array([6,9,-3,0])*int(sign),"oriented compensated material charge")
    if not hits:
        check(not t["terminals"] and not t["spectator_readings"],"reading on nonexistent daughter")
        return None
    counts=np.zeros((4,27),int)
    for key,b in t["terminals"].items():
        counts+=np.asarray(b["joint_nuclear_tags_by_basis_field_orientation"]).sum(axis=1)
        if key!="bare":close(sum(b["C_and_B_axial_clock_gaps"]),0,"opposite clock rays")
    check(counts.sum()==hits,"all reacted parents in tomography")
    f=determinant(counts)
    close(f,t["nuclear_witness"]["lower_determinant_fidelity_99"],"raw all-original target fidelity")
    joint=f
    for spectator in t["spectator_readings"]:
        table=np.array(spectator["counts_by_basis"])
        check(table.sum()==hits,"one reading per spectator and reacted nucleus")
        sf=determinant(table)
        close(sf,spectator["witness"]["lower_determinant_fidelity_99"],"raw spectator fidelity")
        joint-=1-sf
    return [f,max(0.,joint)]


def spin_check(spin,arrivals):
    m=np.array([sum(w)-3 for w in WORDS])
    results={}
    for source,bank in spin["sources"].items():
        bins=np.array(bank["six_faces_by_axis_and_ordered_27_triplet_tags"])
        check(bins.shape==(3,6,27),"three axes on six detector faces")
        check(not np.any(bins[:,[0,1,3,4,5]][:,:,m!=0]),"spectator carried angular momentum")
        analytic=np.column_stack([bins[:,2,:][:,m==k].sum(axis=1) for k in range(-3,4)])
        close(analytic,bank["total_M_minus3_through_plus3"],"18-register nuclear projection")
        samples=analytic.sum(axis=1)
        close(bins.sum(axis=2),np.repeat(samples[:,None],6,axis=1),"all six spin face denominators")
        check(sum(samples)==(arrivals if source=="actual_first_daughters" else N),"spin source cohort")
        nz=samples-analytic[:,3]
        close(nz,bank["nonzero_M_xyz"],"spin projections after diagonal chart")
        limit=min(1.,sum(upper(int(k),int(n)) for k,n in zip(nz,samples))/2)
        close(limit,bank["upper_spin_one_population_99"],"three-axis spin-one upper")
        if source=="planted_spin_one_daughter":
            close(nz,[samples[0],samples[1],0],"spin-positive planted detector")
        else:
            close(nz,[0,0,0],"determinant common-rotation control")
        results[source]={"nonzero":int(sum(nz)),"total":int(sum(samples)),"upper_spin_one":limit}
    return results


def downstream(bank,gap):
    close(bank["native_angular_frequencies"],gap,"same-law downstream adjacent-level calibration")
    check(bank["ordered_native_edge"]==[19,18],"separate receiver lacks correct emitted donor")
    totals={}
    for key,record in bank["by_actual_emitted_Fourier_key"].items():
        counts=np.array(record["all_AB_source_receiver_level_bins"])
        n=record["initial_received"]
        check(int(counts.sum())==n,"all signed downstream energy outcomes")
        p=np.zeros((2,4,4))
        if key=="00":
            p[0,1,1]=1
        else:
            level=2 if key=="21" else 0
            p[:,1,level]=.25
            p[:,level,1]=.25
        for x,q in zip(counts.flat,p.flat):sampled(int(x),n,float(q),"unselected signed energy pair")
        k=int(counts[:,1,2].sum())
        check(k==record["positive_received_source_axial"],"deposited energy came from cooled emitter")
        totals[key]=[k,n]
    return totals


def two_catalogue_faces(lab,law):
    """Unnormalized amplitudes for every sign and color on both actual donors."""
    f=permutation(3)
    filters=[np.kron(Q,Q[j:j+1])@((np.eye(9)+sign*f)/2) for sign in (1,-1) for j in range(3)]
    for sector,edge in ((0,(7,0)),(1,(8,1))):
        e=np.eye(6)[:,sector*3:sector*3+3]
        embed=np.kron(e,e)
        for i,(sign,j) in enumerate(product((1,-1),range(3))):
            sign_map=(np.eye(36)+sign*permutation(6))@embed/2
            service=law.pair_kraus(law.seam_kraus(edge,0))
            after=[np.kron(e.T,e[:,j:j+1].T)@k@sign_map for k in service]
            check(sum(np.linalg.norm(x)>1e-13 for x in after)==1,"donor acquired on wrong sector")
            close(sum(after),filters[i],"native 36-dimensional compression")
    report={}
    words=(0,2,3,5)
    for label,receipt in lab.items():
        separated=[np.diag(np.eye(9)[w])*.5 for w in words]
        src=separated if label=="dephased" else [sum(separated)]
        current=receipt["original_pairs"]
        check(current==2**26==np.sum(receipt["donor_colour_bins_3x3"]),"fresh catalogue donor originals")
        survival=1.; observed=[]
        setting=((0,None),(1,None),(0,1),(0,2),(1,1),(1,2))
        for (s,h),stage in zip(setting,receipt["stages"],strict=True):
            check(stage["remaining_originals"]==current==stage["precheck_signs"][-1],"resource input and ready rows")
            check((s,h)==(stage["side"],stage["fresh_anchor"]),"resource source and receiver mismatch")
            if h is None:
                ops=filters
            else:
                insert=np.kron(Q,Q[:,h:h+1])
                ops=[op@insert for op in filters]
            branch=[[op@a if s==0 else a@op.T for a in src] for op in ops]
            weights=[sum(np.linalg.norm(v)**2 for v in bs) for bs in branch]
            close(sum(weights),1,"all native sign/colour outcomes")
            counts=stage["native_sign_and_return_colour"]
            check(sum(counts)==current,"unrecorded resource failure")
            for k,w in zip(counts,weights):sampled(k,current,float(w),"resource raw sign and returned colour")
            j=0 if h is None else h
            close(weights[j],stage["computed_grant"],"unconditional resource stage")
            check(stage["kept_bin"]==j,"resource kept an unregistered terminal")
            current=counts[j]; observed.append(current);survival*=weights[j]
            src=[v/math.sqrt(weights[j]) for v in branch[j]]
        close(survival,3/1024,"original two-catalogue-face probability")
        rho=sum(np.outer(v.ravel(),v.ravel()) for v in src)
        omega=Q.ravel()/math.sqrt(3)
        expected=np.diag(omega**2) if label=="dephased" else np.outer(omega,omega)
        close(rho,expected,"actual terminal donors on 19,20")
        close(omega@rho@omega,receipt["trace_pair_fidelity"],"diagnostic resource fidelity")
        check(current==receipt["resource_successes"]==receipt["nuclear_originals"],"resource survivors")
        check(2**26-current==receipt["rejected_before_six_face_enrollment"],"pre-nuclear failures")
        crossing=[{"swap":x} for x in (False,True,False,True)]
        hits=ready_walk(receipt["reaction_clock"],current,crossing,1/9)
        fidelity=terminal(receipt["joint_observations"],hits)[0]
        sampled(hits,2**26,(1-2**-8)/3072,"original pair to final nucleus")
        report[label]={"resource_success":current,"resource_originals":2**26,"first_reactions":hits,
                       "determinant_lower":fidelity}
    return report


def run(root,mutate):
    sys.path.insert(0,str(root.resolve()))
    from model.candidate_laws.mamenas_visser import candidate as law
    from model.executable_model import carrier
    path=root/STUDY
    primary=json.loads((path/"RESULTS.json").read_text())
    resource=json.loads((path/"RESOURCE.json").read_text())
    native_gap=native_tests(law,carrier,primary)
    check(primary["originals_per_cohort"]==N,"all launched nuclei")
    output={}
    for side,study in primary["stations"].items():
        per_side={};output[side]=per_side
        for name,row in study.items():
            native=row["native"];angle=calibration(law,native)
            if mutate and name=="coherent link":
                angle=0.  # Identical carrier, sectors, detector and booking. Park both calibrated kicks.
            _,stages,maps=logical_instrument(angle)
            close(stages,native["plus_chain"],"three measured signs require live internal rotations")
            linked=name in ("parked pulse","dephased link","coherent link")
            weights={k:float(np.linalg.norm(v)**2/3) for k,v in maps.items()}
            for k,w in weights.items():close(w,native["fourier_weights"][k],"all terminal Fourier probabilities")
            retained=("00","12","21")
            if linked:
                for k in retained:
                    m=maps[k];norm=np.linalg.norm(m)**2
                    f=(sum(abs(np.diag(m))**2) if name=="dephased link" else abs(np.trace(m))**2)/(3*norm)
                    close(f,native["face_fidelity_by_accepted_terminal"][k],"arbitrary-reference channel fidelity")
            elif name=="bare donor":close(native["face_fidelity_by_accepted_terminal"]["bare"],1/9,"unrelated carrier fidelity")
            weight=sum(weights[k] for k in retained) if linked else float(name=="bare donor")
            cross=native["cross_map"]
            admitted=ready_walk(row["ready_clock"],N,cross,weight)
            if name=="empty donor":
                same=row["ready_clock"]["cross_sign_exit_by_attempt_and_key"]
                check(all(x==same[0] for x in same[1:]),"same sterile stock was re-randomized")
            f=terminal(row["joint_terminal"],admitted)
            stops64=[]
            for key,speed in (("one_offer_per_tick",1),("two_offers_per_tick",2)):
                clock=row[key]
                for displayed,s in clock["stops"].items():
                    t=int(displayed)*speed
                    p=raw_cdf(t,weight,linked)
                    k=sum(clock["first_hits_each_offer"][:t])
                    check(k==s["first_hits"]==N-s["right_censored_originals"],"raw original first-hit census")
                    check(N==k+s["terminal_rejections"]+s["still_live_or_in_pulse_sequence"],"original clocks leaked stock")
                    sampled(k,N,p,"independent conditional waiting-time convolution")
                    close(p,row["original_expected_CDF"][str(t)],"original expected CDF from geometric trials")
                    if displayed=="64":stops64.append(k)
                if linked:check(sum(clock["first_hits_each_offer"][:35])==0,"contact before three ready turns and pulse delay")
            per_side[name]={"first_hits":admitted,"ready_source_weight":weight,
                            "lower_target_and_combined":f,"raw_stop64_each_display":stops64}
            if name=="coherent link":
                returns=row["returnable"]
                check(returns["actual_coherent_daughters_before_return"]==admitted,"return on a different resource")
                first=returns["ready_returns"][0]
                rebinned=np.array(first["from_eight_nine_by_sign_disposition"])
                back=int(rebinned[1,[1,3]].sum())
                check(back==first["nuclear_8_9"][0],"actual first reversed carriers")
                sampled(back,admitted,.5,"genuine material return")
                panel=row["nuclear_spin"]
                spin_in=ready_walk(panel["original_start_cohort"],N,cross,weight)
                spin=spin_check(panel,spin_in)
                neutral=row["downstream_neutral"]
                n=ready_walk(neutral["ready_clock_acquisition"],N,cross,weight)
                levels=downstream(neutral,native_gap)
                check(n==sum(z[1] for z in levels.values()),"downstream accounted independent starts")
                per_side[name].update({"new_spin_cohort":spin,"downstream":levels,"returns_to_eight":back,
                                       "downstream_gap":native_gap[2],"original_cohort":N,
                                       "independent_fundamental":native["calibration"]["outgoing_first_triplet_gap"]})
        per_side["resource"]=two_catalogue_faces(resource["stations"][side],law)
    return output


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    p.add_argument("--mutate",action="store_true")
    p.add_argument("--json",action="store_true")
    args=p.parse_args()
    try:
        results=run(args.root,args.mutate)
    except ValueError as exc:
        raise SystemExit(str(exc))
    if args.json:
        print(json.dumps(results,sort_keys=True,indent=2))
    else:
        print("PASS independent six-face source, native crossed maps, resource, clocks, spin and neutral receiver")
