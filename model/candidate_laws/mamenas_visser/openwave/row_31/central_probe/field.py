"""Native branched cone, and direct exposure of a mobile clock to aged source tags."""
import argparse
import json
import math
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.linalg import eigh
from scipy.sparse.csgraph import shortest_path
from scipy.sparse.linalg import spsolve
from scipy.stats import binom
from model.executable_model import carrier
from ...row_20.comparison_green.instrument import schedule as green_schedule
from .instrument import central_spin, make_layers, native_turn, number, pair, radial_path

HERE=Path(__file__).resolve().parent
AGES={1:512,20:8192,80:32768,320:131072}
PARK_SHOTS=2**32
DYN_SHOTS=2**20


def age_distribution(board):
    """Sum the exact finite-age polynomial by binomial thinning of idle offers."""
    count=len(board.seams)
    t=AGES[board.cells]
    degree=int(max(board.degree))
    p=degree/(2*count)
    active=sparse.eye(board.n,format="csr")-board.laplacian()/degree
    state=np.zeros(board.n)
    state[0]=1.
    integrated=np.zeros_like(state)
    j=0
    while True:
        weight=binom.sf(j,t,p)/(t*p)
        integrated+=weight*state
        tail=binom.sf(j+1,t,p)/p
        if tail<2e-15:
            break
        state=active@state
        j+=1
    assert abs(sum(integrated)-1)<3e-12 and np.min(integrated)>-1e-14
    return integrated,count,t,j,tail


def matched_age(board):
    """Apply the exact finite-age polynomial for the published matching menu.

    The uniform-repair generator is P=I-L/(2K). A residual in the Poisson
    solve contributes at most its norm to the resulting age mean, by the
    finite geometric sum. Chebyshev coefficients of P^t are binomial weights.
    """
    k=len(green_schedule(board))
    t=AGES[board.cells]
    lap=board.laplacian().tocsr()
    load=np.full(board.n,-1/board.n)
    load[0]+=1
    v=np.r_[spsolve(lap[:-1,:-1],load[:-1]),0.]
    v-=v.mean()
    residual=float(np.linalg.norm(lap@v-load))
    limit=min(t,math.ceil(math.sqrt(t*math.log(2e16))))
    weights=binom.pmf(t-np.arange(limit+1),2*t,.5)*2
    weights[0]/=2
    shift=sparse.eye(board.n,format="csr")-lap/k
    prev,cur=v,shift@v
    power=weights[0]*prev+weights[1]*cur
    for a in weights[2:]:
        prev,cur=cur,2*(shift@cur)-prev
        power+=a*cur
    h=1/board.n+(2*k/t)*(v-power)
    tail=2*binom.sf(t+limit,2*t,.5)
    error=residual + 2*k/t*float(np.linalg.norm(v))*tail
    assert abs(sum(h)-1)<1e-10 and min(h)>-1e-12 and error<1e-10
    return h,k,t,limit,error


def graph_stats(board, source_turn):
    distances=shortest_path(board.adjacency(),indices=[0,1],unweighted=True)
    domain=(distances[0]==distances[1]+1)
    result={}
    for radius in sorted(set(min(int(distances[0].max()),v) for v in (3,6,12))):
        vertices=np.flatnonzero(domain & (distances[0]<=radius))
        adj=board.adjacency()[vertices,:][:,vertices].toarray()
        degree=adj.sum(axis=1)
        edges=int(degree.sum()/2)
        hv,hu=eigh(np.diag(degree)-adj)
        # Every host seam is equally likely on each of K successive offers.
        # A positive return acts on one mark by (I+S_e)/2. The free one-sweep
        # amplitude follows directly by summing the independent seam offers.
        f=(hu*((1-hv/(2*edges))**edges))@hu.T
        root=int(np.where(vertices==1)[0][0])
        transport=f.astype(complex)
        transport[:,root]*=source_turn
        vals,vec=np.linalg.eig(transport)
        mask=abs(vals)>1e-10
        vals,vec=vals[mask],vec[:,mask]
        absphase=np.abs(np.angle(vals))
        ids=np.argsort(-absphase)
        peak=absphase[ids[0]]
        rads=distances[0,vertices]
        result[str(radius)]={"ports":vertices.tolist(),"host_edges":edges,"maximum_degree":int(max(degree)),
            "pole_phase_radius_rootmass_ipr":[[number(np.angle(vals[i])),number(abs(vals[i])),
                number(abs(vec[root,i])**2),number(sum(abs(vec[:,i])**4))] for i in ids],
            "signed_phase_targets_nearest_separation":{str(j):number(min(abs(np.angle(vals)+peak/j**2))) for j in (2,3)},
            "deepest_radial_weights":[number(sum(abs(vec[rads==r,ids[0]])**2)) for r in range(1,radius+1)],
            "source_removed_max_phase":0.0}
    return result


def host_layers(path):
    contacts,basis=make_layers(len(path)-1)
    a=np.eye(len(path)-1)
    for i,j in contacts:
        mean=(a[i]+a[j])/2
        a[i]=mean
        a[j]=mean
    return a,basis


def half_power_width(radius):
    # For an isolated geometric amplitude, the squared one-sided Fourier
    # transform falls to half maximum here. π flags failure to reach half
    # power on the whole principal circle.
    return math.acos(max(-1.,min(1.,1-(1-radius)**2/(2*radius))))


def green_exposure(board,path,matched):
    h,k,t,terms,tail=matched_age(board) if matched else age_distribution(board)
    source_edge=tuple(path[:2])
    _,blank,mark=central_spin(source_edge,math.sqrt(2))
    sites=path[1:]
    hold=set(path)
    gamma=[]; choices=[]; leakage=[]; raw=[]; fullcheck=[]
    for j in sites:
        # Every on-path service should affect just this one mobile address.
        other=min(q for q in board.neighbours[j] if q not in hold and q//12==j//12)
        e=(j,other);z,b,w=central_spin(e,math.sqrt(2));op,_=native_turn(e,math.sqrt(2))
        W=op[:3,:3];gamma.append(z);choices.append([int(j),int(other)])
        same=np.column_stack([blank,mark,mark.conj()])
        local=np.column_stack([b,w,w.conj()])
        adapter=local@same.conj().T
        np.testing.assert_allclose(adapter.conj().T@adapter,np.eye(3),atol=1e-12)
        aligned=adapter.conj().T@W@adapter
        assert np.linalg.norm(aligned@blank-blank)<1e-12 and np.linalg.norm(aligned@mark-z*mark)<1e-12
        rb=np.vdot(blank,W@blank); rw=np.vdot(mark,W@mark)
        raw.append(rw*rb.conjugate())
        leakage.append([number(1-abs(rb)**2),number(1-abs(rw)**2)])
        fullcheck.append(number(np.linalg.norm(aligned@mark-z*mark)))
    transported=np.array(gamma)
    rooms=np.array(sites)
    profile=h[rooms]
    uniform=np.full(len(sites),1/board.n)
    retained,basis=host_layers(path)
    banks={}
    for key,u in (("source",profile),("uniform",uniform)):
        # One independently aged marker and positive/negative native booking
        # per host address. Each marker activates a local W with probability u/2.
        g=1+u*(transported-1)/2
        op=basis.T@retained@(g[:,None]*basis)
        values,vectors=np.linalg.eig(op)
        allowed=abs(values)>1e-10
        values,vectors=values[allowed],basis@vectors[:,allowed]
        ids=np.argsort(np.angle(values))
        banks[key]={"parked_factors":list(map(pair,g)),
            "poles_phase_radius_firstsite_ipr":[[number(np.angle(values[i])),number(abs(values[i])),
              number(abs(vectors[0,i])**2),number(sum(abs(vectors[:,i])**4))] for i in ids]}
    gauge=np.angle(1+(transported[0]-1)/(2*board.n))
    relative=np.array([v[0]-gauge for v in banks["source"]["poles_phase_radius_firstsite_ipr"]])
    widths=np.array([half_power_width(v[1]) for v in banks["source"]["poles_phase_radius_firstsite_ipr"]])
    deep=float(min(relative))
    result={"age":t,"offered_menu_size":k,"series_terms":terms+1,
            "stationary_residual_plus_truncation_or_thinning_tail":float(tail),
            "mobile_ports":sites,"other_endpoint_each_receiver":choices,"tag_probability":list(map(number,profile)),
            "green_voltage":list(map(number,(profile-uniform)*t/(2*k))),
            "unadapted_contact_cross_factors":list(map(pair,raw)),"active_unadapted_leakage_blank_mark":leakage,
            "adapter_residual_max":max(fullcheck),"uniform_reference_phase":number(gauge),"exposures":banks,
            "source_poles_whose_attractive_offset_exceeds_own_half_power_width":
                np.flatnonzero(-relative>widths).tolist(),
            "deepest_offset_and_own_half_power_width":[number(deep),number(widths[np.argmin(relative)])],
            "held_phase_targets_and_closest_gap":{str(j):[number(deep/j**2),number(min(abs(relative-deep/j**2)))] for j in (2,3)}}
    result["lab"]={}
    factor=math.ceil((len(board.seams)/k)**2)
    pn=min(2**52,PARK_SHOTS*factor)
    dn=min(2**40,DYN_SHOTS*factor)
    for seed in (319103,319141):
        rng=np.random.default_rng(seed+board.cells)
        obs={}
        for key,u in (("source",profile),("uniform",uniform)):
            g=1+u*(transported-1)/2
            # Every parked trial returns the blank or circular mark under its
            # local adapter. The sign of the final path Pauli Y sees Im(g).
            obs[key]=[int(rng.binomial(pn,(1+gg.imag)/2)) for gg in g]
        signed_error=math.sqrt(2*math.log(2*2048/.01)/pn)
        gain=transported.imag
        observed=(np.array(obs["source"])-obs["uniform"])*2/pn
        decoded=t/k*observed/gain
        error=t/k*2*signed_error/abs(gain)
        result["lab"][str(seed)]={"parked_Yplus_by_source":obs,"shots_per_bank":pn,
            "inferred_voltages":list(map(number,decoded)),"simultaneous_99pct_halfwidths":list(map(number,error))}
        moving={}
        for key,u in (("source",profile),("uniform",uniform)):
            g=1+u*(transported-1)/2
            # This release is fixed by the innermost port, independent of the
            # computed field and its poles. Independent field histories keep
            # the diagonal of the mark density and multiply its coherences.
            v=np.eye(len(g),dtype=complex)[:,0]
            amp=v.copy()
            rho=np.outer(v,v.conj())
            data={}
            for tick in range(1,7):
                diagonal=rho.diagonal().copy()
                rho=g[:,None]*rho*g.conj()[None,:]
                np.fill_diagonal(rho,diagonal)
                rho=retained@rho@retained.T
                amp=retained@(g*amp)
                if tick not in (1,3,6):
                    continue
                admit=float(np.trace(rho).real)
                returned=float(rho[0,0].real)
                succ=(1+returned)/2
                banks={}
                for axis, val in (("X",amp[0].real),("Y",amp[0].imag)):
                    prob=np.array([(succ+val)/2,(succ-val)/2,(admit-returned)/2,(1-admit)/2])
                    assert min(prob)>-1e-12 and abs(sum(prob)-1)<1e-12
                    banks[axis]=rng.multinomial(dn,np.maximum(0,prob)/sum(np.maximum(0,prob))).tolist()
                pos=np.r_[np.maximum(0,rho.diagonal().real),1-admit]
                data[str(tick)]={"signed_return":pair(amp[0]),"terminal_mark_probability":number(admit),
                    "XY_plus_minus_wrong_address_refusal":banks,
                    "positions_then_refusal":rng.multinomial(dn,pos/sum(pos)).tolist()}
            moving[key]=data
        result["lab"][str(seed)]["mobile_impulse"]=moving
        result["lab"][str(seed)]["mobile_shots_per_bank"]=dn
    return result


def run():
    tables={}
    for br in (carrier.cell(),*(carrier.federation(i) for i in range(3))):
        route=radial_path(br);z,_,_=central_spin(route[:2],math.sqrt(2))
        entry={"branched_contact":graph_stats(br,z),"distributed_field":green_exposure(br,route,True)}
        if br.cells>1:
            entry["serial_schedule_control"]=green_exposure(br,route,False)
        tables[str(br.cells)]=entry
    return tables


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write",action="store_true")
    args=parser.parse_args()
    output=json.dumps(run(),indent=2)+"\n"; p=HERE/"field_records.json"
    if args.write:
        p.write_text(output)
    elif p.read_text()!=output:
        raise SystemExit("branched or distributed-source record differs")
    else:
        print("Branched central hosts, moving green-source clocks and parked readouts reproduced.")

