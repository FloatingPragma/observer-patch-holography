"""Independent physical and spectral countercheck. Python, NumPy and SciPy only.
Run from a checkout with 'python path/to/audit_check.py .'.
"""
import gzip
import hashlib
import itertools
import json
import math
import os
from pathlib import Path
import sys

for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","VECLIB_MAXIMUM_THREADS"):
    os.environ[key]="1"
import numpy as np
from scipy import fft,integrate,linalg,sparse,special
from scipy.sparse.linalg import eigsh
from scipy.spatial.transform import Rotation

BETA=np.pi/5
GOLD=(1+np.sqrt(5))/2
BUTTON=2**51
LABS=("311941","311957")
LOG=math.log(2*2**20/.01)
NATIVE="model/candidate_laws/mamenas_visser/openwave/row_31"


def close(x,y,tol=1e-9):
    if not np.allclose(x,y,atol=tol,rtol=0):
        raise AssertionError(f"independent measurement differs by {np.max(np.abs(np.asarray(x)-np.asarray(y)))}")


def phase(s):
    # Adjacent unnormalised icosahedral vertices have norm² = phi+2 and dot product phi.
    return BETA*GOLD*s*np.sqrt(1+s*s/4)/2


def clock(pr,hand=-1):
    n=len(pr)
    angles=hand*phase(np.sqrt(2)*pr)
    angles[[0,-1]]+=BETA/2
    plate=sparse.diags(np.exp(.5j*angles),format="csr")
    U=plate
    for start,angle in [(0,BETA/2),(1,BETA),(0,BETA/2)]:
        a=np.arange(start,n-1,2);b=a+1
        rows=np.r_[a,b,a,b];cols=np.r_[a,b,b,a]
        H=sparse.csr_matrix((np.r_[np.ones(2*len(a)),-np.ones(2*len(a))],(rows,cols)),shape=(n,n))/2
        U=(sparse.eye(n)+np.expm1(1j*angle)*H)@U
    return (plate@U).toarray()


def huge_green(B,dim,rr):
    """Adaptive independent finite Dirichlet heat integral on selected real pickup radii.
    Before the boundary diffusion scale, integrate lattice heat using its Fourier
    variable v=2 sqrt(t) sin(k/2); afterwards use a fresh ordinary sine expansion.
    """
    r=np.asarray(rr);x,w=np.polynomial.legendre.leggauss(64);v=4.5*(1+x);w=4.5*w*np.exp(-v*v)
    def integral(u):
        t=math.exp(u)
        if t<B*B/100:
            if t<1e5:
                k0=special.ive(0,2*t)
                cross=special.ive(r,2*t)
            else:
                f=v/(2*math.sqrt(t))
                cooked=w/np.sqrt(1-f*f)/(np.pi*math.sqrt(t))
                k0=cooked.sum();cross=np.cos(2*r[:,None]*np.arcsin(f))@cooked
            local=np.ones(len(r))*k0
        else:
            m=np.arange(1,150);theta=np.pi*m/(2*B)
            weight=np.exp(-t*(2*np.sin(theta/2))**2)/B
            source=np.sin(np.pi*m/2);receive=np.sin(np.pi*m[:,None]/2+theta[:,None]*r)
            k0=np.dot(weight,source**2)
            cross=(weight*source)@receive;local=weight@(receive**2)
        return t*k0**(dim-1)*np.r_[cross,local]
    cut=math.log(B*B/100)
    total,error=integrate.quad_vec(integral,-33,math.log(B*B)+3.5,points=[math.log(1e5),cut],
                                  epsabs=8e-13,epsrel=6e-13)
    a,b=np.split(total,2);return a/b,1/(12*b),12*a,float(error)


def finite_cube(B):
    # Independent full Dirichlet cube, used for both axes and full angular comparison.
    n=2*B-1;lam=4*np.sin(np.arange(1,n+1)*np.pi/(4*B))**2
    s=np.zeros((n,)*3);s[(B-1,)*3]=1
    return fft.idstn(fft.dstn(s,type=1,norm="ortho")/(lam[:,None,None]+lam[None,:,None]+lam[None,None,:]),type=1,norm="ortho")


def qdiv(a,b,da,db):
    vals=[(a+i*da)/(b+j*db) for i in (-1,1) for j in (-1,1)]
    return min(vals),max(vals)


def signed_gate(angle,active=True):
    basis=np.eye(3);A,B,M=basis
    Q=np.eye(9)[:,[1,7,2]]
    F=np.eye(9).reshape(3,3,9).swapaxes(0,1).reshape(9,9)
    def projector(sign):return (np.eye(9)+sign*F)/2
    alpha=angle/2 if active else 0.
    c,z=math.cos(alpha),math.sin(alpha)
    T=np.array([[c,-z,0],[z,c,0],[0,0,1]])
    def mark(q):return np.diag([1,1,np.exp(1j*q)])
    input=np.kron(basis,mark(np.pi/2))@Q
    tail=np.kron(T,T)@projector(-1)@input
    correct=np.kron(mark(angle/2),mark(angle/2-np.pi/2))
    words={"positive_first_stop":projector(1)@input}
    def observe(anchor,sign,j):
        incoming=np.kron(basis,anchor[:,None]);read=np.kron(basis,basis[j][None,:])
        return read@projector(sign)@incoming
    for i,j,k,l in itertools.product((1,-1),range(3),(1,-1),range(3)):
        words[f"{i},{j};{k},{l}"]=correct@np.kron(observe(B,i,j),observe(A,k,l))@tail
    selected=words["-1,1;-1,0"];gate=8*Q.T@selected
    close(sum(t.conj().T@t for t in words.values()),basis,4e-14)
    close(selected,Q@gate/8,4e-14)
    if active:
        odd=np.array([0,1,-1])/math.sqrt(2)
        close(gate,basis+np.expm1(1j*angle)*np.outer(odd,odd),3e-14)
    return {k:float(np.vdot(t[:,1],t[:,1]).real) for k,t in words.items()},gate


def calibration(raw):
    for lab,station in raw["contact_calibration"].items():
        errors={k:0. for k in ("1","2","boundary_quarter")}
        for edge,arms in station["cartridges"].items():
            for key,target in (("1",BETA/2),("2",BETA),("boundary_quarter",BETA/4)):
                record=arms[key]
                trials=2**51 if key=="boundary_quarter" else 2**60
                for axis in ("X","Y"):
                    yes,no,miss=record[axis];assert yes+no+miss==trials
                    if key!="boundary_quarter":
                        assert abs((yes+no)/trials-1/64)<5e-8
                yes,no,_=record["Y"];m=2*yes/(yes+no)-1
                sig=math.sqrt(2*LOG/(yes+no))
                lo,hi=map(math.asin,[m-sig,m+sig]);assert lo<target<hi
                errors[key]=max(errors[key],target-lo,hi-target)
                if key!="boundary_quarter":
                    words,g=signed_gate(target)
                    expected=np.array([words[k] for k in station["word_labels"]]);obs=np.array(record["left_words"])
                    assert int(obs.sum())==2**26
                    assert max(abs(obs/obs.sum()-expected))<math.sqrt(LOG/(2*obs.sum()))
        close(list(errors.values()),[station[k] for k in ("half_angle_error","full_angle_error","boundary_error")],1e-13)
    _,a=signed_gate(BETA);_,changed=signed_gate(BETA,False)
    assert np.linalg.norm(a-changed)>.25


def check_radial(root):
    pt=root/NATIVE/"coulomb_spectrum"
    pub=json.loads((pt/"RESULTS.json").read_bytes());rr=(pt/"RECORDS.json.gz").read_bytes()
    assert pub["records_sha256"]==hashlib.sha256(rr).hexdigest()
    raw=json.loads(gzip.decompress(rr));assert len(pub["rows"])==36
    calibration(raw)
    for B in (32768,2**20):
        for dim in (2,3):
            R=np.array([1,16,256,478])
            h,esc,vis,err=huge_green(B,dim,R)
            assert err<1e-10
            data=raw["source"][f"{B}/{dim}/0"]
            close(h,np.asarray(data["hit_probability"])[R-1],8e-11)
            close(esc,np.asarray(data["escape_probability"])[R-1],8e-11)
            close(vis,np.asarray(data["expected_visits"])[R-1],1e-9)
    for B in (29,59):
        G=finite_cube(B);c=B-1
        close(12*G[B:,c,c],raw["source"][f"{B}/3/0"]["expected_visits"],3e-11)
    within={};max_error=0.;root_count=0
    for name,entry in pub["rows"].items():
        r,B,dim,q=map(int,name.split("/"));n=r-1
        src=raw["source"][f"{B}/{dim}/{q}"];h=np.array(src["hit_probability"])
        for who,table in [("ideal",entry["ideal"]),*entry["stations"].items()]:
            p=h[:n]/2**q
            if who!="ideal":
                banks=src["stations"][who]
                aa,ab=np.asarray(banks["AAminus"]),np.asarray(banks["ABminus"])
                assert banks["BBminus"]==0
                observed=(2*ab-aa)/BUTTON
                p=np.sqrt(np.clip(observed[:n],0,1))
                expected=h/2**q
                assert np.max(abs(aa/BUTTON-expected*(1-expected)))<math.sqrt(LOG/(2*BUTTON))
                assert np.max(abs(ab/BUTTON-expected/2))<math.sqrt(LOG/(2*BUTTON))
                source_y=2*np.array(banks["source_half_Yplus"][:n])/BUTTON-1
                actual=-phase(np.sqrt(2)*p)/2
                margin=math.sqrt(2*LOG/BUTTON)
                lo=np.arcsin(source_y-margin);hi=np.arcsin(source_y+margin)
                assert np.all((lo<=actual)&(actual<=hi))
                phase_width=max(np.max(actual-lo),np.max(hi-actual))
                cal=raw["contact_calibration"][who]
                total_width=2*phase_width+2*cal["half_angle_error"]+cal["full_angle_error"]+2*cal["boundary_error"]+table["residual"]
                close(total_width,table["interval_error"],2e-12)
                admissions=np.asarray(banks["first_hits"])
                for layer in banks["surviving_flag_after_each_fair_contact"]:
                    after=np.array(layer);assert np.all(after<=admissions)
                    assert np.max(abs(after-.5*admissions)/np.sqrt(np.maximum(1,admissions)))<4
                    admissions=after
            U=clock(p)
            E=linalg.eigh(U.imag,subset_by_index=(0,4),eigvals_only=True,driver="evr")
            E=np.arcsin(E);stored=np.array(table["phase"]);close(E,stored,9e-12)
            max_error=max(max_error,float(np.max(abs(E-stored))))
            a,b,c,d=E[:4]
            values=[b/a,c/a,d/a];m=table['ratios']
            close(values,m["bindings_relative_to_ground"],3e-9)
            close([(c-a)/(b-a),(c-b)/(b-a),(d-a)/(b-a)],
                  [m["transition_13_over_12"],m["transition_23_over_12"],m["transition_14_over_12"]],3e-9)
            if who!="ideal":
                gap=table["interval_error"];ranges=table["ranges"]
                close([qdiv(x,a,gap,gap) for x in (b,c,d)],ranges["bindings"],2e-8)
                close(qdiv(c-b,b-a,2*gap,2*gap),ranges["adjacent"],2e-8)
                within[name,who]=all(x>=.95*t and y<=1.05*t for (x,y),t in zip(ranges["bindings"],(.25,1/9,1/16)))
            if r==479 and B==2**20 and dim==3 and q==2:
                # Direct complex Schur with all eigenvalues, independent of the sine-ordering argument.
                Z,V=linalg.schur(U,output="complex")
                full=np.sort(np.angle(np.diag(Z)))
                close(full[:5],E,2e-12)
                assert max(abs(full))<math.pi/2
                root_count+=len(full)
                if who!="ideal":
                    wave=raw["direct_radial"][f"{name}/{who}"]
                    tape=wave["whole_originals_and_each_survivor"];assert len(tape)==717 and tape[0]==2**36 and tape[-1]==0
                    loc=wave["local_column"];assert len(loc["actual_interacting_edges"])==6
                    assert sum(loc["addresses_after_counted_period"])==loc["survivors"][-1]
                    close(loc["amplitude"],[U[3,3].real,U[3,3].imag])
                    weights,V=linalg.eigh(U.imag,subset_by_index=(0,3))
                    for j,stock in enumerate(wave["standing_modes"]):
                        x=V[:,j];indx=abs(x)>1e-7*np.max(abs(x))
                        assert np.count_nonzero(np.diff(np.sign(x[indx])))==j
                        assert sum(stock["fresh_positions"])==2**30
                        assert max(abs(np.array(stock["fresh_positions"])/2**30-x*x))<math.sqrt(LOG/(2*2**30))
                        assert max(abs(np.array(stock["odd_on_each_edge"])/2**36-np.diff(x)**2/2))<math.sqrt(LOG/(2*2**36))
    good=[k for k in pub["rows"] if all(within[k,s] for s in LABS)]
    assert good==["479/1048576/3/2"]
    for n in (28,58,118,238,478):
        e=linalg.eigvalsh(clock(np.zeros(n)).imag,subset_by_index=(0,0))[0]
        assert e>0
    ctr=json.loads((pt/"CONTROLS.json").read_bytes())
    for lab,summary in ctr["commissioned_source_plates"].items():
        data=raw["source"]["1048576/3/2"]["stations"][lab]
        s=np.sqrt(np.maximum(0,(4*np.array(data["ABminus"])-2*np.array(data["AAminus"]))/BUTTON))
        u=np.array([0,1,GOLD]);v=np.array([1,GOLD,0]);target=phase(s)
        h=target/(BETA*GOLD);half=np.sqrt(2*h*h/(1+np.sqrt(1+h*h)))
        for strength,goal in ((s,target),(half,target/2)):
            axes=BETA*(strength[:,None]*(u+v)/4+strength[:,None]**2*np.cross(u,v)/8)
            native=Rotation.from_rotvec(axes).as_matrix()
            energies=np.max(np.angle(np.linalg.eigvals(native)),axis=1)
            close(energies,goal,summary["full_and_half_angles_within"])
        assert len(s)==summary["actual_ordered_native_cartridges"]==478
    total=0
    for row in ctr["folded_source"].values():
        for kind,rec in row["counts"].items():
            num=rec["complete_originals"];total+=num
            assert abs(rec["yes"]/num-rec["finite_probability"])<math.sqrt(math.log(2000)/(2*num))
    assert total==131072
    return max_error,root_count


def cubic_basis(R,odd,field):
    # One signed-coordinate quotient, derived by direct neighbor counting per representative.
    if odd:c=[(x,y,z) for x in range(1,R) for y in range(R) for z in range(y+1)]
    else:c=[(x,y,z) for x in range(R) for y in range(x+1) for z in range(y+1)]
    coord=np.asarray(c);index={e:i for i,e in enumerate(c)}
    mult=[]
    for x,y,z in c:
        combinations=(1 if y==z else 2) if odd else (1 if x==z else 3 if x==y or y==z else 6)
        mult.append((2**sum(v>0 for v in (x,y,z)))*combinations)
    mult=np.asarray(mult)
    rows=[];cols=[];data=[]
    for i,e in enumerate(c):
        for axis in range(3):
            for step in (-1,1):
                target=list(e);target[axis]+=step
                if max(map(abs,target))>=R or (odd and target[0]==0):continue
                sign=-1 if odd and target[0]<0 else 1
                x,y,z=map(abs,target)
                key=(x,max(y,z),min(y,z)) if odd else tuple(sorted((x,y,z),reverse=True))
                j=index[key];rows.append(i);cols.append(j);data.append(-sign*math.sqrt(mult[i]/mult[j]))
    L=6*sparse.eye(len(c))+sparse.csr_matrix((data,(rows,cols)),shape=(len(c),len(c)))
    close((L-L.T).data,0,2e-13)
    pickup=phase(np.sqrt(2)*field[tuple((coord+R-1).T)])
    return L.tocsr(),pickup,mult,index,coord


def check_cubic(root):
    fx=root/NATIVE/"three_coordinate_orbitals"/"RESULTS.json"
    hard=json.loads(fx.read_bytes());cq=hard["coincidence"]
    close(cq["single_gate_success"],1/5832,1e-14)
    close(cq["conditional_query_log10_acceptance"],-48*math.log10(5832),1e-11)
    assert cq['partial_swaps_per_local_query']==48 and cq["directly_observed_complete_queries"]==0
    for phase_target,bank in zip(cq["three_hand_phases"],cq["single_hand_counts"],strict=True):
        t=bank['starts_per_single_hand_quadrature']
        z=complex(2*bank['x_plus']/t-1,2*bank['y_plus']/t-1)
        assert abs(z-np.exp(1j*phase_target))<.001
    numbers={}
    for key,board in hard["boards"].items():
        R=int(key);G=finite_cube(R);c=R-1;voltage=G/G[c,c,c]
        capture=board["source"];n=capture["launches_per_orbit_per_station"]
        for r in capture["witness_readings"]:
            h=voltage[tuple(np.asarray(r["address"])+c)]
            close(h,r["first_hit"],1e-11)
            assert max(abs(np.array(r["hit_counts"])/n-h))<capture["hit_half_width"]
        for x in capture["through_absorption"]:
            assert x["hits"]+x["boundary_exits"]==x["starts"]
            assert x["hit_interval"][0]<=voltage[tuple(np.asarray(x["start"])+c)]<=x["hit_interval"][1]
        bases=[cubic_basis(R,o,voltage) for o in (False,True)]
        for title,angle in [('sharp',BETA),('balanced',np.pi/2)]:
            rec=board["exchanges"][title];levels=[];vectors=[]
            for (L,v,mu,address,xyz),name in zip(bases,("even","odd_x"),strict=True):
                H=angle*L/2-sparse.diags(v)
                # Deterministic general initial trial, not an archived eigenvector.
                x=np.arange(L.shape[0]);launch=np.sin(x+1)+.1*np.cos(x/9)
                e,w=eigsh(H,k=3,which="SA",v0=launch,tol=3e-10,ncv=32)
                close(e,rec["sectors"][name]["energies"][:3],2e-9)
                levels.append(e);vectors.append(w)
                for j,row in enumerate(rec["sectors"][name]["two_station_work"]):
                    for obs in row["stations"]:
                        n=obs['starts_each'];assert n==obs['odd']+obs['even']==obs['observed_position_total']
                        cost=(6*angle*obs["odd"]-obs['turn_sum'])/n
                        close(cost,obs['work'],1e-12)
                        assert abs(cost-e[j])<=row['family_half_width']
            even,odd=bases;origin=vectors[0][:,0]
            w=odd[4];ids=[even[3][tuple(sorted(v,reverse=True))] for v in w]
            moment=origin[ids]*w[:,0]*np.sqrt(odd[2]/even[2][ids])
            dip=abs(moment@vectors[1]);close(dip,rec["ground_to_odd_dipole_amplitudes_abs"][:3],1e-6)
            E0=levels[0][0];a,b=levels[1][:2];ratio=(b-E0)/(a-E0)
            close(ratio,rec['ground_to_second_odd_over_first_odd'],2e-8)
            numbers[f'{R}/{title}']=[round(ratio,9),*[round(x,7) for x in dip[:2]]]
    return numbers


def main():
    root=Path(sys.argv[1] if len(sys.argv)==2 else ".").resolve()
    maxerr,n=check_radial(root);cubes=check_cubic(root)
    print(f"Independent supports: 36 radial settings / two actual postings, {n} direct complex eigenphases, max phase difference {maxerr:.2g}.")
    print("Three-coordinate ratios and first two absolute dipoles:",json.dumps(cubes,sort_keys=True))
    print("Four local radial bindings pass the registered test. The supplied chart, source and clock remain material to upstream full credit.")


if __name__=="__main__":main()
