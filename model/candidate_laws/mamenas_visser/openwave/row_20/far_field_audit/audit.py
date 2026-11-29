"""Reconstruct field and timing checks from raw detector banks and edge arrays."""
import argparse
import ast
from functools import lru_cache
from hashlib import sha256
from itertools import product
import json
import math
from pathlib import Path

import numpy as np
from scipy import sparse, special
from scipy.sparse.csgraph import shortest_path
from scipy.sparse.linalg import splu, spsolve

HERE = Path(__file__).resolve().parent
SOURCES = HERE.parent/"comparison_green/results.json"
TIMES = HERE.parent/"return_rod/results.json"
CARRIER = HERE.parents[5]/"model/executable_model"
FAMILY = 16_384
TAIL = .005/FAMILY


def sub(a,b):
    return [a[0]-b[1],a[1]-b[0]]


def scale(a,t):
    return sorted([a[0]*t,a[1]*t])


def gain_divide(a,gain):
    q = [x/y for x,y in product(a,gain)]
    return [min(q),max(q)]


@lru_cache(maxsize=None)
def limits(k,n,method):
    if method=="binomial":
        lower = special.betaincinv(k,n-k+1,TAIL) if k else 0.
        upper = special.betainccinv(k+1,n-k,TAIL) if k<n else 1.
        return [float(lower),float(upper)]
    # Archived Bernstein bound with a simultaneous two-sided budget.
    f,ell=k/n,-math.log(TAIL)/n
    r=math.sqrt(2*ell)
    lo=(max(0., math.sqrt(r*r+4*max(0.,f-2*ell/3))-r)/2)**2
    hi=((math.sqrt(r*r+4*(f+2*ell/3))+r)/2)**2
    return [max(0.,lo-1e-14),min(1.,hi+1e-14)]


def bin_interval(counts,slot,method):
    return limits(counts[slot],sum(counts),method)


def measured_gain(lab,method):
    values = []
    for word in lab["native_clock_calibration"].values():
        a,b = word["X_dark_slot_1_by_tag"]
        values.append(sub(bin_interval(b,1,method),bin_interval(a,1,method)))
    return [min(v[0] for v in values),max(v[1] for v in values)]


def read_bank(bank,gain,weight,method):
    dark,ref,tag,ref_tag = [bin_interval(bank[arm][d],1,method)
                            for d in ("X","sector") for arm in ("source","uniform")]
    return {"clock":scale(gain_divide(sub(dark,ref),gain),weight),
            "sector":scale(sub(tag,ref_tag),weight),"source_dark":dark,
            "blank_dark":ref,"source_tag":tag,"blank_tag":ref_tag}


def source_shells(panel,original_distance,actual_distance,gain,weight,method):
    """Reuse banks by exact receiver membership, or weight the original vertex banks."""
    original = {frozenset(np.flatnonzero(original_distance==r)):f"shell_{r}"
                for r in range(max(original_distance)+1)}
    out = {}
    for r in range(max(actual_distance)+1):
        members = frozenset(np.flatnonzero(actual_distance==r))
        name = original.get(members)
        names = [name] if name is not None else [f"vertex_{x}" for x in sorted(members)]
        if any(n not in panel["reads"] for n in names):
            raise ValueError(f"source shell {r} lacks the needed receiver-resolved counts")
        reads = [read_bank(panel["reads"][n],gain,weight,method) for n in names]
        out[r] = {k:np.mean([v[k] for v in reads],axis=0).tolist() for k in reads[0]}
        out[r]["raw_banks"] = names
    return out


def edges_for(cells):
    if cells==1:
        # Read the actual literal array without importing model or experiment logic.
        for item in ast.parse((CARRIER/"carrier.py").read_text()).body:
            if isinstance(item,ast.Assign) and getattr(item.targets[0],"id",None)=="CELL_SEAMS":
                return sorted(ast.literal_eval(item.value))
        raise ValueError("missing cell incidence")
    level = (20,80,320).index(cells)
    with np.load(CARRIER/"carriers"/f"FEDERATION_LEVEL{level}.npz") as board:
        return sorted(tuple(sorted(map(int,e))) for e in board["edges"])


def board_matrices(cells):
    edges = edges_for(cells)
    n = 12*cells
    m = len(edges)
    a,b = np.array(edges).T
    idx = np.arange(m)
    incidence = sparse.csr_matrix((np.r_[np.ones(m),-np.ones(m)],(np.r_[a,b],np.r_[idx,idx])),shape=(n,m))
    lap = (incidence@incidence.T).tocsr()
    used = np.zeros(n,dtype=int)
    menus = []
    for u,v in edges:
        if cells==1:
            menus.append([(u,v)])
            continue
        bits = int(used[u] | used[v])
        color=0
        while bits & (1<<color):
            color+=1
        while len(menus)<=color:
            menus.append([])
        menus[color].append((u,v))
        used[u] |= 1<<color
        used[v] |= 1<<color
    k=len(menus)
    # Construct the stochastic transfer from the actual matchings independently of L.
    for menu in menus:
        assert len(set(q for e in menu for q in e))==2*len(menu)
    offers=[e for menu in menus for e in menu]
    assert len(offers)==m and set(offers)==set(edges)
    u,v=np.array(offers).T
    off=sparse.csr_matrix((np.full(2*m,.5/k),(np.r_[u,v],np.r_[v,u])),shape=(n,n))
    p=off+sparse.diags(1-np.asarray(off.sum(1)).ravel())
    difference=2*k*(sparse.eye(n)-p)-lap
    assert max(abs(difference.data),default=0.)<3e-14
    return lap,p.tocsr(),edges,k


def distance(lap,s):
    return shortest_path(abs(lap),method="D",directed=False,unweighted=True,indices=s).astype(int)


def direct_geometry(cells,s,age):
    lap,p,edges,k=board_matrices(cells)
    n=lap.shape[0]
    ds=distance(lap,s)
    keep=np.flatnonzero(np.arange(n)!=s)
    lu=splu(lap[keep,:][:,keep].tocsc())
    # Ground the actual source. Its Poisson row follows by conservation.
    stationary=np.zeros(n)
    stationary[keep]=lu.solve(np.full(n-1,-1/n))
    stationary-=stationary.mean()
    rho=np.full(n,-1/n)
    rho[s]+=1
    residual=np.linalg.norm(lap@stationary-rho)
    stationary_roundoff=32*np.finfo(float).eps*math.sqrt(n)*(1+2*max(lap.diagonal())*max(abs(stationary)))
    # For a zero-mean vector, variance <= (N-1)*diameter/2 times edge energy.
    # Diameter <= 2*source eccentricity. Convert an equation residual to
    # an absolute error, including working precision in each sparse row.
    stationary_cap=(n-1)*int(max(ds))*(residual+stationary_roundoff)+abs(stationary.mean())+1e-14
    # The normalized age integral equals G-P^T G; take the sparse
    # stochastic power on the signed Green column. The sup norm contracts.
    tail=stationary.copy()
    accumulated_roundoff=0.
    for t in range(age):
        mx=float(np.max(abs(tail)))
        if mx<1e-15:
            break
        accumulated_roundoff+=16*np.finfo(float).eps*mx
        tail=p@tail
    else:
        t=age
    true_tail_cap=max(abs(tail))+accumulated_roundoff
    finite=stationary-tail
    # Grounded-inverse diagonal for a unit source-sink pair, and row sums
    # for the mean time of return to the home observer.
    deg=int(lap[s,s])
    rods,back=np.zeros(n),np.zeros(n)
    back[keep]=lu.solve(np.full(n-1,2.*deg))
    for a in range(0,n-1,32):
        ix=np.arange(a,min(a+32,n-1))
        basis=np.zeros((n-1,len(ix)))
        basis[ix,np.arange(len(ix))]=1.
        sol=lu.solve(basis)
        rods[keep[ix]]=deg*n*sol[ix,np.arange(len(ix))]
    out=2*rods-back
    # A different, diagnostic preparation grounds every most distant site.
    free=np.flatnonzero(ds<max(ds))
    grounded=np.zeros(n)
    grounded[free]=spsolve(lap[free,:][:,free].tocsc(),(free==s).astype(float))
    cut=[]
    for r in range(max(ds)):
        boundary=[(i,j) if ds[i]<=r else (j,i) for i,j in edges if (ds[i]<=r)!=(ds[j]<=r)]
        total=sum(stationary[i]-stationary[j] for i,j in boundary)
        fraction=float(np.mean(ds<=r))
        gauss=1-fraction
        assert abs(total-gauss)<2e-11
        mean_drop=stationary[ds==r].mean()-stationary[ds==r+1].mean()
        cut.append([r,len(boundary),fraction,float(total),float(mean_drop-gauss/len(boundary))])
    shell=lambda values:{r:float(np.mean(values[ds==r])) for r in range(max(ds)+1)}
    inverse=np.zeros(n)
    inverse[keep]=1/rods[keep]
    mean_rod=shell(rods)
    degree_weight=lap.diagonal()/sum(lap.diagonal())
    uniform=np.full(n,1/n)
    x={"hop":{r:1/r for r in range(1,max(ds)+1)},"timed":shell(inverse),
       "inverse_mean":{r:1/v for r,v in mean_rod.items() if r}}
    return {"n":n,"k":k,"home_degree":deg,"ds":ds,"d0":distance(lap,0),"x":x,"out":out,"back":back,
            "rods":rods,"finite":finite,"stationary":stationary,"grounded":grounded,
            "shell_finite":shell(finite),"shell_grounded":shell(grounded),"shell_stationary":shell(stationary),
            "diagnostic":{"laplacian_residual_l2":float(residual),"stationary_abs_error_bound":float(stationary_cap),
                          "finite_age_tail_sup_plus_roundoff":float(true_tail_cap),
                          "finite_age_difference_including_stationary_error":float(true_tail_cap+stationary_cap),
                          "uniform_invariance_sup_discrepancy":float(max(abs(p@uniform-uniform))),
                          "degree_weight_distance_from_uniform_tv":float(sum(abs(degree_weight-uniform))/2),
                          "degree_distribution_one_offer_drift_tv":float(sum(abs(p@degree_weight-degree_weight))/2),
                          "finite_age_max_absolute":float(max(abs(tail))),"steps_evaluated":t,
                          "r_edges_fraction_enclosed_unit_flux_mean_gradient_minus_equal_edge_drop":cut}}


def contrast(a,b,c,w):
    # yhat = w*a + (1-w)*b. This difference is invariant under a common gauge.
    ca,cb=scale(a,-w),scale(b,w-1)
    return [c[0]+ca[0]+cb[0],c[1]+ca[1]+cb[1]]


def triple(reads,x,cal,r,field):
    a,b=cal
    w=(x[r]-x[b])/(x[a]-x[b])
    return contrast(reads[a][field],reads[b][field],reads[r][field],w)


def scalar_residual(values,x,cal,r):
    a,b=cal
    return values[r]-values[b]-(values[a]-values[b])*(x[r]-x[b])/(x[a]-x[b])


def measured_cell_dipole(raw, gain):
    """Both sources were run on the cell and observed on the same raw home-centered banks."""
    home, opposite = (raw["panels"][s] for s in ("0","3"))
    ds = distance(board_matrices(1)[0],0)
    weight = raw["ages"]/raw["colors_or_single_edges"]
    values = {}
    for r in range(4):
        arms = [panel["reads"][f"shell_{r}"]["source"] for panel in (home,opposite)]
        dark, tag = [sub(*(bin_interval(a[m],1,"binomial") for a in arms)) for m in ("X","sector")]
        values[r] = {"clock":scale(gain_divide(dark,gain),weight/2),"tag":scale(tag,weight/2)}
    flows=[]
    for r in range(3):
        totals=np.zeros(2)
        for h,o in zip(home["contacts"],opposite["contacts"],strict=True):
            assert h["edge"]==o["edge"]
            i,j=h["edge"]
            outward=int(ds[i]<=r)-int(ds[j]<=r)
            if not outward:
                continue
            currents=[]
            for arm in (h,o):
                bank=arm["source_blank_forward_backward_hold"][0]
                currents.append(sub(bin_interval(bank,0,"binomial"),bin_interval(bank,1,"binomial")))
            totals+=scale(sub(*currents),weight*outward)
        flows.append(totals.tolist())
    return {"home_shells":values,"cut_fluxes_99":flows,
            "hop_held_residual_99":triple(values,{1:1.,2:.5,3:1/3},(1,2),3,"clock")}


def run(only_source=None):
    field=json.loads(SOURCES.read_text())
    timing=json.loads(TIMES.read_text())
    report,reference={},{}
    for raw in field["labs"][0]["boards"]:
        cells=raw["cells"]
        for src in map(int,raw["panels"]):
            if only_source is None or only_source==src:
                reference[cells,src]=direct_geometry(cells,src,raw["ages"])
    for lab in field["labs"]:
        gains={m:measured_gain(lab,m) for m in ("archive","binomial")}
        counts=[]
        for bank in lab["comparison_sign_by_output_tags"].values():
            for word in ("(0, 1)","(1, 0)"):
                arr=np.asarray(bank[word]["retained"])
                assert arr[:,[0,3]].sum()==0
                signed=[limits(int(k),int(arr.sum()),"binomial") for k in arr[:,[1,2]].ravel()]
                assert all(lo<=.25<=hi for lo,hi in signed)
                counts.extend(abs(float(v/arr.sum())-.25) for v in arr[:,[1,2]].ravel())
        lab_data={"gain_99":gains,"max_sign_destination_frequency_error":max(counts),"boards":{}}
        lab_data["measured_cell_dipole"]=measured_cell_dipole(lab["boards"][0],gains["binomial"])
        report[str(lab["seed"])]=lab_data
        for raw in lab["boards"]:
            cells=raw["cells"]
            for src,panel in raw["panels"].items():
                src=int(src)
                if (cells,src) not in reference:
                    continue
                g=reference[cells,src]
                ds=g["ds"]
                assert g["k"]==raw["colors_or_single_edges"]
                weight=raw["ages"]/(2*g["k"])
                methods={m:source_shells(panel,g["d0"],ds,gains[m],weight,m) for m in gains}
                rec=methods["archive"]
                observed=methods["binomial"]
                checks=[]
                frozen=[]
                for r,v in rec.items():
                    if len(v["raw_banks"])==1:
                        reading=panel["reads"][v["raw_banks"][0]]
                        checks.extend(abs(a-b) for a,b in zip(v["clock"],reading["clock_99"]))
                        checks.extend(abs(a-b) for a,b in zip(v["sector"],reading["sector_99"]))
                        frozen.append(abs(reading["finite_prediction"]-g["shell_finite"][r]))
                    for d in ("clock","sector"):
                        assert observed[r][d][0]<=g["shell_finite"][r]<=observed[r][d][1]
                blank=[max(v["blank_dark"][0] for v in observed.values()),min(v["blank_dark"][1] for v in observed.values())]
                assert blank[0]<=blank[1]
                prior_timing=timing["boards"][str(cells)]["shells"] if src==0 else {}
                leg_error=[]
                for v in prior_timing.values():
                    for addr,h1,h2,lo,hi in v["target_outward_return_half_lo_hi"]:
                        leg_error.append(max(abs(h1-g["out"][addr]), abs(h2-g["back"][addr])))
                        assert lo<=g["rods"][addr]<=hi
                station={r:float(g["shell_stationary"][r]) for r in range(max(ds)+1)}
                one={"source_port":src,"opportunities":g["k"],"age":raw["ages"],"ports":g["n"],
                     "max_difference_from_archived_interval":max(checks,default=None),
                     "max_difference_from_archived_finite_prediction":max(frozen,default=None),
                     "max_one_way_difference_from_old_timing":max(leg_error,default=None),
                     "common_uniform_dark_interval":blank,"raw_bank_membership":{r:v["raw_banks"] for r,v in rec.items()},
                     "diagnostic":g["diagnostic"],"windows":{}}
                for label in ("near","far"):
                    a,b,held=panel[f"{label}_hop_fit"]["radii"]
                    cal=(a,b)
                    records={}
                    for kind,x in g["x"].items():
                        all_rows=[]
                        for r in range(1,max(ds)+1):
                            if r in cal:
                                continue
                            base=triple(observed,x,cal,r,"clock")
                            dark=scale(gain_divide(triple(observed,x,cal,r,"source_dark"),gains["binomial"]),weight)
                            tags=scale(triple(observed,x,cal,r,"source_tag"),weight)
                            all_rows.append([r,*dark,*tags])
                            if r==held:
                                records[kind]={"direct_clock_99":base,
                                               "conditional_common_blank_clock_99":dark,"common_blank_tag_99":tags,
                                               "historical_recipe":triple(rec,x,cal,r,"clock"),
                                               "finite_prediction_residual":scalar_residual(g["shell_finite"],x,cal,r),
                                               "stationary_prediction_residual":scalar_residual(station,x,cal,r),
                                               "outer_grounded_prediction_residual":scalar_residual(g["shell_grounded"],x,cal,r)}
                        records[kind]["all_noncalibration_shells_r_clock_lo_hi_tag_lo_hi"]=all_rows
                    one["windows"][label]={"calibrating":[a,b],"registered_held":held,
                                          "historical_origin_zero_hop":panel[f"{label}_hop_fit"]["held_minus_forecast"],
                                          "results":records}
                lab_data["boards"][f"{cells}_source_{src}"]=one
    files=[SOURCES,TIMES,CARRIER/"carrier.py",*(CARRIER/"carriers"/f"FEDERATION_LEVEL{i}.npz" for i in range(3))]
    return {"schema":"oph.mv.row20.far-field-audit.v1","sha256":{str(p.relative_to(HERE.parents[5])):sha256(p.read_bytes()).hexdigest() for p in files},"labs":report}


def canonical(obj):
    if isinstance(obj,dict):
        return {k:canonical(v) for k,v in obj.items()}
    if isinstance(obj,list):
        return [canonical(v) for v in obj]
    if isinstance(obj,(np.floating,float)):
        return round(float(obj),12) or 0.
    if isinstance(obj,np.integer):
        return int(obj)
    return obj


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    modes=cli.add_mutually_exclusive_group()
    modes.add_argument("--check",action="store_true")
    modes.add_argument("--write",action="store_true")
    modes.add_argument("--source",type=int,help="display corrected measured radial fits for this source")
    opts=cli.parse_args()
    path=HERE/"results.json"
    data=canonical(run(opts.source))
    if opts.check or opts.write:
        payload=json.dumps(data,indent=2,allow_nan=False)+"\n"
        if opts.write:
            path.write_text(payload)
        elif path.read_text()!=payload:
            raise SystemExit("audit receipt has changed")
        else:
            print("Independent field, clock and timing audit reproduced.")
        return
    keep={lab:{k:v["windows"]["far"]["results"]["hop"]["historical_recipe"] for k,v in vlab["boards"].items()
               if opts.source is None or opts.source==v["source_port"]} for lab,vlab in data["labs"].items()}
    if not any(keep.values()):
        cli.error("no raw acquisition was recorded for this source")
    print(json.dumps(keep,indent=2))


if __name__=="__main__":
    main()
