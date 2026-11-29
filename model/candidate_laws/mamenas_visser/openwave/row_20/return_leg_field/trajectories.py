"""Individual remote-to-home paths and an independent first-passage distribution on home offers."""
import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu

from model.executable_model import cell, federation
from ..comparison_green.instrument import geometry, one_contact, schedule

HERE = Path(__file__).resolve().parent
N = 1024
SEEDS = (200901,200902)
EPSILON = math.sqrt(math.log(2*24/.01)/(2*N))
FREEZE = "9d5a0800b80fd4a49b3b01c7d200336672106536d4e997478ad1730eea76e2e7"


def equipment(board):
    menu = schedule(board)
    partners = np.broadcast_to(np.arange(board.n), (len(menu),board.n)).copy()
    for k,group in enumerate(menu):
        for i,j in group:
            if partners[k,i]!=i or partners[k,j]!=j:
                raise ArithmeticError("offer is not a matching")
            partners[k,i],partners[k,j] = j,i
    tick = partners[:,0]!=0
    assert int(tick.sum()) == int(board.degree[0])
    distances = geometry(board)
    depth = int(max(distances))
    radii = [1,2,3] if board.cells==1 else [depth//4,round(3*depth/8),2*(depth//4)]
    shells = [np.flatnonzero(distances==r) for r in radii]
    return partners,tick,radii,shells


def individual(rng, partners, tick, shell_targets):
    # Each path has independent scheduled offers, native joint sign/address
    # outcomes, a local home counter and a private random starting address.
    starts = np.concatenate([rng.choice(s,N) for s in shell_targets])
    num = len(starts)
    n = partners.shape[1]
    loc, clock, total = starts.copy(), np.zeros(num,int), np.zeros(num,int)
    end = np.full(num,-1)
    last_neighbour, last_sign = np.full(num,-1), np.zeros(num,int)
    ids = np.arange(num)
    examples = {k:[] for k in (0,N,2*N)}
    while len(ids):
        k = rng.integers(len(tick),size=len(ids))
        old = loc[ids]
        other = partners[k,old]
        coin = rng.integers(4,size=len(ids))
        sign = 1-2*(coin//2)
        new = np.where(coin%2!=0,other,old)
        loc[ids] = new
        clock[ids] += tick[k]
        total[ids] += 1
        if total[ids[0]]<=48:
            for sample in examples:
                idx = np.searchsorted(ids,sample)
                if idx>=len(ids) or ids[idx]!=sample or len(examples[sample])>=48:
                    continue
                offered = bool(tick[k[idx]])
                home_partner = int(partners[k[idx],0]) if offered else None
                source_on_pair = offered and old[idx] in (0, home_partner)
                home_sign = int(sign[idx]) if source_on_pair else (1 if offered else None)
                marker_pair_sign = int(sign[idx]) if old[idx]!=other[idx] else None
                examples[sample].append([int(k[idx]),int(old[idx]),int(new[idx]),marker_pair_sign,
                                         home_partner,home_sign,int(clock[sample])])
        arrived = new==0
        if np.any(arrived & ~tick[k]):
            raise ArithmeticError("home arrival without a local offer")
        end[ids[arrived]] = clock[ids[arrived]]
        last_neighbour[ids[arrived]] = old[arrived]
        last_sign[ids[arrived]] = sign[arrived]
        ids = ids[~arrived & (clock[ids]<4*n)]
    if not np.all((end>=1)|(clock==4*n)):
        raise ArithmeticError("incomplete original paths")
    cohorts=[]
    for j,s in enumerate(shell_targets):
        sel = slice(j*N,(j+1)*N)
        stops = end[sel]
        cuts = [n//4,n,4*n]
        hits = [int(np.sum((stops>0)&(stops<=h))) for h in cuts]
        cohorts.append({"shell_size":len(s),"starts":starts[sel].tolist(),"return_home_tick_or_timeout":stops.tolist(),
                        "total_matching_offers":total[sel].tolist(),"cdf_hits":hits,"timeouts":N-hits[-1],
                        "terminal_home_neighbour_or_minus_one":last_neighbour[sel].tolist(),
                        "terminal_swap_sign_or_zero":last_sign[sel].tolist(),
                        "completed_equal_cutoff":int(np.sum(stops==4*n)),
                        "restricted_mean_home_ticks":float(np.minimum(np.where(stops<0,4*n,stops),4*n).mean()),
                        "example_first_offers":examples[j*N]})
    return cohorts


def prediction(partners,tick,shell_targets):
    """A first-passage recursion, independent of individual paths and all voltage inputs."""
    size,n = partners.shape
    identity = sparse.eye(n,format="csr")
    matrices = []
    for choice in (False,True):
        F = sparse.csr_matrix((n,n))
        for k,j in enumerate(partners):
            if tick[k]!=choice: continue
            permutation = sparse.csr_matrix((np.ones(n),(np.arange(n),j)),shape=(n,n))
            F = F + (identity+permutation)/(2*size)
        matrices.append(F.tocsr())
    silent,visible=matrices
    # Terminal arrivals always occur on a counted offer. Eliminate any
    # number of preceding silent offers before advancing that counter once.
    if abs(silent[1:,0]).sum()!=0:
        raise ArithmeticError("a hidden home arrival is possible")
    idx=slice(1,None)
    S,H=silent[idx,idx],visible[idx,idx]
    I=sparse.eye(n-1,format="csr")
    A=I-S
    solve = splu(A.tocsc()).solve
    hit=visible[idx,0].toarray().ravel()
    p=np.zeros(n-1)
    cuts=(n//4,n,4*n)
    probs=[]
    restricted=np.zeros(n-1)
    residual=0.
    for k in range(1,cuts[-1]+1):
        restricted += 1-p
        rhs=H@p+hit
        nxt=solve(rhs)
        residual=max(residual,float(np.max(np.abs(A@nxt-rhs))))
        p=nxt
        if k in cuts:
            probs.append([float(np.mean(p[s-1])) for s in shell_targets])
    q=float(np.mean(tick))
    # q is independent of position. These are the unbounded expected
    # local offers at first absorption, computed without any voltage.
    operator=I-(S+H)
    mean=splu(operator.tocsc()).solve(np.full(n-1,q))
    mean_rel=float(max(abs(operator@mean-q))/q)
    if min(mean)<=0 or mean_rel>1e-7:
        raise ArithmeticError("unrestricted local-clock solver failed backward check")
    return [{"cdf_at_cuts":[v[j] for v in probs],"mean_censored_4n":float(restricted[s-1].mean()),
             "unrestricted_mean_home_ticks":float(mean[s-1].mean()),
             "unrestricted_mean_relative_residual":mean_rel,
             "cdf_roundoff_allowance":4*n*(residual+40*np.finfo(float).eps)/q}
            for j,s in enumerate(shell_targets)]


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--write",action="store_true")
    args=ap.parse_args()
    dpath=HERE/"TRAJECTORIES.md"
    prefix=dpath.read_bytes().split(b"\n## Results\n",1)[0]
    if hashlib.sha256(prefix).hexdigest()!=FREEZE:
        raise ValueError("changed trajectory protocol")
    if not np.array_equal(one_contact((0,1),1,0,"retained"),[[0,.25,.25,0],[0,.25,.25,0]]):
        raise ValueError("native sign and retained-sector outcomes changed")
    rngs = [np.random.default_rng(s) for s in SEEDS]
    runs=[]
    for board in [cell(),*(federation(i) for i in range(3))]:
        partner,tick,radii,shells=equipment(board)
        paths=[individual(rng,partner,tick,shells) for rng in rngs]
        calc=prediction(partner,tick,shells)
        for h,by_shell in enumerate(calc):
            for lab in paths:
                c=lab[h]
                observed=np.array(c["cdf_hits"])/N
                difference=float(max(abs(observed-by_shell["cdf_at_cuts"])))
                censored=abs(c["restricted_mean_home_ticks"]-by_shell["mean_censored_4n"])
                if difference>EPSILON or censored>4*board.n*EPSILON:
                    raise ArithmeticError("path and timing populations disagree")
                c["max_cdf_difference"]=difference
        runs.append({"cells":board.cells,"ports":board.n,"radii":radii,"matching_count":len(tick),
                     "home_offer_matching_count":int(tick.sum()),"cuts":[board.n//4,board.n,4*board.n],
                     "prediction":calc,"labs":paths})
    # Read historical means only after all trajectories and forecasts exist.
    prior=HERE.parent/"return_rod/results.json"
    old=json.loads(prior.read_bytes())["boards"]
    for board in runs:
        for r,calc in zip(board["radii"], board["prediction"],strict=True):
            rows=old[str(board["cells"])]["shells"][str(r)]["target_outward_return_half_lo_hi"]
            actual=sum(v[2] for v in rows)/len(rows)
            calc["archived_mean_inward_ticks"]=actual
            if abs(actual-calc["unrestricted_mean_home_ticks"])>1e-6*max(1,actual):
                raise ArithmeticError("archived inward times and independent home clock disagree")
    def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
    carrier=HERE.parents[5]/"model/executable_model"
    inputs=[Path(__file__),prior,HERE.parent/"comparison_green/instrument.py",HERE.parent/"experiment.py",
            HERE.parents[2]/"candidate.py",carrier/"carrier.py",
            *(carrier/"carriers"/f"FEDERATION_LEVEL{level}.npz" for level in range(3))]
    result={"schema":"mv20.individual_inward_clocks.v1","frozen_protocol_sha256":FREEZE,
            "sources_sha256":{str(p.relative_to(HERE.parents[5])):digest(p) for p in inputs},
            "n_per_lab_shell":N,"seeds":list(SEEDS),"cdf_family_99_radius":EPSILON,
            "timeout_mark":-1,"trace_columns":["matching","marker_before","marker_after","marker_pair_sign",
                 "home_partner","home_cross_sign","home_clock_after_offer"],"boards":runs}
    target=HERE/"trajectories.json"
    data=json.dumps(result,separators=(",",":"),allow_nan=False)+"\n"
    if args.write: target.write_text(data)
    elif target.read_text()!=data:raise ValueError("trajectory replay differs")
    else:print("reproduced trajectories.json")


if __name__=="__main__":
    main()
