"""Time the marker's acknowledged return using only offers at the home port."""

from hashlib import sha256
from itertools import product
import json
import math
from pathlib import Path

import numpy as np
from scipy.sparse.linalg import splu, spsolve

from model.executable_model import cell, federation
from ...clock_readout import run_cli
from ..comparison_green.instrument import geometry, one_contact, schedule

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent/"comparison_green/results.json"
DESIGN_SHA = "620eb1cc3636ba86ce328ccf4c9351a1e6eb10d399ce7f05ffe5fa939007add6"
CUTS, SAMPLES, SEEDS = (16,32,64,128,256,512), 8192, (209381,209382)


def interval(lo, hi):
    """Enclose arithmetic and the receipt's twelve-decimal serialization."""
    pad = 8 * math.ulp(max(1., abs(lo), abs(hi)))
    return [math.floor((lo-pad)*10**12)/10**12, math.ceil((hi+pad)*10**12)/10**12]


def grounded_hit(lap, target, reward):
    """First passage for a constant expected tick reward, with absorbing target."""
    good = np.arange(lap.shape[0]) != target
    m = lap[good,:][:,good].tocsc()
    h = np.zeros(lap.shape[0])
    h[good] = spsolve(m,np.full(m.shape[0],reward))
    # If the residual is within a fraction e of the positive RHS, positivity
    # of the grounded inverse bounds the true h between h/(1+e) and h/(1-e).
    residual = max(abs(m@h[good] - reward))
    # Degree at most six here; allow rounding of each signed branch sum.
    roundoff = 32*np.finfo(float).eps*(2*abs(m.diagonal()).max()*h.max()+reward)
    rel = float((residual+roundoff)/reward)
    if min(h[good]) <= 0 or rel >= 1e-5:
        raise ArithmeticError("grounded first-passage solve uncertified")
    return h, rel


def time_board(board):
    d = geometry(board)
    far = [1,2,3] if board.cells==1 else [int(d.max())//4,round(3*int(d.max())/8),2*(int(d.max())//4)]
    cohorts = {"near":[1,2,3],"far":far}
    menu = schedule(board)
    degree = int(board.degree[0])
    if sum(any(0 in edge for edge in g) for g in menu) != degree:
        raise ValueError("local comparison cadence differs")
    lap = board.laplacian().tocsr()
    back, err_back = grounded_hit(lap,0,2*degree)
    source_factor = splu(lap[1:,1:].tocsc())
    shells = {}
    for radius in sorted(set(cohorts["near"]+cohorts["far"])):
        rows = []
        for target in np.flatnonzero(d==radius):
            target = int(target)
            out, err_out = grounded_hit(lap,target,2*degree)
            lo = .5*(out[0]/(1+err_out) + back[target]/(1+err_back))
            hi = .5*(out[0]/(1-err_out) + back[target]/(1-err_back))
            # Independent unit current applied only AFTER the two stopped
            # clock solves. Ground home, extract the real target response.
            rhs = np.zeros(board.n-1)
            rhs[target-1] = 1
            v = source_factor.solve(rhs)
            identity = float(v[target-1]*degree*board.n)
            if not lo <= identity <= hi:
                raise ArithmeticError("independent resistance check differs from timing")
            rows.append([target,float(out[0]),float(back[target]),*interval(lo,hi)])
        inv = interval(*(float(np.mean([1/r[i] for r in rows])) for i in (4,3)))
        shells[str(radius)] = {"target_outward_return_half_lo_hi":rows,
                               "mean_reciprocal_distance_interval":inv,
                               "mean_half_round_trip":float(np.mean([(r[1]+r[2])/2 for r in rows])),
                               "span_over_targets":[min(r[3] for r in rows),max(r[4] for r in rows)]}
    return {"ports":board.n,"menu_size":len(menu),"home_degree":degree,"cohorts":cohorts,"shells":shells}


def cell_clock(target, home=0):
    """Full stopped local-clock law, summing silent global offers before each local tick."""
    board = cell()
    n = board.n
    absorb = 2*n
    silent, tick = [np.zeros((absorb+1,absorb+1)) for _ in range(2)]
    for a,b in board.seams:
        update = tick if home in (a,b) else silent
        weight = 1/len(board.seams)
        update[absorb,absorb] += weight
        for ack,site in product((0,1),range(n)):
            destinations = ((site,.5),(b if site==a else a,.5)) if site in (a,b) else ((site,1.),)
            for loc,p in destinations:
                marked = ack or loc==target
                nxt = absorb if marked and loc==home else int(marked)*n+loc
                update[ack*n+site,nxt] += weight*p
    chain = np.linalg.solve(np.eye(absorb+1)-silent,tick)
    np.testing.assert_allclose(chain.sum(1),1,rtol=0,atol=3e-14)
    initial = np.eye(absorb+1)[home]
    cumulative = []
    for count in range(1,CUTS[-1]+1):
        initial = initial@chain
        if count in CUTS:
            cumulative.append(float(initial[-1]))
    expected = np.linalg.solve(np.eye(absorb)-chain[:-1,:-1],np.ones(absorb))[home]
    return {"local_bins":np.diff([0.,*cumulative,1.]).tolist(),"mean_full_home_ticks":float(expected)}


def local_trials(target, law_bins, rng):
    """Unconditional schedules, sign outcomes and committed location transfers at both ends."""
    edges = np.asarray(cell().seams)
    loc = np.zeros(SAMPLES,dtype=int)
    ticks = np.zeros_like(loc)
    seen = np.zeros(SAMPLES,dtype=bool)
    active = np.arange(SAMPLES)
    elapsed = np.full(SAMPLES,CUTS[-1]+1)
    contact_outcomes = np.zeros(4,dtype=int)
    unmarked_home_arrivals = 0
    while active.size:
        a,b = edges[rng.integers(len(edges),size=active.size)].T
        ticks[active] += (a==0)|(b==0)
        old = loc[active]
        on_edge = (old==a)|(old==b)
        # On unlike inputs the four (sharp SWAP sign, destination) pairs
        # are equiprobable. The least significant bit selects movement.
        joint = rng.integers(4,size=active.size)
        contact_outcomes += np.bincount(joint[on_edge],minlength=4)
        flip = on_edge & ((joint%2)==1)
        new = np.where(flip,np.where(old==a,b,a),old)
        loc[active] = new
        seen[active] |= new==target
        unmarked_home_arrivals += int(np.count_nonzero(seen[active] & (old!=0) & (new==0)))
        returned = seen[active] & (new==0)
        elapsed[active[returned]] = ticks[active[returned]]
        active = active[~returned & (ticks[active]<CUTS[-1])]
    counts = np.bincount(np.searchsorted(CUTS,elapsed),minlength=len(CUTS)+1)
    error = math.sqrt(math.log(2*256/.01)/(2*SAMPLES))
    if max(abs(counts/SAMPLES-law_bins)) > error:
        raise ArithmeticError("local trajectory sampler misses stopped-clock law")
    hist = np.bincount(elapsed,minlength=CUTS[-1]+2)
    primary_reached = int(sum(seen))
    # The acknowledgement-cut instrument sees the same markers. After an
    # accepted primary round trip it keeps recording using fresh future
    # bookings, until its own clock reaches the common cutoff. Jumping the
    # stream leaves every preregistered primary bank intact.
    continuation = np.random.Generator(rng.bit_generator.jumped())
    active = np.flatnonzero(ticks<CUTS[-1])
    while active.size:
        a,b = edges[continuation.integers(len(edges),size=active.size)].T
        old = loc[active]
        flip = ((old==a)|(old==b)) & (continuation.integers(2,size=active.size)==1)
        new = np.where(flip,np.where(old==a,b,a),old)
        seen[active] |= new==target
        unmarked_home_arrivals += int(np.count_nonzero(seen[active] & (old!=0) & (new==0)))
        loc[active] = new
        ticks[active] += (a==0)|(b==0)
        active = active[ticks[active]<CUTS[-1]]
    return {"cutoff_bin_counts_including_timeout":counts.tolist(),
            "contact_counts_plus_stay_plus_move_minus_stay_minus_move":contact_outcomes.tolist(),
            "exact_elapsed_histogram_timeout_last":hist.tolist(),"ever_at_target":primary_reached,
            "same_histories_with_acknowledgement_cut":{"accepted":0,"timeouts":SAMPLES,
                                                        "last_home_counter":int(min(ticks)),
                                                        "unmarked_home_arrivals_after_remote_visit":unmarked_home_arrivals,
                                                        "ever_at_target":int(sum(seen))},
            "simultaneous_bin_radius":error}


def compare(timing, board):
    published = board["panels"]["0"]
    result = {}
    for region,ds in timing["cohorts"].items():
        if published[region+"_hop_fit"]["radii"] != ds:
            raise ValueError("different enrollment from archived clock cohorts")
        xs = [timing["shells"][str(i)]["mean_reciprocal_distance_interval"] for i in ds]
        volts = [published["reads"]["shell_"+str(i)]["clock_99"] for i in ds]
        observation = {"graph_cohorts":ds,"observed_clock_intervals":volts,
                       "reciprocal_rod_intervals":xs,
                       "decreasing_reciprocal_means":xs[0][0]>xs[1][1] and xs[1][0]>xs[2][1]}
        if xs[0][0]<=xs[1][1] and xs[1][0]<=xs[0][1]:
            result[region] = {**observation,"forecast":None,"held_minus_forecast":None,
                              "compatible":None}
            continue
        forecasts = []
        for a,b,c,v,w in product(*xs,*volts[:2]):
            forecasts.append(w+(v-w)*(c-b)/(a-b))
        lo,hi = interval(min(forecasts),max(forecasts))
        residual = interval(volts[2][0]-hi,volts[2][1]-lo)
        result[region] = {**observation,
                          "forecast":[lo,hi],"held_minus_forecast":residual,
                          "compatible": bool(residual[0]<=0<=residual[1])}
    return result


def run():
    """Time the enrolled ports before comparing with the stored voltage banks."""
    if sha256((HERE/"DESIGN.md").read_bytes()).hexdigest()!=DESIGN_SHA:
        raise ValueError("timing protocol changed")
    boards = [cell(),*(federation(i) for i in range(3))]
    times = {str(b.cells):time_board(b) for b in boards}
    cell_laws = {}
    for rad in (1,2,3):
        row = times["1"]["shells"][str(rad)]["target_outward_return_half_lo_hi"][0]
        target = row[0]
        theory = cell_clock(target)
        if abs(theory["mean_full_home_ticks"]-row[1]-row[2])>1e-9:
            raise ArithmeticError("stopped clock and mean disagree")
        cell_laws[str(target)] = theory
    # Check the local transfer and delivered control on the original instrument.
    for edge in ((0,1),(1,0)):
        for a,b in ((1,0),(0,1)):
            table = one_contact(edge,a,b,"retained")
            np.testing.assert_allclose(table[:,[1,2]],.25,rtol=0,atol=1e-13)
            assert one_contact(edge,a,b,"delivered")[:,2*b+a].sum()==0
    labs = []
    archived = json.loads(SOURCE.read_bytes())
    for seed,voltage_lab in zip(SEEDS,archived["labs"],strict=True):
        rng = np.random.default_rng(seed)
        shots = {target:local_trials(int(target),np.asarray(r["local_bins"]),rng)
                 for target,r in cell_laws.items()}
        held = {str(board["cells"]):compare(times[str(board["cells"])],board)
                for board in voltage_lab["boards"]}
        labs.append({"seed":seed,"local_cell_timing":shots,"held_voltage_tests":held})
    carrier = HERE.parents[5]/"model/executable_model"
    inputs = [HERE/"DESIGN.md",HERE/"__main__.py",SOURCE,SOURCE.parent/"instrument.py",
              HERE.parents[2]/"candidate.py",carrier/"carrier.py",
              *(carrier/"carriers"/f"FEDERATION_LEVEL{i}.npz" for i in range(3))]
    return {"schema":"oph.mv.coulomb_return_timing.v1","sha256":{str(p.relative_to(HERE.parents[5])):
            sha256(p.read_bytes()).hexdigest() for p in inputs},"boards":times,"cutoff_home_offers":CUTS,
            "samples_per_timing_bank":SAMPLES,"cell_first_passage_laws":cell_laws,
            "delivered_control":{"target_reached":0,"acknowledged_return":0,"timeout_probability":1},
            "labs":labs,"summary":{name:[lab["held_voltage_tests"][name]["far"]["held_minus_forecast"]
                                         for lab in labs] for name in times}}


if __name__=="__main__":
    run_cli(__file__,run)
