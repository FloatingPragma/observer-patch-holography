"""Read the flight inertia of a source-born charged lower on a free, finite face."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from math import asin, ceil, exp, floor, log, pi, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
SHOTS = 2**26
SEED = 490263
CAP = 12
TAIL = exp(-CAP)
# At most 100 named probabilities in the complete experiment, including the clock.
BOX = sqrt(log(2*100/.01)/(2*SHOTS)) + 1e-10
BRANCH = (0., pi/2)
RATES = {"printed": 1., "changed_charged_exchange": .5}
DWELLS = (1., 2.3)
# Sector, selected interval of full address path, launch index within that interval, dwell.
SETTINGS = {
    "weigh": ("balanced", 0, 6, 2, 0),
    "late": ("balanced", 0, 6, 2, 1),
    "near_wall": ("balanced", 1, 5, 0, 1),
    "electric_control": ("wound", 0, 6, 2, 1),
}


def bounds(low, high):
    return [floor(low*1e8)/1e8, ceil(high*1e8)/1e8]


def energy(field):
    return sum(F(x)**2 for x in field)/36


def instruments(w):
    """Recover every column from the native current, joint word, contrast and c4."""
    slopes = {}
    path, sites = w["path"], w["sites"]
    ring = [*w["arms"][0], *w["arms"][1][1:-1][::-1]]
    for sector in ("balanced", "wound"):
        family = w[sector]
        electric = []
        for j,word in enumerate(family["words"]):
            labels = dict(zip(sites, word["stocks"], strict=True))
            assert [labels[x] for x in path] == [5 if i==j else 0 for i in range(len(path))]
            loads = [int(labels[x] != 0) for x in ring]
            assert sum(abs(a-b) for a,b in zip(loads,loads[1:]+loads[:1],strict=True)) == 2
            electric.append(energy(word["field"]))
        for j, pair in enumerate(family["crossings"]):
            f,b = pair["forward"], pair["backward"]
            assert f["owners"] == b["owners"][::-1] == path[j:j+2]
            for move in (f,b):
                p,q = map(F,move["outward_thirds"])
                assert q-p == 3 and move["amplitude_halves"] == 2 and move["before"] == [5,0]
            p,q = map(F,f["outward_thirds"])
            assert (q*q-p*p)/36 == electric[j+1]-electric[j]
        slopes[sector] = [e-electric[0] for e in electric]
    return slopes


def generator(slopes, rate):
    """Open-path odd projector sum plus site energies from the complete field."""
    n = len(slopes)
    difference = np.diff(np.eye(n),axis=0)
    return rate*(difference.T @ difference)/2 + np.diag(np.asarray(slopes,dtype=float))


def probabilities(slopes, rate, launch, dwell):
    amplitudes = expm((-1j*dwell)*generator(slopes,rate))[:,launch]
    return np.abs(amplitudes)**2


def free_return(size, launch, s):
    """Independent cosine transform of the registered open path, all modes included."""
    k = pi*np.arange(size)/size
    weights = (2/size)*np.cos(k*(launch+.5))**2
    weights[0] /= 2
    return float(abs(weights @ np.exp(-1j*s*(1-np.cos(k))))**2)


def rate_from_return(stayed, size, launch, clock):
    # With frequencies in [0,2), every term of -P'(s) is positive on (0,pi/2).
    # Clipping to the attainable domain allows a null read to include zero, or to be refused.
    lo, hi = BRANCH
    floor_p = free_return(size,launch,hi)
    p = stayed/SHOTS
    lower, upper = max(floor_p,p-BOX), min(1.,p+BOX)
    if lower > upper:
        return None
    def invert(q):
        if q >= 1.:
            return lo
        if q <= floor_p:
            return hi
        return float(brentq(lambda s: free_return(size,launch,s)-q,lo,hi,xtol=1e-14))
    return bounds(max(0,invert(upper)-1e-10)/clock[1],(invert(lower)+1e-10)/clock[0])


def randomized_laws(slopes, rate, launch):
    """Integrate the simulated density with the timer still running; retain the capped atom."""
    from scipy.linalg import solve_sylvester

    h = generator(slopes,rate)
    initial = np.zeros_like(h)
    initial[launch,launch] = 1
    capped = expm((-1j*CAP)*h)[:,launch]
    density_at_cap = np.outer(capped,capped.conj())
    damped = np.eye(len(h))/2 + 1j*h
    integral = solve_sylvester(damped,damped.conj().T,initial-TAIL*density_at_cap)
    regular = integral.diagonal().real/(1-TAIL)
    return regular,np.abs(capped)**2


def timed_shots(rng, laws, herald):
    clipped = int(rng.binomial(SHOTS,TAIL))
    counts = {}
    for key,n,p in zip(("before_cap","at_cap"),(SHOTS-clipped,clipped),laws,strict=True):
        if herald:
            counts[key] = rng.multinomial(n,np.tile(p/4,4)).reshape(4,len(p)).tolist()
        else:
            counts[key] = rng.multinomial(n,p).tolist()
    return counts


def random_clock(rng,path):
    # The neutral tag changes address with p=(1-cos(t))/2. In both directions the
    # random transfer x²/(2+2x²) is globally one-to-one, x = tau/T_ref.
    laws = randomized_laws([0,0],1,0)
    banks, limits = [], []
    for _ in range(10):
        counts = timed_shots(rng,laws,False)
        p = sum(row[1] for row in counts.values())/SHOTS
        low, high = max(0,p-BOX-TAIL),p+BOX+TAIL
        if high>=.5:
            raise ValueError("The random neutral clock did not resolve a finite duration")
        limits.append(bounds(sqrt(2*low/(1-2*low)),sqrt(2*high/(1-2*high))))
        banks.append(counts)
    scale = [max(b[0] for b in limits), min(b[1] for b in limits)]
    if scale[0]>=scale[1]:
        raise ValueError("The randomly timed dimer receivers disagree")
    directions = [[a,b] for edge in zip(path,path[1:]) for a,b in (edge,edge[::-1])]
    return dict(arm_directions=directions,counts_by_arm_direction=banks,mean_programmed_duration=scale)


def averaged_return(size,launch,s):
    k = pi*np.arange(size)/size
    weights = (2/size)*np.cos(k*(launch+.5))**2
    weights[0] /= 2
    gaps = np.subtract.outer(np.cos(k),np.cos(k))
    return float(np.sum(np.outer(weights,weights)/(1+(s*gaps)**2)))


def global_scale(counts,clock):
    """Invert the return probability over all nonnegative charged hopping rates."""
    smin = averaged_return(6,2,0)
    k = pi*np.arange(6)/6
    weights = np.cos(k*2.5)**2/3
    weights[0] /= 2
    saturation = float(weights@weights)
    p = sum(row[2] for block in counts.values() for row in block)/SHOTS
    low,high = max(saturation,p-BOX-TAIL),min(smin,p+BOX+TAIL)
    if low<=saturation or low>high:
        return None
    def invert(q):
        if q>=smin:
            return 0.
        end = 1.
        while averaged_return(6,2,end)>q:
            end *= 2
        return float(brentq(lambda s: averaged_return(6,2,s)-q,0.,end,xtol=1e-14))
    return bounds(max(0,invert(high)-1e-10)/clock[1],(invert(low)+1e-10)/clock[0])


def clock_bank(rng, anchored):
    # Each separate upper/vacancy dimer is clocked at the same two marked events.
    # Agreement of the opposed directions and all contact clocks is checked by intersection.
    result = []
    for t in DWELLS:
        if t*anchored[1] >= pi:
            raise ValueError("Fixed clock event could pass the neutral transfer maximum")
        p = sin(t/2)**2
        counts = rng.binomial(SHOTS,p,size=(5,2)).tolist()
        limits = [bounds(*[2*asin(sqrt(max(0.,min(1.,n/SHOTS+s*BOX))))
                           for s in (-1,1)]) for row in counts for n in row]
        limits.append(bounds(t*anchored[0],t*anchored[1]))
        shared = [max(x[0] for x in limits), min(x[1] for x in limits)]
        if shared[0] >= shared[1]:
            raise ValueError("The reciprocal arms did not establish a common clock")
        result.append(dict(transferred=counts,trials_per_arm_direction=SHOTS,elapsed=shared))
    return result


def detect(rng,p):
    # Sample the original herald jointly with the final address; no branch is discarded.
    return rng.multinomial(SHOTS,np.tile(p/4,4)).reshape(4,len(p)).tolist()


def forecast(slopes,launch,rate,clock):
    """Enclose every held address over the measured time and rate intervals (Duhamel)."""
    t,j = sum(clock)/2,sum(rate)/2
    dt,dj = (clock[1]-clock[0])/2,(rate[1]-rate[0])/2
    # Subtract midpoint of the electric spectrum (global phase).
    half_span = float(max(slopes)-min(slopes))/2
    error = 2*(t*2*dj + dt*(2*rate[1]+half_span)) + 1e-10
    return [bounds(max(0,p-error),min(1,p+error)) for p in probabilities(slopes,j,launch,t)]


def plate(w,slopes,j,clock,rng,random_time,random_rng):
    observations = {}
    for name,(sector,start,end,launch,time) in SETTINGS.items():
        native_slopes = slopes[sector][start:end]
        p = probabilities(native_slopes,j,launch,DWELLS[time])
        shots = detect(rng,p)
        counts = np.sum(shots,axis=0)
        observations[name] = dict(path=w["path"][start:end],source=w["path"][start+launch],
            area=sector,clock_event=time,calculated_address_probabilities=np.round(p, 11).tolist(),
            counts_by_birth_branch=shots,counts=counts.tolist())
    train = observations["weigh"]
    timed = randomized_laws(slopes["balanced"],j,2)
    randomized = timed_shots(random_rng,timed,True)
    booking = {key:train[key] for key in ("area","path","source")}
    rate = global_scale(randomized,random_time)
    if rate is None or rate[0] <= 0:
        return dict(observations=observations,random_timer_booking=booking,random_timer_counts=randomized,
                    rate=rate,inertia=None)
    for name,(sector,start,end,launch,i) in SETTINGS.items():
        r = observations[name]
        r["forecast"] = forecast(slopes[sector][start:end],launch,rate,clock[i]["elapsed"])
        r["measured"] = [bounds(max(0,n/SHOTS-BOX),min(1,n/SHOTS+BOX)) for n in r["counts"]]
        r["overlap_at_every_owner"] = all(a[0]<=b[1] and b[0]<=a[1]
                                          for a,b in zip(r["forecast"],r["measured"],strict=True))
    short_rate = (rate_from_return(train["counts"][2],6,2,clock[0]["elapsed"])
                  if rate[1]*clock[0]["elapsed"][1] < BRANCH[1] else None)
    return dict(observations=observations,random_timer_booking=booking,random_timer_counts=randomized,rate=rate,
                booked_exchange_gain=j, finite_track_inertia=1/j,
                calculated_uncapped_return=round(averaged_return(6,2,j),11),
                calculated_capped_return=round(float((1-TAIL)*timed[0][2]+TAIL*timed[1][2]),11),
                fixed_clock_rate=short_rate,inertia=bounds(1/rate[1],1/rate[0]))


def report():
    raw = (HERE/"words.json").read_bytes().replace(b"\r\n",b"\n")
    w = json.loads(raw)
    slopes = instruments(w)
    samples = [np.random.Generator(np.random.PCG64(s)) for s in np.random.SeedSequence(SEED).spawn(6)]
    random_time = random_clock(samples[3],w["path"])
    scale = random_time["mean_programmed_duration"]
    clock = clock_bank(samples[0],scale)
    plates = {name:plate(w,slopes,j,clock,rng,scale,random_rng) for (name,j),rng,random_rng in
              zip(RATES.items(),samples[1:3],samples[4:],strict=True)}
    return dict(manifest_sha256=w["manifest_sha256"],words_sha256=sha256(raw).hexdigest(),
        source_owners=w["source_owners"],run=w["run"],clock=clock,seed=SEED,shots_per_panel=SHOTS,
        acquisition="Seeded draws from the calculated six-word arrival law and neutral dimer law. The native Collider replay records sharp material and field comparisons.",
        timer=dict(cap_in_mean_durations=CAP,tail_probability_upper=bounds(0,TAIL)[1],**random_time),
        family_coverage_at_least=.99,
        uniform_probability_radius_upper=bounds(0,BOX)[1],
        relative_electric_energies={key:list(map(str,val)) for key,val in slopes.items()},
        plates=plates)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    mode=parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write",action="store_true")
    mode.add_argument("--verify",action="store_true")
    args=parser.parse_args()
    text=json.dumps(report(),indent=2,allow_nan=False)+"\n"
    dest=HERE/"flight.json"
    if args.write:
        dest.write_text(text,encoding="utf-8",newline="\n")
    elif text != dest.read_text(encoding="utf-8"):
        raise ValueError("Charged flight replay differs")


if __name__=="__main__":
    main()
