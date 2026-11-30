"""First-hit calendars on independent original stocks, with refused appointments retained."""
import itertools
import math

import numpy as np

from .apparatus import SHOTS, random, rd

KEYS = ("00", "12", "21")
FOURIER_KEYS = tuple(f"{a}{b}" for a,b in itertools.product(range(3), repeat=2))
RAW_STOPS = (64, 96, 128, 256)
READY_STOPS = (1, 2, 4, 8)
DELAYS = (8, 16, 8)
PRECHECK = (4/9, 2/9, 2/9, 1/9)
LINKS = ("coherent link", "dephased link", "parked pulse")
CONDITIONS = (*LINKS, "bare donor", "empty donor", "closed contact")


def complete_draw(rng, n, probabilities):
    p = np.asarray(probabilities,dtype=float)
    # A roundoff-sized change of a conditional p across 1/2 can switch NumPy's
    # complement sampler and consume an entirely different subsequent integer tape.
    # Publish integer probability weights first. The exact operator law is retained.
    nonnegative=np.maximum(p,0)
    ticks=np.rint((nonnegative/nonnegative.sum())*10**12).astype(np.int64)
    return rng.multinomial(n,ticks/ticks.sum())


def pass_ratio(p,previous):
    ratio=p/previous
    if not -1e-12<ratio<1+1e-12:raise ArithmeticError("invalid sign probability")
    return round(min(1.,max(0.,ratio)),12)


def terminal_law(weights):
    return [weights[int(k[0]),int(k[1])] for k in FOURIER_KEYS]


def cross_counts(rng, pending, branches, empty_memory):
    """Only a virgin equal-sector donor draws a new sign; a repeated eigenprojector is QND."""
    bins = np.zeros((len(pending),len(branches)),dtype=int)
    for j,n in enumerate(pending):
        if empty_memory is None:
            bins[j] = complete_draw(rng,n,[b['weight'] for b in branches])
        else:
            virgin = n - sum(empty_memory)
            assert virgin >= 0
            fresh = complete_draw(rng,virgin,[b['weight'] for b in branches])
            bins[j] = fresh + empty_memory
    return bins


def ready_cohort(station, condition, native, panel="ready clock", starts=SHOTS):
    record, passing, weights, _, _ = native
    branches = record["cross_map"]
    rng = random(station,condition,panel)
    linked = condition in LINKS
    keys = KEYS if linked else ("bare",)
    n = starts
    checks = []
    def to_ready(number):
        failure = int(rng.negative_binomial(number,1/9)) if number else 0
        return [*complete_draw(rng,failure,PRECHECK[:3]).tolist(),number]
    layer = []
    if linked:
        for j,mass in enumerate(passing):
            checks.append(to_ready(n))
            success = int(rng.binomial(n,pass_ratio(mass,passing[j-1] if j else 1)))
            layer.append([success,n-success]);n=success
        terminal = complete_draw(rng,n,terminal_law(weights)).tolist()
        pending = np.array([terminal[FOURIER_KEYS.index(k)] for k in keys])
    else:
        terminal=[];pending=np.array([n])
    enrolled = int(pending.sum())
    old = np.zeros(len(keys),dtype=int)
    raw = [];stops={}
    empty_memory = np.zeros(len(branches),dtype=int) if condition=="empty donor" else None
    for t in range(1,9):
        checks.append(to_ready(int(pending.sum())))
        bins = cross_counts(rng,pending,branches,empty_memory)
        if empty_memory is not None:
            empty_memory=bins[0]
        hits=bins[:,[i for i,b in enumerate(branches) if b["swap"]]].sum(axis=1)
        pending-=hits;old+=hits
        raw.append(bins.tolist())
        if t in READY_STOPS:
            stops[str(t)]={"first_hits":int(old.sum()),"right_censored_originals":starts-int(old.sum()),
                           "still_waiting_after_link":int(pending.sum())}
    return {"self_signs_until_ready":checks,"link_cross_signs":layer,"nine_fourier_bins":terminal,
            "enrolled_cross":enrolled,"cross_sign_exit_by_attempt_and_key":raw,
            "keys":list(keys),"first_hits_by_key":old.tolist(),"stops":stops}


def raw_cohort(station, condition, native, speed):
    record, passing, weights, _, _ = native
    branches=record["cross_map"];linked=condition in LINKS;keys=KEYS if linked else ("bare",)
    rng=random(station,condition,"prospective",speed)
    max_t=speed*max(RAW_STOPS)
    due=np.zeros((max_t+20,3+len(keys)),dtype=int)
    due[1,0 if linked else 3]=SHOTS
    # Accumulated sufficient integer counts in each stop interval, plus each raw first hit.
    stops={}; hazards=[]; hits=reject=0
    def accumulators():
        return (np.zeros((3+len(keys),4),int),np.zeros((3,2),int),np.zeros(9,int),
                np.zeros((len(keys),len(branches)),int))
    pre,signs,ft,bc=accumulators()
    # Rows hold the previously read +/- eigenspaces of a sterile, still-same donor.
    empty_due=np.zeros((max_t+2,len(branches)),int) if condition=="empty donor" else None
    for t in range(1,max_t+1):
        populations=due[t].copy()
        ready=np.zeros_like(populations)
        for j,n in enumerate(populations):
            if not n:continue
            trial=complete_draw(rng,n,PRECHECK)
            pre[j]+=trial;ready[j]=trial[-1];due[t+1,j]+=n-trial[-1]
        if linked:
            for j,p in enumerate(passing):
                if not ready[j]:continue
                yes=int(rng.binomial(ready[j],pass_ratio(p,passing[j-1] if j else 1)))
                no=ready[j]-yes;reject+=no;signs[j]+=[yes,no]
                tick=t+DELAYS[j]+1
                if j<2:
                    due[tick,j+1]+=yes
                else:
                    f=complete_draw(rng,yes,terminal_law(weights));ft+=f
                    usable=np.array([f[FOURIER_KEYS.index(k)] for k in keys])
                    due[tick,3:]+=usable;reject+=yes-int(usable.sum())
        if empty_due is None:
            bins=cross_counts(rng,ready[3:],branches,None)
        else:
            # Readiness is independent of the retained eigenvalue. Hypergeometric splitting
            # preserves exactly which members of each history were allowed through today.
            previous=empty_due[t]
            before=int(populations[3]);active=int(ready[3])
            origin=np.array([before-int(previous.sum()),*previous])
            selected=(rng.multivariate_hypergeometric(origin,active) if active and active<before
                      else origin.copy() if active else np.zeros_like(origin))
            bins=cross_counts(rng,[active],branches,selected[1:])
            empty_due[t+1]+=previous-selected[1:]+bins[0]
        bc+=bins
        h=bins[:,[i for i,b in enumerate(branches) if b["swap"]]].sum(axis=1)
        due[t+1,3:]+=ready[3:]-h
        hits+=int(h.sum());hazards.append(int(h.sum()))
        if t in [speed*s for s in RAW_STOPS]:
            assert hits+reject+int(due[t+1:].sum())==SHOTS
            stops[str(t//speed)]={"raw_appointments":t,"first_hits":hits,
                 "right_censored_originals":SHOTS-hits,"terminal_rejections":int(reject),
                 "still_live_or_in_pulse_sequence":int(due[t+1:].sum()),
                 "interval_self_signs":pre.tolist(),"interval_link_signs":signs.tolist(),
                 "interval_fourier_tags":ft.tolist(),"interval_cross_by_key":bc.tolist()}
            pre,signs,ft,bc=accumulators()
    return {"prospective_offers_per_display_tick":speed,"first_hits_each_offer":hazards,"stops":stops}


def expected(max_t,condition,weights):
    if condition not in LINKS:
        return [0. if condition!="bare donor" else 1-(17/18)**n for n in range(max_t+1)]
    # The probability of each retained sign/tag history is independent of the time
    # to get each pair of self negatives. The final no-swap repeats on the same stock.
    survive=sum(v for (k,l),v in weights.items() if (k+l)%3==0)
    law=np.array([1.]+[0.]*max_t)
    for p in (1/9,1/9,1/9,1/18):
        fresh=np.zeros_like(law)
        for n in range(1,max_t+1):
            fresh[n]=(1-p)*fresh[n-1]+p*law[n-1]
        law=fresh
    shifted=np.zeros_like(law)
    shifted[sum(DELAYS):]=np.cumsum(law)[:-sum(DELAYS)]*survive
    return shifted.tolist()


def recapture(station,coherent):
    rng=random(station,"returnable exterior")
    n=sum(coherent['first_hits_by_key'])
    current=np.array([0,n])
    history=[]
    for t in range(1,9):
        bins=np.array([complete_draw(rng,x,[.25]*4) for x in current])
        at_eight=int(bins[0,[0,2]].sum()+bins[1,[1,3]].sum())
        current=np.array([at_eight,n-at_eight])
        history.append({"from_eight_nine_by_sign_disposition":bins.tolist(),"nuclear_8_9":current.tolist()})
    return {"actual_coherent_daughters_before_return":n,"each_return_uses_the_original_outgoing_carrier":True,"ready_returns":history}
