"""Certify a uniform allocation, and independently exclude cheaper allocations."""
import argparse
from hashlib import sha256
from io import StringIO
import json
from pathlib import Path
import subprocess

from flint import arb, ctx
import numpy as np

from . import half, obstruction
from .bounds import SUFFIXES
from .design import DEN, STOPS, check
from .envelope import decode, emit, groups
from .half import UNIT, count_range, intersect, returns
from .native import ex
from .obstruction import OPTIMUM, PROPOSAL, common_table
from .separate import prices


def factors():
    """Upper bound on a common tail divided by alpha at the angular thresholds."""
    result = []
    check(arb(DEN).log() < arb("10.951"), "affinity threshold")
    for hundredths, lower, units in [(875,9,1), (868,10,3), (865,20,6), (870,6,5)]:
        c = arb(hundredths)/100
        x = arb(lower)/100
        v = x*x*(1-x*x)
        n = arb(UNIT*units)
        delta2 = arb("21.902")/n
        numerator = (-c + (delta2/v).sqrt()/2 + 1/(12*n)).exp()
        denominator = (4*arb.pi()*c*(1-1/(n*v))).sqrt()*(1-delta2/6)
        bound = DEN*numerator/denominator
        check(0 < bound < 1, "invalid angular bound")
        result.append(dict(threshold_hundredths=hundredths, min_amplitude_percent=lower,
                           min_units=units, tail_ratio_upper_milli=int(
                               (1000*bound.upper()).ceil().unique_fmpz())))
    return result


def refine(entry):
    prefix,i,j = entry
    a,b = [decode(prefix)+decode(s) for s in (i,j)]
    u,v = returns(a),returns(b)
    def score(k):
        # Order only. Both binomial ranges below use Arb.
        theta = float(u[k].sqrt().asin()) - float(v[k].sqrt().asin())
        return OPTIMUM[k//5]*theta**2
    for k in sorted(range(10,30), key=score, reverse=True):
        n = UNIT*OPTIMUM[k//5]
        x,y = count_range(u[k],n),count_range(v[k],n)
        lo,hi = intersect(x,y)
        if lo > hi:
            return dict(codes=entry, stop=STOPS[k//5], home=k%5, target_range=x,
                        rival_range=y, difference=lo-hi)
    raise ValueError(f"Unseparated pair {entry}")


def run_scan(binary, targets, floor, probe, limit=0):
    stream = StringIO()
    emit(targets,stream)
    raw = stream.getvalue().encode()
    args = [str(binary.resolve()), str(limit), *map(str,floor), *map(str,probe)]
    run = subprocess.run(args, input=raw, capture_output=True, check=True)
    lines = run.stdout.decode().splitlines()
    stats = list(map(int,lines[0].split()))
    rows = [list(map(int,line.split())) for line in lines[1:]]
    pairs = [tuple(map(int,line.split()[1:])) for line in run.stderr.decode().splitlines()
             if line.startswith("pair ")]
    check(stats[0] == len(targets) and stats[1] == sum(map(len,targets.values()))
          and stats[4] == len(rows) and sum(r[0] for r in rows) == stats[3]
          and stats[1]*(SUFFIXES-1) >= stats[2] >= stats[3] >= len(pairs)
          and len(set(pairs)) == len(pairs), "scan inventory")
    for p,i,j in pairs:
        check(i in targets[p] and 0 <= j < SUFFIXES and i != j, "probe membership")
    return stats, rows, pairs, sha256(raw).hexdigest()


def grid(rows, constants):
    """Prefix maxima in reversed threshold order give the required last exposure."""
    table = np.zeros((66,66,66),dtype=int)
    probe_count = 0
    for count,_,_,_,*gaps in rows:
        req = [65 if not d else min(65,1+20000000000*r["threshold_hundredths"]//(UNIT*d*d))
               for d,r in zip(gaps,constants,strict=True)]
        if all(v > w for v,w in zip(req,OPTIMUM[2:])):
            probe_count += count
        index = tuple(req[:3])
        table[index] = max(table[index],req[3])
    for axis in range(3):
        table = np.flip(np.maximum.accumulate(np.flip(table,axis),axis=axis),axis)
    choices = []
    for a in range(1,65):
        for b in range(3,65):
            for c in range(6,65):
                d = max(5,int(table[a+1,b+1,c+1]))
                if d <= 64:
                    choices.append((a,b,c,d))
    return dict(min_launches=min(choices,key=sum),
                min_exchanges=min(choices,key=lambda w:sum(
                    x*y for x,y in zip(w,STOPS[2:],strict=True)))), probe_count


def upper(binary, search=False):
    targets = groups()
    constants = factors()
    prefix = half.prefix()
    check(OPTIMUM[:2] == (1,8) and half.HALF[:2] == (UNIT,8*UNIT), "prefix")
    probe = OPTIMUM[2:]
    floor = (1,3,6,5) if search else probe
    stats,rows,pairs,digest = run_scan(binary,targets,floor,probe)
    if search:
        result,expected = grid(rows,constants)
        check(expected == len(pairs), "grid probe coverage")
    else:
        check(stats[3] == len(pairs), "missing refinement")
    result_upper = dict(prefix=prefix, constants=constants, input_sha256=digest,
                        groups=stats[0], targets=stats[1], rival_count=stats[1]*(SUFFIXES-1),
                        refinements=[refine(entry) for entry in pairs])
    if search:
        result_upper["sufficient_grid"] = result
    return result_upper


def opening7():
    _,record = ex.prepare(np.random.default_rng([20261222,224,7]))
    target = prices(record)
    rival = target.copy()
    for i,delta in [(10,-1),(11,-1),(13,1)]:
        rival[i] += delta
    example = common_table(target,rival,tuple(n//UNIT for n in half.SHIFT))
    check(len(example["survivors"]) == 2 and sum(target) == 17 and sum(rival) == 16,
          "opening 7 mismatch")
    x,y = [count_range(returns(profile)[23],PROPOSAL[4]*UNIT)
           for profile in (target,rival)]
    lo,hi = intersect(x,y)
    check(lo-hi == 23, "opening 7 repair")
    return dict(previous=example, proposal_stop9_home3=[x,y])


def replay(folder):
    from .half_replay import replay as read
    schedules = {"proposal":PROPOSAL, "optimum":OPTIMUM}
    return read(folder,designs={k:tuple(u*UNIT for u in w) for k,w in schedules.items()})


def certify(binary, search=False):
    with ctx.workprec(256):
        return dict(units=OPTIMUM, opening_7=opening7(), lower=obstruction.verify(),
                    upper=upper(binary,search))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--scan",type=Path)
    source.add_argument("--replay",type=Path)
    parser.add_argument("--search",action="store_true")
    args = parser.parse_args()
    data = replay(args.replay) if args.replay else certify(args.scan,args.search)
    print(json.dumps(data,indent=2))
