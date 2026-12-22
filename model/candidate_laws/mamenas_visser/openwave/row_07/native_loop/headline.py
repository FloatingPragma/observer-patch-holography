"""Reconstruct the Bargmann cycle and the full-turn comparison using only deposited counts."""
import cmath
import gzip
import json
import math
from itertools import product
from pathlib import Path


HERE = Path(__file__).resolve().parent
SIGN_WORDS = list(product((1, -1), repeat=3))
ARMS = ("triangle","reverse","fold","quarter_plate","half_plate","locations")
WORDS = ("turn_2pi","turn_4pi","perpendicular_commutator")
READERS = ("canonical_vector","scalar_phase","geometric_spinor","which_path")
LOG = math.log(2*4096/.01)


def check(condition, message):
    if not condition:
        raise ValueError(message)


def count_bank(values, n):
    check(all(type(x) is int and x >= 0 for x in values) and sum(values)==n,"original count inventory")


def near(value, expected, radius, name):
    check(abs(value-expected)<=radius+1e-12,f"{name} {value} outside {expected} ± {radius}")


def admissions(bank, q, n):
    count_bank(bank,n)
    d=len(q)
    check(len(bank)==2**d,"enrollment alphabet")
    for j, prob in enumerate(q):
        hits=sum(x for k,x in enumerate(bank) if (k>>(d-1-j))&1)
        near(hits/n,prob,math.sqrt(LOG/(2*n)),"source admission")
    near(bank[-1]/n,math.prod(q),math.sqrt(LOG/(2*n)),"joint admission")
    return bank[-1]


def dot(a,b):
    return sum(x.conjugate()*y for x,y in zip(a,b,strict=True))


def target(arm, signs):
    if arm=="locations":
        return 0j
    edges=((0,1),(1,2),(2,0))
    if arm=="reverse":
        edges=((0,2),(2,1),(1,0))
    if arm=="fold":
        edges=((0,1),(1,2),(0,1))
    rays=[]
    for (a,b),s in zip(edges,signs,strict=True):
        ray=[0j]*3
        ray[a],ray[b]=1/math.sqrt(2),s/math.sqrt(2)
        rays.append(ray)
    if arm in ("quarter_plate","half_plate"):
        rays[2][0] *= 1j if arm=="quarter_plate" else -1
    return math.prod(dot(ray,rays[(j+1)%3]) for j,ray in enumerate(rays))


def amplitude(counts):
    n=sum(counts)
    check(n>0 and len(counts)==3,"empty cycle")
    return sum(x*cmath.exp(2j*math.pi*k/3) for k,x in enumerate(counts))/n


def original_yield_interval(count,n):
    p=count/n
    def departure(q):
        return p*math.log(p/q)+(1-p)*math.log((1-p)/(1-q))
    endpoints=[]
    for far in (0.,1.):
        good,bad=p,far
        for _ in range(55):
            q=(good+bad)/2
            if departure(q)<=LOG/n:
                good=q
            else:
                bad=q
        endpoints.append(bad)
    return endpoints


def replay(meta,banks):
    n=meta["cycle_shots"]
    m=meta["turn_shots"]
    check((n,m,meta["sector"],meta["face"],meta["signed_comparisons_upper_bound"])==
          (2**32,2**21,1,[4,2,3],4096),"source or sample regime changed")
    q=meta["admission_probabilities"]
    check(len(q)==3 and abs(q[0]-.188218631671230)<1e-12 and abs(q[1]-.623562736657541)<1e-12 and q[1]==q[2],
          "weighed return enrollment")
    check(set(banks)=={"771137","771151"},"replication set")
    for word in WORDS:
        path=meta["rotation_address_paths"][word]
        check(len(path)=={"turn_2pi":6,"turn_4pi":11,"perpendicular_commutator":5}[word] and path[0]==path[-1]==meta["face"],"physical path closure")
        if word=="turn_2pi":
            check(len({tuple(j) for j in path[:-1]})==5,"parked spatial word")
    summary={}
    for seed,records in banks.items():
        report={}
        check(set(records["cycle"])==set(ARMS),"cycle settings")
        for arm,bank in records["cycle"].items():
            enrolled=admissions(bank["enrollment"],q*3,n)
            eight=bank["sign_then_location_then_cyclic"]
            check(len(eight)==8,"eight sign histories")
            sign_total=0
            for signs,branches in zip(SIGN_WORDS,eight,strict=True):
                check(len(branches)==(8 if arm=="locations" else 1),"location record alphabet")
                for values in branches:
                    count_bank(values,sum(values))
                    check(len(values)==3,"cyclic signal alphabet")
                counts=[sum(v[i] for v in branches) for i in range(3)]
                size=sum(counts)
                sign_total+=size
                near(size/enrolled,1/8,math.sqrt(LOG/(2*enrolled)),"native sign frequency")
                z=amplitude(counts)
                exact=target(arm,signs)
                eps=math.sqrt(2*LOG/size)
                near(z.real,exact.real,eps,arm+" real")
                near(z.imag,exact.imag,eps,arm+" imaginary")
                if arm=="locations":
                    for v in branches:
                        near(sum(v)/size,1/8,math.sqrt(LOG/(2*size)),"location frequency")
                        branch=amplitude(v)
                        near(branch.real,0,math.sqrt(2*LOG/sum(v)),"recorded-path real")
                        near(branch.imag,0,math.sqrt(2*LOG/sum(v)),"recorded-path imaginary")
                if signs==(-1,-1,-1):
                    yield_lo,yield_hi=original_yield_interval(size,n)
                    report[arm]={"starts":n,"admitted":enrolled,"negative_heralds":size,
                                 "cyclic_counts":counts,"real":z.real,"imag":z.imag,"radius":eps,
                                 "all_start_real":size/n*z.real,
                                 "all_start_interval": [min(y*(z.real+e) for y in (yield_lo,yield_hi) for e in (-eps,eps)),
                                                        max(y*(z.real+e) for y in (yield_lo,yield_hi) for e in (-eps,eps))]}
            check(sign_total==enrolled,"lost original sign history")
        check(report["triangle"]["all_start_interval"][1]<0,"unconditional signed contribution unresolved")
        check(set(records["rotation"])==set(WORDS),"rotation settings")
        turn_negative={}
        for word,setting in records["rotation"].items():
            check(set(setting)==set(READERS),"rotation controls")
            for arm,quadratures in setting.items():
                check(set(quadratures)=={"real","imag"},"two rotation quadratures")
                z=0 if arm=="which_path" else 1
                if arm=="geometric_spinor" and word!="turn_4pi":
                    z=-1
                if arm=="scalar_phase" and word=="turn_2pi":
                    z=-1
                for k,bank in quadratures.items():
                    total=admissions(bank["enrollment"],q,m)
                    signs=bank["sign_then_fringe"]
                    check(len(signs)==2 and sum(sum(b) for b in signs)==total,"rotation sign outcomes")
                    for values in signs:
                        count_bank(values,sum(values))
                        check(len(values)==2 and sum(values)>0,"path histogram")
                        near(sum(values)/total,.5,math.sqrt(LOG/(2*total)),"rotation herald rate")
                        near((values[0]-values[1])/sum(values),z if k=="real" else 0,
                             math.sqrt(2*LOG/sum(values)),"turn "+arm)
                    if arm=="canonical_vector" and k=="real":
                        turn_negative[word]=signs[1]
        report["physical_minus_real"]=turn_negative
        summary[seed]=report
    return summary


def local_target(arm, signs):
    # Each local signed Lüders average is the half-sum of the two cyclic orders.
    edges=((0,1),(1,2),(0,1)) if arm=="fold" else ((0,1),(1,2),(2,0))
    amps={}
    for picks in product((0,1),repeat=3):
        loc=tuple(3*j+edges[j][pick] for j,pick in enumerate(picks))
        phase=math.prod(s if pick else 1 for s,pick in zip(signs,picks,strict=True))
        if arm=="half_plate" and loc[2]==6:
            phase*=-1
        amps[loc]=phase
    total=0
    for shifts in product((-1,1),repeat=3):
        for start,v in amps.items():
            changed=tuple(sorted(3*((k//3+shifts[k%3])%3)+k%3 for k in start))
            if arm=="locations" and start!=changed:
                continue
            total+=v*amps.get(changed,0)
    return total/64


def replay_local(meta, banks):
    n=meta["cycle_shots"]
    q=meta["admission_probabilities"]
    check(set(banks)=={"771157","771163"},"local replication set")
    reports={}
    for seed,settings in banks.items():
        check(set(settings)=={"triangle","fold","half_plate","locations"},"local settings")
        reports[seed]={}
        for arm,bank in settings.items():
            ready=admissions(bank["enrollment"],q*3,n)
            ledger=bank["sign_then_location_then_six"]
            check(len(ledger)==8,"local first sign alphabet")
            total=0
            for signs,branches in zip(SIGN_WORDS,ledger,strict=True):
                check(len(branches)==(8 if arm=="locations" else 1),"local flag alphabet")
                for row in branches:
                    count_bank(row,sum(row))
                    check(len(row)==64,"six original local signs")
                counts=[sum(row[i] for row in branches) for i in range(64)]
                size=sum(counts)
                total+=size
                near(size/ready,1/8,math.sqrt(LOG/(2*ready)),"initial signs")
                observed=sum((-1)**i.bit_count()*k for i,k in enumerate(counts))/size
                radius=math.sqrt(2*LOG/size)
                expectation=local_target(arm,signs)
                near(observed,expectation,radius,"local six-sign moment "+arm)
                if arm=="locations":
                    for row in branches:
                        near(sum(row)/size,1/8,math.sqrt(LOG/(2*size)),"local location")
                        value=sum((-1)**i.bit_count()*k for i,k in enumerate(row))/sum(row)
                        near(value,0.,math.sqrt(2*LOG/sum(row)),"local resolved location")
                if signs==(-1,-1,-1):
                    y0,y1=original_yield_interval(size,n)
                    bound=[min(y*(observed+e) for y in (y0,y1) for e in (-radius,radius)),
                           max(y*(observed+e) for y in (y0,y1) for e in (-radius,radius))]
                    reports[seed][arm]={"measured":observed,"expected":expectation,"radius":radius,
                                        "negative_heralds":size,"all_start":observed*size/n,"all_start_interval":bound}
            check(total==ready,"lost local acquisition starts")
        check(reports[seed]["triangle"]["all_start_interval"][1]<0,"unresolved all-start local sign")
    return reports


if __name__=="__main__":
    result=replay(json.loads((HERE/"results.json").read_bytes()),json.loads(gzip.decompress((HERE/"counts.json.gz").read_bytes())))
    for seed,r in result.items():
        print(f"{seed}: triangle {r['triangle']['real']:.7f} ±{r['triangle']['radius']:.7f}, "
              f"fold {r['fold']['real']:.7f}, labeled {r['locations']['real']:.7f}, "
              f"full-turn [+, −] {r['physical_minus_real']['turn_2pi']}.")
    local=replay_local(json.loads((HERE/"results.json").read_bytes()),json.loads(gzip.decompress((HERE/"local_counts.json.gz").read_bytes())))
    for seed,arms in local.items():
        print(f"{seed}: six local SWAP signs {arms['triangle']['measured']:.7f} ±{arms['triangle']['radius']:.7f}, fold {arms['fold']['measured']:.7f}.")
