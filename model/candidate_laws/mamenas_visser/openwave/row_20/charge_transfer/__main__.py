"""Read the charge, distant clock and local work of the very same enrolled specimens."""
from functools import cache
from hashlib import sha256
import json
import math
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model import cell
from ...clock_readout import run_cli
from ...observer_metrology.charge import balance, native
from ...observer_metrology.charge.__main__ import audited_gateway
from ..comparison_green.instrument import meter, one_contact

HERE = Path(__file__).resolve().parent
N = 2**38
AGES = 512
TIME_FACTOR = AGES / 60
LIMIT = 65536
ALPHA = .01
SEEDS = (621107, 621121)
PORTS = (0, 1, 8, 3)
EDGES = tuple(cell().seams)


def add(a, b):
    return [a[0]+b[0], a[1]+b[1], a[2]+b[2]]


def times(a, s):
    return [a[0]*s, min(a[1]*s,a[2]*s), max(a[1]*s,a[2]*s)]


def minus(a, b):
    return add(a, times(b,-1))


def product(a, b):
    endpoints = [x*y for x in a[1:] for y in b[1:]]
    return [a[0]*b[0], min(endpoints), max(endpoints)]


def ratio(a, b):
    if b[1] <= 0:
        raise ValueError("unit is unresolved")
    return product(a, [1/b[0], 1/b[2], 1/b[1]])


def mean(bins, counts):
    n = sum(counts)
    value = float(np.dot(bins,counts)/n)
    radius = (max(bins)-min(bins))*math.sqrt(math.log(2*LIMIT/ALPHA)/(2*n))
    return [value, value-radius, value+radius]


def draw(rng, probabilities):
    p = np.asarray(probabilities)
    if abs(p.sum()-1) > 1e-12 or p.min() < -1e-13:
        raise ValueError("incomplete detector")
    clean = np.maximum(p, 0)
    return rng.multinomial(N, clean.ravel()/clean.sum()).reshape(p.shape)


def embed(mark, v):
    state = np.zeros(6,dtype=complex)
    state[3*mark:3*mark+3] = v
    return state


def sources():
    _, paths = audited_gateway()
    mats = [(bit,np.asarray(v)) for bit,v in zip(paths[1][2],paths[1][3],strict=True)]
    pair = [(bit,np.asarray(v)) for bit,v in zip(paths[2][2],paths[2][3],strict=True)]
    host = mats[::-1]
    assert [b for b,_ in mats] == [1,0,0] and [b for b,_ in pair] == [0,1,1]

    def spec(word, ref, factor=1, connect=True, present=True, conjugate=False):
        return {"word":word, "host":ref, "factor":factor, "connect":connect,
                "present":present,"background":int(conjugate)}

    def complement(stock):
        return [(1-b,v) for b,v in stock]

    # All roles and all routing controls are specified before opening a detector.
    return {
        "marked":spec([pair[1]]*3,host,1/3),
        "clear":spec([mats[1]]*3,host,1/3),
        "neutral_100":spec(mats,host), "positive_011":spec(pair,host),
        "conjugate_100":spec(complement(pair),complement(host),conjugate=True),
        "inactive_source":spec(host,host),
        "neutral_reference_unwired":spec(mats,host,connect=False),
        "neutral_word_against_empty_host_unwired":spec(mats,[(0,v) for _,v in host],connect=False),
        "inactive_emission":spec(pair,host,present=False),
    },paths


def mark(stock):
    a,v = stock
    psi = embed(a,v)
    fraction = float(np.vdot(psi, law.SECTORS[1] @ psi).real)
    if abs(a-fraction)>1e-14:
        raise ValueError("unenrolled sharp source")
    return a


@cache
def transition(arm):
    # Each directed contact crosses a sharp marker with its actual instrument probability.
    mat = np.eye(12)
    for a,b in EDGES:
        for i,j,x,y in ((a,b,1,0),(b,a,0,1)):
            destination = 1 if i==a else 2
            move = one_contact((a,b),x,y,arm)[:,destination].sum()/len(EDGES)
            mat[j,i] += move
            mat[i,i] -= move
    return mat


@cache
def averaged(arm):
    step = transition(arm)
    matrix = np.eye(12)
    total = np.zeros_like(matrix)
    for _ in range(AGES):
        total += matrix
        matrix = step@matrix
    return total/AGES


@cache
def work_curve(tag, sign, initial):
    # Read the exact 41-position Fourier impulse and the 512-position kinetic clock.
    kick = sign*(3*tag-1)
    fourier = balance.kick_probabilities(initial,kick)
    labels = np.rint(balance.ROTOR*np.fft.fftfreq(balance.ROTOR)).astype(int)
    clock = sum(fourier[i]*balance.clock_effect(int(k)) for i,k in enumerate(labels))
    support = tuple(sorted(set((initial+sign*(3*t-1))**2 for t in (0,1))))
    p = np.array([clock[b] for b in support])
    if abs(p.sum()-1)>1e-12:
        raise ValueError("unresolved energy")
    return support, p


def remote(p, rng, field=True):
    # Given this local sharp label the two instruments have independent fresh probes.
    weights = [1-p,p]
    ramsey = np.maximum(meter((0,1))[:,0],0)
    momentum = np.array([-1,2]) if field else np.array([0])
    joint = np.zeros((3,len(momentum)))
    for tag,weight in enumerate(weights):
        kick = 3*tag-1 if field else 0
        probabilities = balance.kick_probabilities(0,kick)[momentum % balance.ROTOR]
        joint += weight*ramsey[tag,:,None]*probabilities
    counts = draw(rng,joint)
    dark = mean([0,1], [int(counts.sum()-counts[1].sum()), int(counts[1].sum())])
    banks = {}
    work = [0.,0.,0.]
    if field:
        for sign in (-1,1):
            for initial in (-2,2):
                bins, first = work_curve(0,sign,initial)
                _, second = work_curve(1,sign,initial)
                hits = draw(rng, (1-p)*first+p*second).tolist()
                banks[f"{sign}/{initial}"] = {"E":list(bins), "draws":hits}
                multiplier = sign*(1 if initial==2 else -1)/16
                work = add(work, times(mean(bins,hits),multiplier))
    else:
        for sign in (-1,1):
            for initial in (-2,2):
                b = initial**2
                assert balance.clock_effect(initial)[b] > 1 - 1e-12
                banks[f"{sign}/{initial}"] = {"E":[b], "draws":[N]}
    return {"momentum_bins":momentum.tolist(),"clock_by_rotor":counts.tolist(),
            "work_clock":banks,"dark":dark,"work_in_bins":work}


def source_impulse_distribution(case):
    # Apply the actual mark-controlled Fourier phase to each received archive ray.
    # In a sharp sector the material ray factors off and every position amplitude
    # of the rotor retains the product of its source and reference contacts.
    stocks = case["word"][:1] if case["factor"]==1/3 else case["word"]
    refs = case["host"]
    n = len(stocks)
    x = np.arange(balance.ROTOR)
    amplitude = np.ones(balance.ROTOR,dtype=complex)
    for (tag, ray), exponent in [(item,3) for item in stocks]+[(item,-n) for item in refs]:
        z = embed(tag,ray)
        for i, position in enumerate(x):
            phase = np.exp(2j*np.pi*position*exponent/balance.ROTOR)
            material = (law.SECTORS[0]+phase*law.SECTORS[1]) @ z
            amplitude[i] *= np.vdot(z,material)
    probability = abs(np.fft.fft(amplitude/np.sqrt(balance.ROTOR),norm="ortho"))**2
    bins = np.rint(np.fft.fftfreq(balance.ROTOR)*balance.ROTOR).astype(int)
    allowed = abs(bins)<=3*n
    if probability[~allowed].sum()>1e-14 or abs(probability.sum()-1)>1e-12:
        raise ValueError("source contact lost flux or left its calibrated momentum range")
    prob = probability[allowed]/probability[allowed].sum()
    return {int(k):float(v) for k,v in zip(bins[allowed],prob,strict=True)},n


def source_balance(case, unit, rng):
    law_p,n = source_impulse_distribution(case)
    direct = balance.read_kicks(law_p,n,rng)
    direct["first_rotor_momentum_law"] = {str(k):v for k,v in law_p.items()}
    direct["in_unit"] = balance.in_units(direct, unit)["work_odd"]
    return direct


def one_case(case, arm, unit, gain, rng, field=True):
    weights = case["factor"]
    out = {}
    w = [mark(t) for t in case["word"]]
    h = [mark(t) for t in case["host"]]
    blank = case["background"]
    for port in PORTS:
        sigs = []
        for direction in (1,-1):
            p = 0.
            for x,y in zip(w,h,strict=True):
                x = x if case["present"] else blank
                y = y if case["connect"] and case["present"] else blank
                stock = np.full(12,blank,dtype=float)
                stock[0],stock[3] = (x,y) if direction==1 else (y,x)
                p += (averaged(arm) @ stock)[port]/3
            # Equivalent to drawing the committed slot uniformly on every trial.
            sigs.append(remote(min(1,max(0,p)),rng,field))
        q_work = ratio(minus(sigs[0]["work_in_bins"],sigs[1]["work_in_bins"]),unit)
        clock = ratio(minus(sigs[0]["dark"],sigs[1]["dark"]),gain)
        out[str(port)] = {"direct_and_reversed":sigs,
                          "clock":times(clock,3*weights*TIME_FACTOR),
                          "mechanical":times(q_work,3*weights*TIME_FACTOR)}
    return {"ports":out, "link":{k:minus(out["1"][k],out["8"][k])
                                for k in ("clock","mechanical")}}


def run():
    """Calibrate charge at the source and test its fixed remote field and work prediction."""
    cases, paths = sources()
    original = HERE.parents[1]/"observer_metrology/charge/results.json"
    raw = original.read_bytes()
    large_raw = (HERE.parent/"comparison_green/results.json").read_bytes()
    large_record = json.loads(large_raw)
    all_labs, summary = [],[]
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        unit = balance.read([1],[0,0,0],"distributed",rng)
        # The local mechanical response to a whole source mark fixes E-odd units.
        work_unit = unit["raw"]["work_odd"]
        standard = [remote(p,rng) for p in (0,1)]
        gain = minus(standard[1]["dark"],standard[0]["dark"])
        rows = {}
        for name,case in cases.items():
            src = source_balance(case,unit,rng)
            tag_audit = [native.material_signs(bit,v,rng) for bit,v in case["word"]+case["host"]]
            record = {"source":src,"material_checks":tag_audit,
                      "source_bits":[mark(s) for s in case["word"]],
                      "reference_bits":[mark(s) for s in case["host"]],
                      "stock_factor":case["factor"],"reference_connected":case["connect"],
                      "emission_active":case["present"],"background":case["background"]}
            for arm in ("retained","delivered"):
                coupled = one_case(case,arm,work_unit,gain,rng)
                expected = times(src["in_unit"],.1)
                coupled["source_forecast_link"] = expected
                coupled["residual"] = {k:minus(v,expected) for k,v in coupled["link"].items()}
                record[arm] = coupled
            if name=="positive_011":
                record["far_force_cut"] = one_case(case,"retained",work_unit,gain,rng,field=False)
            rows[name] = record
        all_labs.append({"seed":seed,"whole_mark_force_scale":unit,"local_clock_standards":standard,
                         "gain":gain,"cases":rows})
        summary.append({k:{arm:{m:val for m,val in v[arm]["link"].items()}
                           for arm in ("retained","delivered")} for k,v in rows.items()})
    # Uniformly randomize the sink address, assigning identical launches if it
    # equals home. Signed injection is then q (delta_home - uniform), exactly
    # the archived one-marker read. Linearity holds also with two marked stocks.
    board_transfer = {}
    for size in (20,80,320):
        old = [next(b for b in lab["boards"] if b["cells"]==size)["panels"]["0"]
               ["far_hop_fit"]["held_minus_forecast"] for lab in large_record["labs"]]
        bounds = [0,min(row[0] for row in old),max(row[1] for row in old)]
        by_source = {}
        for name in ("marked","clear","positive_011","conjugate_100"):
            q = [lab["cases"][name]["source"]["in_unit"] for lab in all_labs]
            covered = [q[0][0],min(g[1] for g in q),max(g[2] for g in q)]
            by_source[name] = product(covered,bounds)[1:]
        board_transfer[str(size)] = {"original_held_residual":bounds[1:],
                                     "adapted_charged_prediction":by_source}
    ref = json.loads(raw)
    return {"schema":"oph.mv.openwave.charge-transfer.v1", "archive_charge_sha256":sha256(raw).hexdigest(),
            "original_gateway_source_sha256":ref["gateway_source_sha256"],
            "archive_origins":{str(k):{"sites":v[1],"word":list(v[2]),
                                     "rays":[np.real(t).tolist() for t in v[3]]}
                              for k,v in paths.items() if k in (1,2)},
            "federation_sha256":sha256(large_raw).hexdigest(),
            "uniform_sink_transfer_from_held_boards":board_transfer,
            "remote_shots":N,"ages":AGES,"ports":list(PORTS),"summary":summary,"labs":all_labs}


if __name__=="__main__":
    run_cli(__file__,run)

