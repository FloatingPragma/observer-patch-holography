"""Order-only interferometer. Exact sums over compiled sharp paths, no sampling."""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
import json
from pathlib import Path
import subprocess

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
spec = spec_from_file_location("joint", LAW / "openwave/row_12/joint_returns/joint_returns.py")
joint = module_from_spec(spec)
spec.loader.exec_module(joint)
# Ring sites 0 and 1, 2 and 3. Each ordered pair consists of distinguishable labels.
SETTINGS = [
    ([4, 0, 1, 2], 1, 1),
    ([2, 3, 5, 0], 1, 1),
    ([1, 0, 5, 0], 3, 1),
    ([1, 0, 5, 0], 6, 2),
    ([1, 0, 1, 5], 4, 1),
    ([1, 0, 1, 5], 8, 2),
    ([1, 0, 5, 0], 0, 0),
    ([6, 4, 5, 0], 1, 1),
    ([6, 5, 4, 0], 1, 1),
    ([6, 0, 4, 5], 1, 1),
    ([6, 0, 4, 5], 2, 2),
]
# Comparison harness only. All values in sixths. Unused double set by additivity.
RULES = {
    "deployed": (0,2,2,2,0,-6), "same_halves": (0,2,2,2,-3,-3),
    "per_load_shift": (0,5,5,5,3,-3), "whole_colour": (0,6,6,6,0,-6),
    "opposite_colour": (0,-2,-2,-2,0,-6), "unequal_colours": (0,2,2,3,0,-6),
    "half_colour": (0,3,3,3,0,-6), "twice_gain": (0,4,4,4,0,-12),
    "zero": (0,0,0,0,0,0), "quarters": (0,-1,-1,-1,-3,-9),
    "relabelled": (0,2,2,2,-6,0),
    "integer_halves": (0,4,4,4,-6,-6), "matched_quarters": (0,4,4,4,-3,-9),
    "reversed_double": (0,2,2,2,0,-6,6),
    "fourfold": (0,8,8,8,0,-24), "integer_quarters": (0,8,8,8,-6,-18),
}


def require(test, message):
    if not test:
        raise ValueError(message)


def route(n, k, m):
    """Adjacent sorting on the periodic lift. Winding differences k and m."""
    w = [(k+1)//2, -(k//2), m//2, -((m+1)//2)] + [0]*(n-4)
    w[-1] = -sum(w)
    target = [i+n*r for i,r in enumerate(w)]
    steps = []
    while True:
        for i in range(n):
            j = (i+1)%n
            wrap = n if j == 0 else 0
            if target[i] > target[j]+wrap:
                target[i],target[j] = target[j]+wrap,target[i]-wrap
                steps.append(i)
                break
        else:
            break
    require(target == list(range(n)), "nonidentity")
    # Follow unique tokens even at vacancies.
    tokens, lift = list(range(n)), [0]*n
    for i in steps:
        j = (i+1)%n
        lift[tokens[i]] += 1
        lift[tokens[j]] -= 1
        tokens[i], tokens[j] = tokens[j], tokens[i]
    require(tokens == list(range(n)) and lift == [r*n for r in w], "winding")
    return steps


def setup(ring):
    n = len(ring)
    for start,k,m in SETTINGS:
        steps = route(n,k,m)
        for mask,turn in product(range(4), repeat=2):
            yield dict(ring=ring, start=start+[0]*(n-4), steps=steps, mask=mask, turn=turn)


def variant(case, q):
    if len(q)==6:
        q = (*q,q[4]+q[5])
    stocks = list(case["start"])
    size = len(stocks)
    flux = [0]*size
    def swap(i):
        j = (i+1)%size
        flux[i] += F(q[stocks[j]]-q[stocks[i]],2)
        stocks[i], stocks[j] = stocks[j], stocks[i]
    for i in (0,2):
        if case["mask"] & (1 << (i//2)):
            swap(i)
    for i in case["steps"]:
        swap(i)
    for i in (2,0):
        if case["turn"] & (1 << (i//2)):
            swap(i)
    return dict(end=stocks, flux=flux)


def read_cases(cases, results, width, record_path=False):
    """Each of the sixteen histories has modulus 1/4 before the path sum."""
    require(len(cases) == len(results) == 16, "missing history")
    bins = defaultdict(complex)
    for case, result in zip(cases, results):
        mask, turn = case["mask"], case["turn"]
        phase = 1j**((mask.bit_count()-turn.bit_count())%4)
        order = 0
        for i in (0,2):
            source = case["start"][i:i+2]
            pair = result["end"][i:i+2]
            require(source[0] != source[1] and pair in (source,source[::-1]), "unreadable pair")
            if pair != source:
                order |= 1 << (i//2)
        require(result["end"][4:] == case["start"][4:], "bystander")
        for r in range(width):
            bins[order,tuple(x+r for x in result["flux"]),mask if record_path else None] += phase
    # Gaussian integer amplitudes here have components of magnitude at most 4.
    counts = [0]*4
    for (order,_,_),z in bins.items():
        counts[order] += int(z.real)**2 + int(z.imag)**2
    require(sum(counts) == 16*width, "norm")
    return [F(c,16*width) for c in counts]


def means(p):
    require(len(p)==4 and min(p)>=0 and sum(p)==1, "probability")
    return tuple(sum(x*(-1)**((i&mask).bit_count()) for i,x in enumerate(p))
                 for mask in (1,2,3))


def parent_gap(single, doubled):
    """No identification of a neutral label or colour. Two settings suffice."""
    a,b,r = means(single)
    x,y,_ = means(doubled)
    gap = 1+(x+y)/2-2*r
    require(gap>=0, "incompatible gap readings")
    return dict(witness=gap, parent=a, difference=b, whole=(gap==0 and a<1))


def decode(tables):
    """Only measured probabilities ordered ++, -+, +-, -- enter this inverse."""
    s = list(map(means,tables))
    cost = [1+(s[j+1][0]+s[j+1][1])/2-2*s[j][2] for j in (2,4)]
    require(min(cost)>=0, "incompatible settings")
    upper, c12 = s[0][:2]
    c23, lower = s[1][:2]
    weak = parent_gap(tables[9],tables[10])
    # The three partitions of four labels. Both comparisons in the matching
    # partition must return perfectly. This does not assume d = u + l.
    equal_pairs = [s[i][:2]==(1,1) for i in (7,8)]
    direct = dict(perfect=equal_pairs, whole=(sum(equal_pairs)==1 and s[9][0]<1))
    return dict(weak=weak,direct=direct,equalities=[upper,c12,c23], lower=lower, costs=cost,
                idle=s[6], matches=(upper==c12==c23==1 and lower<1
                                    and weak["whole"] and direct["whole"] and cost==[0,0] and s[6]==(1,1,1)))


def measure(cases, outputs, width=1, marker=False):
    tables = [read_cases(cases[i:i+16],outputs[i:i+16],width,marker)
              for i in range(0,len(cases),16)]
    return dict(order=tables, decoded=decode(tables))


def launch_paths(cases):
    # The last two settings have the parent on pair one and the two products
    # on pair two. Both observed product orders are retained.
    paths = cases[-32:]
    return paths + [dict(c, start=c["start"][:2]+[5,4]+c["start"][4:]) for c in paths]


def verify_launches(cases, outputs, births, expected):
    require(len(births)==8 and len(outputs)==64,"incomplete launches")
    for opening in ([0,6],[6,0]):
        subset = [b for b in births if b["opening"]==opening]
        require(len({(tuple(b["order"]),b["coin"]) for b in subset})==4,"missing coin")
    for b in births:
        require([b["a"],b["b"]]==cases[0]["ring"][2:4], "different source")
        i = 0 if b["order"]==[4,5] else 32
        shifted = []
        for c,x in zip(cases[i:i+32],outputs[i:i+32]):
            require(c["start"][2:4]==b["order"], "branch")
            flux = list(x["flux"])
            flux[2] += b["delta"]
            shifted.append(dict(end=x["end"],flux=flux))
        for width,r in expected.items():
            for h in (0,16):
                order = read_cases(cases[i+h:i+h+16],shifted[h:h+16],width)
                require(order == r["order"][9+h//16],"branch dependence")


def replay(ldc, archive=None):
    manifest = sha256((LAW/'runs/manifest.json').read_bytes()).hexdigest()
    require(manifest == "dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a",
            "release")
    rings = joint.circuits(archive)
    all_cases = [c for ring in rings for c in setup(ring)]
    paths = [c for ring in rings for c in launch_paths(list(setup(ring)))]
    native = json.loads(subprocess.check_output(["node",HERE/"walk.mjs",ldc],
                        input=json.dumps(dict(cases=all_cases+paths,rings=rings)).encode()))
    outputs = native.pop("cases")
    extra = outputs[len(all_cases):]
    outputs = outputs[:len(all_cases)]
    require(outputs == [variant(c,RULES["deployed"]) for c in all_cases], "column disagreement")
    schedules, reference = {}, None
    count = 16*len(SETTINGS)
    for i,ring in enumerate(rings):
        cases = all_cases[count*i:count*(i+1)]
        sharp = outputs[count*i:count*(i+1)]
        schedules[len(ring)] = [c["steps"] for c in cases[::16]]
        record = {}
        for width in (1,13):
            actual = measure(cases,sharp,width)
            controls = {}
            for name,q in RULES.items():
                result = measure(cases,[variant(c,q) for c in cases],width)
                require(result["decoded"]["matches"] == (name in ("deployed","twice_gain","fourfold")),name)
                expected = name not in ("same_halves","per_load_shift","zero","quarters",
                                        "integer_halves","matched_quarters","integer_quarters")
                require(result["decoded"]["weak"]["whole"] == expected, name)
                require(result["decoded"]["direct"]["whole"] ==
                        (expected and name!="reversed_double"),"absolute comparison")
                if name=="deployed":
                    require(actual == result, "native")
                else:
                    controls[name] = result["decoded"]
            controls["record_path"] = measure(cases,sharp,width,True)["decoded"]
            require(not controls["record_path"]["matches"],"copy invisible")
            record[width] = dict(**actual,controls=controls)
        verify_launches(paths[64*i:64*i+64],extra[64*i:64*i+64],
                        native["births"][8*i:8*i+8],record)
        if reference is None:
            reference = record
        require(record == reference, "ring disagreement")
    return dict(release=joint.RUN, manifest_sha256=manifest, level1=joint.LEVEL1,
                level202=joint.LEVEL202, collider=native, rings=rings, settings=SETTINGS,
                steps=schedules, order="++ -+ +- --", widths=reference)


if __name__=="__main__":
    p = ArgumentParser()
    p.add_argument("--ldc",type=Path,default=LAW.parents[3]/"large-defect-collider")
    p.add_argument("--archive",type=Path)
    p.add_argument("--write",action="store_true")
    args=p.parse_args()
    receipt = replay(args.ldc,args.archive)
    path=HERE/"readings.json"
    text=json.dumps(receipt,indent=2,default=str)+"\n"
    if args.write:
        path.write_text(text)
    else:
        require(path.read_text()==text,"changed receipt")
    print(receipt["collider"]["calls"], "exchanges and",len(receipt["collider"]["births"]), "strict terms")
    for n,r in receipt["widths"].items():
        print(n, r["decoded"], [means(x) for x in r["order"]])
