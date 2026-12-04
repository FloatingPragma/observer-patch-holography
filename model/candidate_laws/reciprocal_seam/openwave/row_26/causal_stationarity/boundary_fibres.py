"""Count independent paired boundary records on three matched native screen cuts."""
import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from itertools import product
from pathlib import Path
import json
import mmap
import struct

from ...row_02.defect_comparison.particle_catalogue.screen_geometry import screen_coordinates
from model.experiments.joined_seam.replay import (
    DOUBLE, VACANT, WEAK_DOWN, WEAK_UP, charged_write,
)

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[6]
CAMERA = ROOT/"large-defect-collider/docs/LSS/data/player-electric/face.json"
ARCHIVE = Path("/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations")


def require(test, reason):
    if not test:
        raise ValueError(reason)


def sha(raw):
    return sha256(raw).hexdigest()


def mounted_receipts(archive, expected, chart, owners):
    root=archive/"level202-r3000"
    manifest=(root/"manifest.json").read_bytes()
    require(sha(manifest)==expected,"Different mounted manifest")
    m=json.loads(manifest)
    widths={"keys.u64":8,"neighbors.u32":12,"reverse.u8":3,"ports.u8":3,"rows.u8":48,"core-mask.u8":1}
    from contextlib import ExitStack
    with ExitStack() as ctx:
        files={}
        for file in widths:
            p=root/"material"/file
            require(p.stat().st_size==m["files"]["level202-r3000/material/"+file]["bytes"],"Wrong material extent")
            files[file]=ctx.enter_context(mmap.mmap(ctx.enter_context(p.open("rb")).fileno(),0,access=mmap.ACCESS_READ))
        def take(file,i):
            w=widths[file]
            return files[file][w*i:w*(i+1)]
        selected=b""
        for offset in sorted(owners):
            own=chart[offset]
            i=own[2]
            require(struct.unpack("<Q",take("keys.u64",i))==(offset,) and take("core-mask.u8",i)==b"\x01","Wrong native reporting owner")
            r=take("rows.u8",i)
            require(list(r[4:7])==own[6] and list(take("ports.u8",i))==own[3] and
                    list(take("reverse.u8",i))==own[5],"Wrong comparison record")
            for s,k in enumerate(struct.unpack("<III",take("neighbors.u32",i))):
                peer=own[4][s]
                require(k==chart[peer][2],"Wrong neighbor")
                b=own[5][s]
                require(struct.unpack("<III",take("neighbors.u32",k))[b]==i and take("reverse.u8",k)[b]==s,
                        "Wrong reciprocal cut port")
            selected+=b"".join(take(f,i) for f in widths)
        return sha(selected)


def sides(owners,chart):
    return sorted((a,b) for a in owners for b in chart[a][4] if b not in owners)


def connected(owners, chart):
    visited={min(owners)}
    while True:
        nxt=visited|{v for u in visited for v in chart[u][4] if v in owners}
        if nxt==visited:
            return nxt==owners
        visited=nxt


def each_endpoint(input_word):
    pairs = []
    for bit in input_word:
        a,b = (DOUBLE,VACANT) if bit else (VACANT,DOUBLE)
        outward,returned=charged_write(a,b),charged_write(b,a)
        verified=[]
        for (coin,collar,left,right),amplitude in outward.items():
            if (left,right)!=(WEAK_UP,WEAK_DOWN):
                continue
            copied=[t for t in returned if t == (coin,-collar,left,right)]
            require(len(copied)==1 and returned[copied[0]]**2==amplitude**2 and amplitude**2==Fraction(1,4),
                    "The opposite owner does not attest this coin")
            verified.append((coin,copied[0][0]))
        pairs.append(verified)
    return [(tuple(c[0] for c in row),tuple(c[1] for c in row)) for row in product(*pairs)]


def count_bits(bank,which):
    # The receipt already contains every accepted native branch on the
    # fixed matched stock exit, with equal weights on the two coin draws.
    projected=[(tuple(a[i] for i in which),tuple(b[i] for i in which)) for a,b in bank]
    masks={b for _,b in projected}
    multiplicities=[sum(b==mask for _,b in projected) for mask in sorted(masks)]
    require(len(set(multiplicities))==1,"Did not select a uniform boundary record")
    copies={inside:{outside for a,outside in projected if a==inside} for inside,_ in projected}
    return len(masks),[str(Fraction(x,len(bank))) for x in multiplicities],max(map(len,copies.values()))


def run(archive):
    raw=(HERE/"selected-reference.json").read_bytes()
    ref=json.loads(raw)
    base_raw=(HERE.parent.parent/"row_19/two-collar-source.json").read_bytes()
    require(sha(base_raw)==ref["mountedWiringReceiptSha256"],"Wrong matched source")
    base=json.loads(base_raw)
    camera=CAMERA.read_bytes()
    require(sha(camera)==base["cameraSha256"],"Wrong camera")
    chart={r[0]:r for r in json.loads(camera)["nodes"]}
    clip=set(base["ownerOffsetsInOrder"])
    cells=clip|{b for a in clip for b in chart[a][4]}
    require(cells<=chart.keys() and None not in cells,"Comparison goes beyond camera")
    mounted=mounted_receipts(archive,ref["manifestSha256"],chart,clip)
    xy={a:tuple(map(int,x)) for a,x in zip(sorted(cells),screen_coordinates("l202",sorted(cells)),strict=True)}
    require(all(sum(pos)==3*2**16 for pos in xy.values()),"A port leaves the declared equilateral screen chart")
    for a in clip:
        for b in chart[a][4]:
            v=[u-y for u,y in zip(xy[a],xy[b],strict=True)]
            require(sum(x*x for x in v)==6,"Cell separation differs in the equilateral chart")
    pairs=[(x["a"],x["b"]) for x in ref["births"]]
    joined=[]
    for f in ref["noReset"]:
        bank=each_endpoint(f["input"])
        require({x[0] for x in bank}=={tuple(w) for w in f["acceptedCoinPairs"]},
                "The independent native generators disagree on allowed words")
        joined.append(bank)
    records={}
    # Fix the smallest connected region size that permits both matched
    # birth edges to cross. One triangular cell cannot cut two disjoint
    # birth edges. Two cells sharing a side can.
    for owners in combinations(sorted(clip),2):
        inside=set(owners)
        if not connected(inside,chart):
            continue
        boundary=sides(inside,chart)
        require(len(boundary)==4,"Wrong unit-side perimeter")
        selected=[i for i,(a,b) in enumerate(pairs) if (a in inside)!=(b in inside)]
        info={count_bits(bank,selected)[0] for bank in joined}
        require(len(info)==1,"Input arm changes the count")
        words,law,conditional=count_bits(joined[0],selected)
        # Check every projected output probability for every input, not
        # just the one-arm support count.
        require(all(count_bits(bank,selected)==(words,law,conditional) for bank in joined),
                "Input arm changes boundary probabilities")
        require(words==2**len(selected) and conditional==1,"A duplicate added a record")
        records.setdefault(len(selected),{"owners":owners,"native_perimeter_sides":boundary,
          "independently_compared_birth_slots":selected,
          "new_coin_word_options_given_only_sharp_interior":words,
          "record_weights_given_matched_exit":law,
          "exterior_options_given_interior_node_has_same_coin_copy":conditional})
    require(set(records)=={0,1,2},"Three independent cut controls missing")
    fit=records[1]["new_coin_word_options_given_only_sharp_interior"]//records[0]["new_coin_word_options_given_only_sharp_interior"]
    held=records[1]["new_coin_word_options_given_only_sharp_interior"]*fit
    require(held==records[2]["new_coin_word_options_given_only_sharp_interior"],"Held geometry/control failed")
    return {"manifest_sha256":ref["manifestSha256"],"reference_sha256":sha(raw),
            "mounted_core_rows_sha256":mounted,"camera_sha256":sha(camera),
            "survey":"Two equilateral-chart carrier triangles and four unit boundary sides in every arm; neither bulk proper volume nor bulk proper area is inferred.",
            "cuts":records,"calibration":"0 and 1 witnessed independent coin channels","held_predicted_word_count":held}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive",type=Path,default=ARCHIVE)
    parser.add_argument("--verify",action="store_true")
    args=parser.parse_args()
    output=json.dumps(run(args.archive),indent=2,ensure_ascii=False)+"\n"
    if args.verify:
        require((HERE/"boundary-fibres.json").read_text()==output,"Cut comparison differs")
        print("Verified three equal-perimeter native cuts, the held four-word count and the duplicate-copy exclusion.")
    else:
        print(output,end="")


if __name__=="__main__":
    main()
