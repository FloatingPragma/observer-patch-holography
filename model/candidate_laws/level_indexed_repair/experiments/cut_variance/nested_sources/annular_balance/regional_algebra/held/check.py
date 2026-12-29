"""Score the five frozen questions against genuine held observer journals."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
FROZEN = "b7d5e009988554f98bf11b68da2cf52734c49c2ec98aff674c037788dee99884"


def read(directory):
    spec = HERE.parent / "read.py"
    assert sha256(spec.read_bytes()).hexdigest() == FROZEN, "Discovery reader changed"
    reader = run_path(str(spec))
    load = reader["load"]
    shared = run_path(str(directory.parent.parent / "shared" / "measure.py"))
    classes = shared["classes"]
    meta = load(directory.parent.parent / "books-202-1500.json.gz")
    sites = {int(h): data for h, data in meta["sites"].items()}
    rims = list(shared["rims"](sites, meta["sink"]))
    archives = {seed:rec["arms"] for seed, rec in load(directory / "books.json.gz").items()}
    archives.update(load(HERE / "books.json.gz"))
    gates = {3: [((19,34),(0,0,1)), ((9,20),(1,0)), ((25,42),(0,1,0,1))],
             4: [], 5: [((1,4),(0,1,0,1)), ((1,4),(0,1,0,1,0,1))]}
    out = {}
    for cut in (3,4,5):
        _, rim = rims[cut]
        cohorts = [sorted(set(g)) for g in zip(*rim)]
        rows = []
        for seed, archive in sorted(archives.items()):
            for mask in range(8):
                for donor in (0,3):
                    book = {int(h):bytes.fromhex(tape) for h,tape in archive[f"{mask}/{donor}"].items()}
                    sides = [tuple(book.get(h,b"") for h in cohort) for cohort in cohorts]
                    transcripts = []
                    for u,v in rim:
                        contacts = [sites[h]["near"] + sites[h]["priority"] for h in (u,v)]
                        outer = shared["entries"](book.get(v,b""),u,contacts[1])
                        inner = shared["entries"](book.get(u,b""),v,contacts[0])
                        assert outer == (inner[1],inner[0],bytes(w^1 for w in inner[2]))
                        transcripts.append(inner)
                    doors = tuple(x[2] for x in transcripts)
                    flags = [reader["flags"](cut,side,book,rim,transcripts,sites) for side in (0,1)]
                    active = [doors[rim.index(pair)] == bytes(62+b for b in pattern)
                              for pair, pattern in gates[cut]]
                    rows.append((seed,mask,donor,*sides,doors,*flags,active))
        for title, enroll in dict(opening1507=("1507",), opening1508=("1508",),
                                   held=("1507","1508"), all=tuple(archives)).items():
            cases = [r for r in rows if r[0] in enroll]
            _,_,_,left,right,door,fi,fo,active = zip(*cases)
            common = reader["intersection"](left,right,classes)
            di, do = list(zip(door,fi)), list(zip(door,fo))
            refined = reader["intersection"](di,do,classes)
            disagreements = [[list(row[:3]) for row, a,b in zip(cases,fi,fo) if a[j]!=b[j]]
                             for j in range(len(fi[0]))]
            valid = [j for j, bad in enumerate(disagreements) if not bad]
            direct = [(d,tuple(f[j] for j in valid)) for d,f in di]
            assert shared["refines"](common,refined)
            assert shared["refines"](refined,classes(direct))
            assert shared["refines"](classes(direct),classes(door))
            counts = [len(c) for c in (common,refined,classes(direct),classes(door))]
            out[f"{title}/{cut}"] = dict(classes=counts, errorsByFlag=disagreements,
                positiveCounts=[[sum(f[j] for f in seq) for seq in (fi,fo)]
                                for j in range(len(fi[0]))],
                gateFired=[sum(g[j] for g in active) for j in range(len(fi[0]))],
                retained=valid,
                jointAgrees=not any(disagreements),
                complete=fi==fo and classes(di)==common)
    return out


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("annular_balance", type=Path, nargs="?", default=HERE.parents[1])
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    text = json.dumps(read(args.annular_balance.resolve()), indent=2, sort_keys=True)+"\n"
    archive = HERE / "results.json"
    if args.record:
        archive.write_text(text)
    assert archive.read_text()==text
    print("Verified each frozen flag and the four common partitions on both held openings.")
