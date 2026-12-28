"""Blindly group the panel books, then check sources, original authors and solvency."""
import argparse
from collections import Counter
from fractions import Fraction
import gzip
from itertools import pairwise
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT))
from matter.neutral_pair.read import append_books, read  # noqa: E402

PANEL = (7,8,20)
PATHS = {
    22:[22,21,6,9,4,1,2,7], 24:[24,9,4,1,2,7], 28:[28,15,10,1,2,7], None:[]
}


def load(name):
    return json.loads(gzip.decompress((HERE/name).read_bytes()))


def blind(records):
    answers = {}
    for order, bank in records.items():
        readings = {}
        for token, arm in bank["trials"].items():
            cut = arm["enrolled"]
            at7 = cut["7"]
            for v in ("8","20"):
                assert cut[v] == dict(words="",marks=[0,0],originals=[])
            words = bytes.fromhex(at7["words"])
            if words:
                assert len(words) == 1 and words[0] >> 3 == 7
                assert bank["intake"][7][words[0]%8-3] == 2
                assert len(at7["originals"]) == 1
                a, b, author, credit = at7["originals"][0]
                assert (a,b,credit) == (0,1,1)
            else:
                assert not at7["originals"]
                author = None
            outcomes = {}
            for name, fork in arm["continuations"].items():
                n = fork["grants"]
                selected = {"one":1,"two":2,"adaptive":1+int(author==15)}[name]
                assert n == selected
                views = fork["panel"]
                hits = []
                for u in (8,20):
                    witness = views[str(u)]
                    ticket = bytes.fromhex(witness["words"])
                    if ticket:
                        assert len(ticket) == 1 and bank["intake"][u][ticket[0]%8-3] == 7
                        assert ticket[0]>>3 == (7 if words else 0)
                        assert witness["originals"] == at7["originals"]
                        hits.append(u)
                assert hits == [8,20][:max(0,n-int(not words))]
                outcomes[name] = hits
            readings[token] = dict(author=author, tasks=outcomes)
        answers[order] = readings
    return answers


def tapes(frame):
    return {str(u):w for u,w in enumerate(frame) if w}


def audit():
    visible = load("panel.json.gz")
    answer = blind(visible)
    key = load("key.json.gz")
    cal = ROOT.parent / "local_service/screening/neutral_field/spatial_response/charge_period/equal_response"
    real = json.loads((cal/"readings.json").read_text())["calibration"]
    q = [Fraction(k,real["primitiveMultiplier"]) for k in real["primitiveCoefficients"]] + [0]
    meter = runpy.run_path(str(HERE.parent/"read.py"))
    result = {}
    for order, bank in visible.items():
        doors, intake = bank["doors"], bank["intake"]
        n = len(doors)
        assert n == 38 and all(3*q[u] - sum(q[v] for v in row) == (u==2)
                               for u,row in enumerate(doors))
        channels = meter["channels"](doors)
        _, w3, offsets3 = channels[-1]
        w2 = [a^b for a,b in zip(channels[2][1], channels[4][1], strict=True)]
        offsets2 = [[0, (w2[u]-w2[a])%2, (2*w2[u]-w2[a]-w2[b])%2] for u,(a,b,c) in enumerate(doors)]
        roster = {str(u):(row,intake[u]) for u,row in enumerate(doors)}
        grouped = {}
        values = {}
        compact = {}
        for token, source in key[order]["trials"].items():
            u, mode = source["source"], source["mode"]
            path = PATHS[u]
            cut = bank["trials"][token]
            reported = answer[order][token]
            words = tapes(source["flight"])
            edges, events = read(words,roster)
            assert edges == Counter(pairwise(path))
            # Every working relay began with one; occupied holdings remain one at clearance.
            # 7 began vacant. The paid standard distinguishes its occupation from the blank.
            present = int(bool(reported["tasks"]["one"]))
            assert present == int(u is not None)
            delta_stock = [int(i==7)*present for i in range(n)]
            grants = delta_stock.copy()
            for (payer,payee), multiplicity in edges.items():
                grants[payer] += multiplicity
                grants[payee] -= multiplicity
            assert grants == [int(i==u) for i in range(n)]
            initial = key[order]["openingSides"]
            sides = initial.copy()
            marks = source["initialMask"].copy()
            originals = [{} for _ in doors]
            clocks = Counter()
            for payer,payee in pairwise(path):
                side = doors[payer].index(payee)
                assert sides[payer] == side
                sides[payer] = (side+1)%3
                entry = next(x[2] for x in events[payee] if x[0])
                clocks[payee] += 1
                assert bytes.fromhex(words[str(payee)])[entry-1]>>3 == marks[payer]
                joined = marks[payee] | marks[payer]
                if joined != marks[payee] and joined.bit_count() == 2:
                    pair = tuple(i for i in range(5) if joined & (1<<i))
                    originals[payee][pair] = (payee,clocks[payee])
                for pair,stamp in originals[payer].items():
                    originals[payee].setdefault(pair,stamp)
                marks[payee] = joined
            for station in PANEL:
                report = cut["enrolled"][str(station)]
                assert report["words"] == words.get(str(station),"")
                assert report["originals"] == [list(k+v) for k,v in sorted(originals[station].items())]
                assert report["marks"] == [0,0]
                fields = source["responseFields"][str(station)]
                assert fields["stock"] == delta_stock[station]
                assert fields["side"] == sides[station] and fields["mask"] == marks[station]
                assert fields["credits"] == clocks[station] and fields["debits"] == 0
                assert fields["sent"] == [0,0,0]
            for name, action in source["tasks"].items():
                task = tapes(action)
                paid, actions = read(task,roster,words)
                assert paid == Counter((7,v) for v in reported["tasks"][name])
                full = append_books(words,task)
                for w in PANEL:
                    assert cut["continuations"][name]["panel"][str(w)]["words"] == full.get(str(w),"")
                for v in reported["tasks"][name]:
                    assert actions[v][0][:4] == (True,7,1,1)
            observed = []
            for modulus, weight, offsets in ((3,w3,offsets3),(2,w2,offsets2)):
                charge = sum(w*d for w,d in zip(weight,delta_stock)) + sum(
                    offsets[i][sides[i]]-offsets[i][initial[i]] for i in range(n))
                charge %= modulus
                assert charge == sum(g*w for g,w in zip(grants,weight))%modulus
                observed.append(-1 if modulus==3 and charge==2 else charge)
            response = str(sum(g*w for g,w in zip(grants,q)))
            s = str(u)
            values[s] = [*observed,response]
            assert values[s] == {22:[-1,1,"677/2160"],24:[0,0,"497/2160"],
                                 28:[1,1,"497/2160"],None:[0,0,"0"]}[u]
            expected_author = None if u is None else 1 if mode=="common" else 15 if u==28 else 9
            assert reported["author"] == expected_author
            if u is not None:
                assert events[7][0] == (True,2,1,1,(2,0,1))
                for setting in ("one","two"):
                    compact.setdefault(setting,tuple(cut["continuations"][setting]["panel"][str(w)]["words"] for w in PANEL))
                    assert compact[setting] == tuple(cut["continuations"][setting]["panel"][str(w)]["words"] for w in PANEL)
            signature = json.dumps([cut,source["responseFields"]],sort_keys=True)
            grouped.setdefault(signature,[]).append(f"{mode}/{s}")
        classes = sorted(sorted(x) for x in grouped.values())
        assert sorted(map(len,classes)) == [1,2,2,3]
        result[order] = dict(sourceReadings=values, completePanelClasses=classes,
                             blinded=answer[order])
    return result


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--blind-only",action="store_true")
    cli.add_argument("--record",action="store_true")
    args = cli.parse_args()
    if args.blind_only:
        print(json.dumps(blind(load("panel.json.gz")),indent=2))
    else:
        result = json.dumps(audit(),sort_keys=True,indent=2)+"\n"
        path = HERE/"readings.json"
        if args.record:
            with path.open("x") as out:
                out.write(result)
        assert path.read_text() == result
        print("16 sealed choices, 48 post-capture tasks and every bilateral ticket verified.")
