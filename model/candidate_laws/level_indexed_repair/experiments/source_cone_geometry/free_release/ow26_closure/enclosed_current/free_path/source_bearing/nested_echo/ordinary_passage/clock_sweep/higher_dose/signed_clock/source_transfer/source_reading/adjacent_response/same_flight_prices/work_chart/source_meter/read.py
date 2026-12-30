"""Decode source and free-flight predictions before reading the donor or the later flight."""
from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
METER = HERE.parents[1]
P = run_path(str(METER/"forecast.py"))


def read(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def contacts(path,site):
    return tuple((a,b) for a,u,b in zip(path,path[1:],path[2:]) if u==site)


def answers(key,row):
    payer,budget = key.split("/")
    path = tuple(row["flight"])
    return {"source":payer, "budget":int(budget), "pair":key, "flight":path,
            "first_exit":path[1], **{f"contacts_{u}":contacts(path,u) for u in (7,18,35,52)}}


def decode(source_books,sites,indices,catalogue):
    """This function has no input for a funding label or any subsequent probe reading."""
    codes = defaultdict(list)
    for case,row in catalogue.items():
        codes[tuple(row["counts"][i] for i in indices)].append(case)
    choices = {}
    for trial,words in source_books.items():
        counts = []
        for i in indices:
            tape = bytes.fromhex(words.get(str(sites[i]),""))
            assert all(0 <= op < 6 for op in tape)
            received = sum(op>=3 for op in tape)
            assert len(tape)==2*received  # occupied nonpayers after clearance
            counts.append(received)
        choices[trial] = tuple(sorted(codes.get(tuple(counts),())))
    return choices


def check_report(catalogue,choices,truth,expected):
    groups = set(choices[t] for t in truth)
    assert all(groups) and len(groups)==expected["codes"]
    assert sorted(list(g) for g in groups if len(g)>1)==expected["aliases"]
    sample = set(truth.values())
    collisions = sum(sum((a in sample or b in sample) for j,a in enumerate(g) for b in g[j+1:])
                     for g in groups)
    assert collisions==expected["collision_pairs"]
    result = Counter()
    for trial,key in truth.items():
        matches = choices[trial]
        assert key in matches
        possible = [answers(k,catalogue[k]) for k in matches]
        for field in possible[0]:
            result[field] += len({r[field] for r in possible}) == 1
    assert dict(result)==expected["determined"]
    return result


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    forecast = json.loads((HERE/"forecast.json").read_text())
    archive = read(HERE/"books.json.gz")
    sites,rows = forecast["sites"],forecast["cases"]
    catalogues = {"all":rows,
                  "historical":{k:v for k,v in rows.items() if int(k.split("/")[1]) in (6,12,24)},
                  "held":{k:v for k,v in rows.items() if int(k.split("/")[1]) not in (0,6,12,24)}}
    catalogues["held_in_full_catalogue"] = rows
    # Freeze all candidate answers from just the exterior local words for each trial.
    codes = {(scope,label):decode(archive["source_books"],sites,indices,cat)
             for scope,cat in catalogues.items() for label,indices in forecast["panels"].items()}
    data,roster,*_ = P["P"]["inputs"]()
    training = read(METER/"books.json.gz")
    for key,row in training["roster"].items():
        assert int(key) not in roster or roster[int(key)]==row
        roster[int(key)] = row
    blank = read(METER.parent/"books.json.gz")["97"]["12-14"]["12"]
    assert archive["source_books"].keys()==archive["probe_books"].keys()==archive["funding"].keys()
    truth = {}
    for trial,(donor,amount) in archive["funding"].items():
        key = f"{'blank' if donor is None else donor}/{amount}"
        truth[trial] = key
        source = archive["source_books"][trial]
        if amount in (6,12,24):
            assert source==training["books"]["97"]["bids"][str(amount)][str(donor)]
        future = archive["probe_books"][trial]
        if donor is None:
            assert amount==0 and not source and future==blank
        counts = [sum(op>=3 for op in bytes.fromhex(source.get(str(u),""))) for u in sites]
        path,_ = P["F"]["P"]["FREE_READ"]["recorded_route"](12,future,roster,data["sink"])
        assert counts==rows[key]["counts"] and path==rows[key]["flight"]
    assert len(truth)==len(set(truth.values()))==len(rows)==58
    for scope,cat in catalogues.items():
        target = catalogues["held"] if scope=="held_in_full_catalogue" else cat
        exposed = {t:k for t,k in truth.items() if k in target}
        for label in forecast["panels"]:
            assessment = check_report(cat,codes[scope,label],exposed,forecast["report"][scope][label])
            if label=="primary":
                print(scope,len(exposed),"primary panel separately identified",
                      {k:assessment[k] for k in ("source","pair","flight","first_exit")})
    # At least one indistinguishable clock word conceals a different later free flight.
    aliases = forecast["report"]["all"]["primary"]["aliases"]
    assert any(len({tuple(rows[k]["flight"]) for k in cell})>1 for cell in aliases)
    print("All complete free flights, six exterior clock increments, aliases and blank controls reproduced.")


if __name__ == "__main__":
    main()
