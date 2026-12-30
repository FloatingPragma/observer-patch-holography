"""Blind prediction from observed passive port totals, followed by funded and free-flight checks."""
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "read.py"))
METER = HERE.parents[2]


def infer(sources,rows,indices,sites):
    codes = {}
    for name,row in rows.items():
        signature = tuple(row["counts"][i] for i in indices)
        codes.setdefault(signature,[]).append(name)
    prediction = {}
    for trial,book in sources.items():
        counts = []
        for u in sites:
            tape = bytes.fromhex(book.get(str(u),""))
            assert all(token<6 for token in tape)
            channels = [tape.count(i) for i in (3,4,5)]
            assert len(tape)==2*sum(channels)
            counts.extend(channels)
        prediction[trial] = tuple(sorted(codes.get(tuple(counts[i] for i in indices),())))
    return prediction


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    old = R["read"](HERE.parent/"books.json.gz")
    new = R["read"](HERE/"books.json.gz")
    plan = json.loads((HERE/"forecast.json").read_text())
    rows = plan["cases"]
    sources = old["source_books"]|new["source_books"]
    assert len(sources)==76 and len(new["source_books"])==18
    held = {k:v for k,v in rows.items() if int(k.split("/")[1])>=25}
    prior = {k:v for k,v in rows.items() if k not in held}
    menus = {"full":(rows,rows),"new_only":(held,held),"new_in_full":(rows,held),
             "old_only":(prior,prior)}
    # All predictions here are functions of the passive source window's exterior readings.
    forecasts = {(scope,p):infer(sources,cat,idx,plan["sites"])
                 for scope,(cat,_) in menus.items() for p,idx in plan["panels"].items()}
    training = R["read"](METER/"books.json.gz")
    data,roster,*_ = R["P"]["P"]["inputs"]()
    for panel in (training["roster"],new["enrolled"]):
        for u,port in panel.items():
            assert int(u) not in roster or roster[int(u)]==port
            roster[int(u)] = port
    openings = new["station364"]
    assert len(openings)==2 and openings[0]=={}
    edges,issues = R["P"]["F"]["BASE"]["tickets"](openings[1],roster,data["sink"])
    assert issues=={364:1} and sum(edges.values())==1
    measured_door, = bytes.fromhex(openings[1]["364"])
    assert measured_door in plan["station364"]["unmeasured_first_outgoing_door"]
    old_contacts = R["P"]["F"]["BASE"]["load_file"](R["P"]["F"]["FREE"]/"contacts.json.gz")["202/1477"]
    assert set(roster[364][0])==set(old_contacts["364"])
    flights = old["probe_books"]|new["probe_books"]
    truth = {}
    for trial,(donor,dose) in (old["funding"]|new["funding"]).items():
        case = f"{donor if donor is not None else 'blank'}/{dose}"
        truth[trial] = case
        # A donor-labeled check of all 27 raw, separately counted port readings.
        counts = [bytes.fromhex(sources[trial].get(str(u),"")).count(op)
                  for u in plan["sites"] for op in (3,4,5)]
        route,_ = R["P"]["F"]["P"]["FREE_READ"]["recorded_route"](12,flights[trial],roster,data["sink"])
        assert rows[case]=={"counts":counts,"flight":route}
        if case=="25/30":
            assert route[-2:]==[307,364]
            assert bytes.fromhex(flights[trial]["364"])==bytes([3+roster[364][1].index(307)])
    assert set(truth.values())==set(rows) and set(truth)==set(sources)==set(flights)
    for scope,(cat,targets) in menus.items():
        actual = {k:v for k,v in truth.items() if v in targets}
        for p in plan["panels"]:
            expected = plan["report"][scope][p]
            result = R["check_report"](cat,forecasts[scope,p],actual,expected)
            if scope=="new_in_full":
                print(p,"held cases",len(actual),"payer",result["source"],"budget",result["budget"],
                      "complete next flight",result["flight"],"first exit",result["first_exit"])
    print("Independent vacancy control at 364 passed; first paid door",measured_door)


if __name__ == "__main__":
    main()
