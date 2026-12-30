"""Read each source's first arrival and the receiver's paid cycle from the same journal."""
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent/"read.py"))
F = run_path(str(HERE/"forecast.py"))
names = run_path(str(HERE.parent/"beacon.py"))["names"]


def main():
    archive = R["load"](HERE/"books.json.gz")
    frozen = json.loads((HERE/"forecast.json").read_text())
    s = R["load"](HERE.parent.parent.parent/"books.json.gz")
    previous = R["load"](HERE.parent.parent/"books.json.gz")
    # Common q97 history before any mixed regional funding.
    baseline = json.loads((HERE.parents[4]/"turnaround/forecast.json").read_text())["opening_clocks"]["18"][1]
    _,_,roster,sink,_ = R["OLD"]["P"]["PRIOR"]["input_opening"]()
    for key, doors in archive["roster"].items():
        u = int(key)
        assert u not in roster or roster[u]==doors
        roster[u] = doors
    first,second,replacement = (F["F"]["FLIGHTS"]["label"](c) for c in F["F"]["CASES"])
    for case in F["F"]["CASES"]:
        label = F["F"]["FLIGHTS"]["label"](case)
        if label == replacement:
            science = previous["replacement"]
        else:
            funds = {str(u):n for u,n in zip((5,12,25,35,27),case) if n}
            key, = [k for k,v in s["cases"].items() if v["funding"]==funds]
            science = s["cases"][key]["science"]
        opening = baseline+sum(x>=3 for x in bytes.fromhex(science.get("18","")))
        for emitters in F["PAIRS"]:
            key = "/".join(map(str,emitters))
            pair = archive["pairs"][label][key]
            assert pair["opening18"] == opening
            credit = opening
            readings, words = [], []
            for u, shot, target in zip(emitters,pair["shots"],frozen[label][key],strict=True):
                assert shot["grant"][0] == u and shot["grant"][2] == 1
                path,_ = R["route"](u,shot["books"],roster,sink)
                assert path == target
                seen = names(shot["books"],18,archive["roster"])
                words.extend(seen)
                if seen:
                    assert seen[0][0]=="get"
                    i = path.index(18)
                    assert path[i-1] == seen[0][1]
                    readings.append((seen[0][1],credit+1, i))
                    if emitters==(7,20):
                        assert not {5,12,25}&set(path[:i+1])
                else:
                    assert 18 not in path
                    readings.append(None)
                credit += sum(kind=="get" for kind,_ in seen)
                assert credit==shot["credit18"]
            assert words==names({"18":pair["journal18"]},18,archive["roster"])
            entered = [None if v is None else v[0] for v in readings]
            if emitters==(7,20):
                expected = [(35,56,21),(9,58,4)] if label==second else [(7,54,3),(9,58,4)]
                assert readings==expected
                cycle = [v for kind,v in words if kind=="pay"]
                assert len(set(cycle[:3]))==3 and all(u==cycle[i%3] for i,u in enumerate(cycle))
                assert cycle[(cycle.index(9)+1)%3]==7
                offset = (cycle.index(entered[0])-cycle.index(entered[1]))%3
                assert offset==(2 if label==second else 1)
                print(label, "observer 18 sees (contact, own credit, transfer) =",readings,
                      "steps from reference", -1 if offset==2 else 1)
            elif emitters==(20,7):
                assert entered==[None,35 if label==second else 7]
            elif emitters==(7,52):
                assert entered==[35 if label==second else 7,None]
            else:
                assert emitters==(52,7) and entered==[35,7]
    for k in archive["pairs"][first]:
        a,b = (archive["pairs"][v][k] for v in (first,replacement))
        assert a["journal18"]==b["journal18"] and a["opening18"]==b["opening18"]
        assert [v["books"] for v in a["shots"]]==[v["books"] for v in b["shots"]]


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
