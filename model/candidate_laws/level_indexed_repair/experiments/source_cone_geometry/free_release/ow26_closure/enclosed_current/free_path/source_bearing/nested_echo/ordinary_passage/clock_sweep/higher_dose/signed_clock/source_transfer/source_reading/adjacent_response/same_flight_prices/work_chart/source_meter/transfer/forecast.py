"""Freeze passive numbered entrance counts and post-source free flights at higher funding."""
from pathlib import Path
from runpy import run_path
import json
import sys

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "forecast.py"))
BASE = OLD["P"]["F"]
SITES = (3,7,18,35,52,1,27,14,42)
PANELS = {"six":SITES[:6],"seven":SITES[:7],"nine":SITES,"four":(3,14,27,42)}
BUDGETS = tuple(range(25,31))


def input_opening():
    stock,phase,roster,sink,reference = OLD["opening"]()
    # The source launch and weak and centre purchases have no page here.
    # The independently enrolled contact graph and the supplied five-layer
    # preparation determine vacancy at this stage; an actual bid can reject it.
    contacts = BASE["BASE"]["load_file"](BASE["FREE"]/"contacts.json.gz")["202/1477"]
    contacts = {int(u):row for u,row in contacts.items()}
    depth = BASE["P"]["FREE_READ"]["ranges"](0,contacts,sink)
    assert depth[364]==12 and 364 not in stock and 364 not in phase
    data,_,_,_,old,_ = OLD["P"]["P"]["inputs"]()
    panel = data["panels"]["97"]
    for stage in (panel["source"],panel["trials"][BASE["WEAK"]]["books"],
                  old["books"]["97"]["flights"]["0"]):
        assert "364" not in stage
    stock[364] = 0
    return stock,phase,roster,sink,reference


def histogram(issues,phase,roster):
    out = {u:[0,0,0] for u in SITES}
    for u,n in issues.items():
        full,remaining = divmod(n,3)
        for i in range(3):
            v = roster[u][0][(phase[u]+i)%3]
            if v in out:
                out[v][roster[v][1].index(u)] += full + (i<remaining)
    return [v for u in SITES for v in out[u]]


def entrance_indices(homes):
    return [3*SITES.index(u)+r for u in homes for r in (0,1,2)]


def make():
    s,h,roster,sink,_ = input_opening()
    prior = BASE["BASE"]["load_file"](HERE.parent/"books.json.gz")
    original = json.loads((HERE.parent/"forecast.json").read_text())["cases"]
    old_books = {f"{u if u is not None else 'blank'}/{n}":prior["source_books"][i]
                 for i,(u,n) in prior["funding"].items()}
    cases = {}
    for tag in (*original,*(f"{u}/{n}" for u in OLD["DONORS"] for n in BUDGETS)):
        name,dose = tag.split("/")
        donor,n = 12 if name=="blank" else int(name),int(dose)
        receipts,issues,stock,hand = OLD["after_purchase"](donor,n,s,h,roster,sink)
        counts = histogram(issues,h,roster)
        for i,u in enumerate(SITES):
            assert sum(counts[3*i:3*i+3])==receipts[u]==issues[u] and s[u]==stock[u]==1
        route = BASE["BASE"]["local_route"](12,roster,sink,stock,hand)
        if tag in original:
            assert route == original[tag]["flight"]
            assert counts == [bytes.fromhex(old_books[tag].get(str(u),"")).count(3+r)
                              for u in SITES for r in range(3)]
        cases[tag] = {"counts":counts,"flight":route}
    assert [key for key,row in cases.items() if 364 in row["flight"]]==["25/30"]
    assert cases["25/30"]["flight"][-2:]==[307,364]
    held = {k:v for k,v in cases.items() if k not in original}
    panels = {name:entrance_indices(homes) for name,homes in PANELS.items()}
    report = {
        scope:{name:OLD["classify"](pool,indices,targets) for name,indices in panels.items()}
        for scope,pool,targets in (("full",cases,None),("new_in_full",cases,held),
                                   ("new_only",held,None))}
    report["old_only"] = {name:OLD["classify"]({k:cases[k] for k in original},indices)
                          for name,indices in panels.items()}
    return {"sites":SITES,"panels":panels,"cases":cases,"report":report,
            "station364":{"depth":12,"one_grant_issues":0,"two_grant_first_issues":1,
                          "unmeasured_first_outgoing_door":[0,1,2],"terminal_trial":"25/30"}}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([],["--freeze"]):
        raise SystemExit("Enable assertions. --freeze writes a new catalogue.")
    forecast = make()
    raw = json.dumps(forecast,separators=(",",":"),sort_keys=True)+"\n"
    path=HERE/"forecast.json"
    if sys.argv[1:]:
        with path.open("x") as book:
            book.write(raw)
    assert path.read_text()==raw
    for scope,table in forecast["report"].items():
        for panel,report in table.items():
            print(scope,panel,report["codes"], report["collision_pairs"],
                  [report["determined"][k] for k in ("source","pair","flight","first_exit")])
