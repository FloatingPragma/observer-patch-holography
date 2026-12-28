"""Cross one transverse reversal with the two equal-funded moving-shortage paths."""
import argparse
import gzip
from hashlib import sha256
from itertools import takewhile
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from experiment import Settlement, difference, layout, prepare, read, visit

FORKS = (1121,1339)
OUTER = (1018,1456)
CENTER = 1228
REMOTE = 164


def acquire():
    data = {}
    for priority in ("ordinary", "reversed"):
        options = dict(stock=1,seed=1477,placement=1,reverse_priority=priority == "reversed")
        base = prepare(202, **options)
        distances,rays,common = layout(base)
        assert [p[-2] for p in rays] == list(FORKS) and distances[REMOTE] == 14
        homes = {u for p in rays for u in p} | set(OUTER) | {1343}
        for _ in range(2):
            homes.update(int(v) for u in list(homes) for v in base.near[u])
        runs = {}
        for field in ("blank","inner","outer"):
            for beam in ("blank","A","B"):
                mesh = prepare(202, **options)
                for u in distances:
                    if u % 2 == 0:
                        mesh.stock[u] += 3
                for p in rays + [common]:
                    for u,v in zip(p,p[1:]):
                        mesh.hand[u] = (mesh.near[u].tolist().index(v)+1)%3
                mesh.hand[CENTER] = mesh.near[CENTER].tolist().index(1343)
                for u,fork in zip(OUTER,FORKS):
                    mesh.hand[u] = (mesh.near[u].tolist().index(fork)+1)%3
                mesh.stock[{"blank":REMOTE,"A":rays[0][0],"B":rays[1][0]}[beam]] -= 1
                for u in {"blank":[REMOTE,REMOTE],"inner":[CENTER,CENTER],"outer":OUTER}[field]:
                    mesh.stock[u] -= 1
                # A causally closed prefix keeps all bilateral early tickets small.
                run = Settlement(mesh).advance(limit=14)
                books = {u:dict(opening=int(mesh.stock[u]),near=mesh.near[u].tolist(),
                                priority=mesh.priority[u].tolist(),words=run.words(u).tobytes().hex())
                         for u in sorted(homes)}
                funding = int(sum(mesh.stock[mesh.active]-1))
                run.advance()
                assert run.settled and int(run.stock[mesh.sink]) == funding == 504
                runs[f"{field}/{beam}"] = dict(funding=funding,collected=int(run.stock[mesh.sink]),books=books)
        data[priority] = dict(rays=rays,cases=runs)
    return data


def analyze(raw):
    result = {}
    for priority, collection in raw.items():
        records = {}
        for key,case in collection["cases"].items():
            field,beam = key.split("/")
            decoded = read(case)
            events,issued,received,groups = decoded
            lateral = {}
            for u in (CENTER,*OUTER):
                opening = list(takewhile(lambda r: not r["incoming"],events[u]))
                assert all(r["ticket"] in received for r in opening)
                lateral[u] = [r["peer"] for r in opening]
            if field == "inner":
                assert lateral[CENTER] == [1343]
            else:
                assert len(lateral[CENTER]) == 3
            readings = {}
            for ray, fork, outer in zip(collection["rays"],FORKS,OUTER):
                upstream = ray[-3]
                feed = [visit(decoded,u,0)[0] for u in ray[1:-2]]
                before,old = visit(decoded,fork,0)
                intake,out = visit(decoded,fork,1)
                expected = {upstream,outer,CENTER}
                if field == "inner":
                    expected.remove(CENTER)
                if field == "outer":
                    expected.remove(outer)
                assert set(before) == expected
                assert (fork in lateral[outer]) == (field!="outer")
                assert (fork in lateral[CENTER]) == (field!="inner")
                for u in (CENTER,outer):
                    actual = [r["ticket"] for r in groups[fork][0][0] if r["peer"] == u]
                    assert all(t in issued for t in actual)
                next_receivers = {}
                for v in case["books"][str(fork)]["near"]:
                    incoming = groups[v][1][0]
                    tickets = [r["ticket"] for r in incoming if r["peer"] == fork]
                    assert tickets == [r["ticket"] for r in groups[fork][1][1] if r["peer"] == v]
                    next_receivers[v] = [(r["entry"],r["credit"]) for r in incoming if r["peer"] == fork]
                first_issue = groups[fork][1][1][0]
                readings[fork] = dict(approach=feed,early=before,priorIssues=old,intake=intake,payout=out,
                                      firstIssue=[first_issue["entry"],first_issue["credit"]],receivers=next_receivers)
            center_return = [r["peer"] for r in groups[CENTER][0][1]]
            records[key] = dict(forks=readings,lateral=lateral,centerNextPayout=center_return)
        directions = {}
        for field in ("blank","inner","outer"):
            sides = {}
            for i,fork in enumerate(FORKS):
                ray = collection["rays"][i]
                a,b = (records[f"{field}/{arm}"]["forks"][fork] for arm in ("A","B"))
                sign = 1 if i == 0 else -1
                for j,(x,y) in enumerate(zip(a["approach"],b["approach"])):
                    assert difference(y,x) == {ray[j]:sign}
                assert difference(b["intake"],a["intake"]) == {ray[-3]:sign}
                direction = difference(b["payout"],a["payout"])
                target,amount = next(iter(direction.items()))
                assert direction == {target:sign}
                assert len(b["receivers"][target])-len(a["receivers"][target]) == sign
                sides[fork] = dict(direction=target,sign=sign)
                blank = records[f"{field}/blank"]["forks"][fork]
                cycle = records["blank/blank"]["forks"][fork]["priorIssues"]
                assert len(set(cycle)) == 3 and blank["priorIssues"][0] == cycle[0]
                for arm in ("blank","A","B"):
                    source_only = records[f"blank/{arm}"]["forks"][fork]
                    quiet = records["blank/blank"]["forks"][fork]
                    delta = len(source_only["intake"])-len(quiet["intake"])
                    measured = records[f"{field}/{arm}"]["forks"][fork]
                    width = len(blank["intake"])+delta
                    prediction = [cycle[(len(blank["priorIssues"])+k)%3] for k in range(width)]
                    assert prediction == measured["payout"]
            directions[field] = sides
        result[priority] = dict(directions=directions,readings=records)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--acquire",action="store_true")
    parser.add_argument("--write",action="store_true")
    args = parser.parse_args()
    archive = HERE/"paired-books.json.gz"
    if args.acquire:
        data = json.dumps(acquire(),separators=(",",":")).encode()
        if args.write:
            archive.write_bytes(gzip.compress(data,mtime=0))
        else:
            assert gzip.decompress(archive.read_bytes()) == data
    result = analyze(json.loads(gzip.decompress(archive.read_bytes())))
    result["booksSHA256"] = sha256(archive.read_bytes()).hexdigest()
    rendered = json.dumps(result,indent=2)+"\n"
    path = HERE/"paired.json"
    if args.write:
        path.write_text(rendered)
    else:
        assert path.read_text() == rendered
    print(result["ordinary"]["directions"])
