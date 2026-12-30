"""Recover the work admitted to each of three interior homes using five exterior readers."""
from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE / "forecast.py"))
HOMES, OUTSIDE = F["HOMES"], F["OUTSIDE"]


def query_code(queries, roster):
    code = []
    for u in HOMES:
        (label, word), = queries[str(u)].items()
        v = int(label)
        op, = bytes.fromhex(word)
        assert v in OUTSIDE and 3 <= op < 6 and roster[v][1][op-3] in HOMES
        code.append(v)
    return tuple(code)


def cut_currents(books, roster):
    arcs = Counter()
    for v in OUTSIDE:
        for op in bytes.fromhex(books.get(str(v), "")):
            assert 0 <= op < 6
            neighbour = roster[v][int(op >= 3)][op % 3]
            if neighbour in HOMES:
                edge = (neighbour,v) if op >= 3 else (v,neighbour)
                arcs[edge] += 1
    return arcs


def recover(start, finish, arcs, roster):
    observed = arcs.copy()
    for u in HOMES:
        doors = roster[u][0]
        reference = next(v for v in doors if v in OUTSIDE)
        tail = (finish[u] - start[u]) % 3
        last = {doors[(start[u]+k) % 3] for k in range(tail)}
        turns = arcs[u,reference] - int(reference in last)
        if turns < 0:
            return None
        for v in doors:
            count = turns + int(v in last)
            if v in OUTSIDE and count != arcs[u,v]:
                return None
            observed[u,v] = count
    amounts = tuple(sum(observed[u,v]-observed[v,u] for v in roster[u][0]) for u in HOMES)
    return amounts if min(amounts) >= 0 else None


def decode(outer, queries, start, table, roster):
    arcs = cut_currents(outer, roster)
    code = query_code(queries, roster)
    profile = recover(start, table[code], arcs, roster)
    assert profile is not None
    cut = tuple((arcs[u,v], arcs[v,u]) for u,v in F["contacts"](roster))
    return profile, code, cut


def main():
    archive = json.loads(gzip.decompress((HERE/"books.json.gz").read_bytes()))
    roster = {int(u): row for u,row in archive["enrolled"].items()}
    table = F["codebook"](roster)
    start = table[query_code(archive["opening_queries"], roster)]
    runs = archive["cases"]
    blind = {key:decode({str(u):row["science"].get(str(u),"") for u in OUTSIDE},
                        row["queries"],start,table,roster) for key,row in runs.items()}
    stock, hand, base, sink, _ = F["PRIOR"]["input_opening"]()
    assert start == {u:hand[u] for u in HOMES}
    for u, row in roster.items():
        assert u not in base or base[u] == row
        base[u] = row
    flight = F["PRIOR"]["BASE"]["BASE"]["local_route"]
    predicted = {}
    for trial,(profile,_,_) in blind.items():
        _, s, h = F["settle"]((*profile,0),stock,hand,base,sink)
        predicted[trial] = flight(12,base,sink,s,h)
    forecasts = json.loads((HERE/"forecast.json").read_text())
    observed = {}
    cut_profiles = defaultdict(list)
    codes = set()
    for trial, row in runs.items():
        label = tuple(row["funding"].get(str(u),0) for u in (*HOMES,35))
        profile, code, cut = blind[trial]
        assert profile == label[:3] and label not in observed
        route, _ = F["PRIOR"]["BASE"]["P"]["FREE_READ"]["recorded_route"](12,row["flight"],base,sink)
        assert forecasts[",".join(map(str,label))] == {"cut":list(map(list,cut)), "exits":list(code), "flight":route}
        if label[-1] == 0:
            assert predicted[trial] == route
            codes.add(code)
            cut_profiles[cut].append(profile)
        else:
            assert label == F["CONTROL"] and predicted[trial][-1] == 311 and route[-1] == 274
        observed[label] = code, route, {u:v for u,v in row["science"].items() if int(u) not in HOMES}
    assert len(observed) == len(forecasts) == 217 and len(cut_profiles) == 133 and len(codes) == 21
    assert Counter(map(len,cut_profiles.values())) == {1:82,2:28,3:18,4:1,5:4}
    assert observed[F["CONTROL"]][0] == observed[2,3,4,0][0]
    single = [observed[x] for x in ((1,0,0,0),(0,1,0,0),(0,0,1,0))]
    assert single[0][2] == single[1][2] == single[2][2]
    assert len({s[0] for s in single}) == len({tuple(s[1]) for s in single}) == 3
    for i,(signals,path,_) in enumerate(single):
        print("one at",HOMES[i],"query exits",signals,"later first four sites",path[:4])
    print("Recovered 217 profiles without a source menu. Verified 216 closed-source free flights.")
    print("Extra work at 35 preserved the regional phases and changed the endpoint from 311 to 274.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
