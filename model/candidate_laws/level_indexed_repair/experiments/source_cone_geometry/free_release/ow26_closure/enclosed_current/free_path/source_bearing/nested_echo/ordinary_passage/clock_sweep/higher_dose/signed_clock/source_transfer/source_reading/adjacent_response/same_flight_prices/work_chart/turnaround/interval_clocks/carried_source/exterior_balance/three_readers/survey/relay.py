"""Replay the same three earlier payments from contact books, with no call labels."""
from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE/"read.py"))
S, SOURCE, load = R["S"], R["SOURCE"], R["load"]
D = run_path(str(HERE.parent/"dormant/check.py"))
DATES = {14: 162, 31: 108, 46: 93}
TARGET = {0: [(14, 161), (46, 92)], 268: [(14, 161)], 270: []}


def decode(a, b):
    if (a, b) == (159, 118):
        return 0
    if (a, b) == (159, 116):
        return 268
    if a > 159 and b == 118:
        return 270
    return None


def trial(h, case, opening, roster, sink, base, reporter):
    marks = S["opening"](opening, roster, sink)
    words = {int(i): value[2] for i, value in opening.items()}
    assert case["past"] == base["paid" if h else "parked"]
    if h:
        payee = 221 if h == 270 else 219
        S["deliver"](marks, payee, marks[h])
        for i, word in case["past"]["books"].items():
            words[int(i)] += word
    probe = case["probe"]
    assert probe["books"] == R["plain"](base["trials"]["52"])
    assert [(u,t) for u,t,*_ in probe["arrivals"] if (u,t) in TARGET[0]] == TARGET[h]
    visits = [u for u,*_ in probe["arrivals"]]
    assert [i for i,u in enumerate(visits, 1) if u == 31][:3] == [15,17,31]
    assert visits[15] == 46 and visits[31] == 14
    assert not set(visits[:32]) & {221,270,219,268}
    if h == 0:
        assert [visits.index(u)+1 for u in (221,270,219,268)] == [39,40,131,132]
    for key, train in case["trains"].items():
        caller = int(key)
        m, w = R["duplicate"](marks), words.copy()
        seen = {u: [] for u in DATES}
        local = {u: [] for u in DATES}
        full = {u: [] for u in DATES}
        assert len(train) == 12
        for j, log in enumerate([probe]+train):
            buyer = caller if j else 52
            assert log["purchase"] == [buyer, len(w.get(buyer, ""))//2, 1]
            assert R["plain"](log) == log["books"]
            path, _ = SOURCE["ROUTE"](buyer, log["books"], roster, sink)
            arrivals = []
            for u, v in zip(path, path[1:]):
                if u in local:
                    local[u].append(("out",v))
                if v == sink:
                    break
                S["deliver"](m, v, m[u])
                row = (u, m[v][v], m[v][0], m[v][reporter])
                arrivals.append([v,*row[1:]])
                if v in local:
                    seen[v].append(row)
                    local[v].append(("in", *row))
                    full[v].append(dict(m[v]))
            assert arrivals == log["arrivals"]
            for i, word in log["books"].items():
                w[int(i)] = w.get(int(i), "")+word
        yield caller, seen, local, full


def prefix(rows):
    for i, group in enumerate(zip(*rows)):
        if any(x != group[0] for x in group):
            return i
    return min(map(len, rows))


def match(original, changed):
    assert original["purchase"] == changed["purchase"]
    assert original["books"] == changed["books"]
    assert [r[:3] for r in original["arrivals"]] == [r[:3] for r in changed["arrivals"]]


def predict(payer, report):
    if payer == 27:
        return 268, 31
    if payer == 71 and report in (166, 167):
        return (270 if report == 166 else 0), 27
    return None, None


def check():
    _, _, raw, sink, _ = SOURCE["F"]["F"]["PRIOR"]["input_opening"]()
    books = load(HERE.parent/"past.json.gz")["at25/original"]
    ref = load(HERE.parent/"census.json.gz")
    alt = {h: D["archive"](h)["original"] for h in (270,268)}
    alt[0] = dict(parked=alt[270]["parked"], trials=ref["trials"]["original"])
    previous, cases = {}, {}
    design, held, new = {7,52}, {18,16,33,35,79}, {0,3,5,25}
    extra = {1,2,6,12,29,50,27,71}
    for name, buyers, reporter in (("relay", design, 25), ("relay_held", held, 25),
                                   ("relay_new", new, 25), ("relay_five", design|held|new, 5),
                                   ("relay_payer", extra, 5)):
        data = load(HERE/(name+".json.gz"))
        roster = raw.copy()
        for panel in (ref, data):
            SOURCE["R"]["register"](roster, panel["roster"])
        assert set(data["trials"]) == {"0","268","270"}
        for k, case in data["trials"].items():
            h = int(k)
            assert set(map(int, case["trains"])) == buyers
            for buyer, seen, local, full in trial(h, case, books, roster, sink, alt[h], reporter):
                trace = [case["probe"]]+case["trains"][str(buyer)]
                if reporter == 25:
                    previous[buyer,h] = trace
                elif buyer not in extra:
                    for before, after in zip(previous[buyer,h], trace):
                        match(before, after)
                    assert full == cases[25,buyer,h][2]
                cases[reporter,buyer,h] = seen, local, full
        missed, unequal, errors, next_errors = [], [], [], []
        by_word = defaultdict(Counter)
        next_counts = Counter()
        for buyer in sorted(buyers):
            rows = [cases[reporter,buyer,h] for h in (0,268,270)]
            for u in DATES:
                assert len({s[u][0] for s,_,_ in rows}) == 1
            assert prefix([f[31] for _,_,f in rows]) >= 3
            assert all(w[31][4][0] == "in" and w[31][4][2] == 107 for _,w,_ in rows)
            assert all(w[46][2][0] == "in" and w[46][2][2] == 91 for _,w,_ in rows)
            assert prefix([w[31] for _,w,_ in rows]) >= 6
            assert prefix([f[46] for _,_,f in rows]) >= 1
            for h, (s,w,f) in zip((0,268,270),rows):
                assert [x[1] for x in s[31][:3]] == [105,106,107]
                assert [x[1] for x in s[46][:3]] == [90,91,92]
                if reporter == 25:
                    pairs = []
                    for u,t in DATES.items():
                        a,b = next(row[2:] for row in s[u] if row[1] == t)
                        pairs.append((a,b))
                        if decode(a,b) != h:
                            missed.append((buyer,h,u))
                    if len(set(pairs)) > 1:
                        unequal.append((buyer,h))
                else:
                    payer, _, _, report = s[46][1]
                    if report != {0:167,268:168,270:166}[h]:
                        missed.append((buyer,h))
                    which, later = predict(payer,report)
                    by_word[tuple(w[46][:3])][h] += 1
                    next_counts[s[46][2][0]] += 1
                    if which != h:
                        errors.append((buyer,h))
                    if later != s[46][2][0]:
                        next_errors.append((buyer,h))
            if buyer in (29,50,71) and reporter == 5:
                ab = ((0,2) if buyer == 29 else (1,2))
                same = 12 if buyer == 29 else 2
                assert prefix([rows[j][0][46] for j in ab]) == same
                assert prefix([rows[j][1][46] for j in ab]) == 2*same
                if buyer == 29:
                    assert [rows[j][0][46][12] for j in ab] == [(71,102,167,177), (71,102,167,178)]
            if reporter==25 and buyer in (design|held):
                assert prefix([rows[i][1][14] for i in (0,1)]) == 8
                assert prefix([rows[i][1][46] for i in (0,2)]) == 6
        assert not next_errors
        if reporter == 25:
            assert not errors
            if buyers == new:
                failed = {(0,268), (3,270), (5,268), (5,270), (25,268), (25,270)}
                assert set(missed) == {(c,h,u) for c,h in failed for u in DATES}
                assert unequal == [(25,270)]
            else:
                assert not unequal and not missed
            print(name, 9*len(buyers)-len(missed), "correct earlier readings of", 9*len(buyers))
        elif buyers == extra:
            assert errors == [(29,268), (29,270), (50,268), (71,268)]
            assert sum(max(v.values()) for v in by_word.values()) == 21
            assert next_counts == {27:19, 31:5}
            print("24/24 next contacts, 20/24 earlier settings. Exact prefix ceiling 21/24.")
        else:
            assert missed == [(5,268), (25,268)] and not errors
            print("Reporter 5 at 91 reproduces the seven reconstructions and 10/12 new counts.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
