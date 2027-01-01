"""Read all three successive panels and the additional two-bit detector, without a scheduler."""
from collections import Counter, defaultdict, deque
from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE/"stamps.py"))
SOURCE, BANK, READERS = S["SOURCE"], S["BANK"], S["READERS"]
load = S["archived"]


def panels():
    _, _, roster, sink, _ = SOURCE["F"]["F"]["PRIOR"]["input_opening"]()
    past = load(HERE/"past.json.gz")
    old = load(BANK/"books.json.gz")
    for data in (load(BANK.parent/"books.json.gz")["enrolled"], old["roster"]):
        SOURCE["R"]["register"](roster, data)
    rounds = [load(HERE/name) for name in ("transfer.json.gz", "third.json.gz", "census.json.gz")]
    for r in rounds:
        SOURCE["R"]["register"](roster, r["roster"])
    homes = {7, 52}
    group = {h: 0 for h in homes}
    for depth in range(1, 4):
        homes |= {v for h in homes for v in roster[h][0]}
        for h in homes:
            group.setdefault(h, 1 if depth <= 2 else 2)
        if depth >= 2:
            for row in rounds[depth-2]["trials"].values():
                assert set(map(int, row)) == homes
    assert [len(homes), len(group)] == [29, 29]
    cases = rounds[-1]["trials"]
    extra = load(HERE/"visits.json.gz")
    assert set(cases) == set(extra) == {"original", "parked", "replaced"}
    buyers = set.intersection(*(set(past["at25/"+arm]) for arm in cases))
    assert len(buyers) == 168 and set(map(str, homes)) <= buyers
    assert cases["original"] == cases["replaced"]
    for arm, trials in cases.items():
        assert set(trials) == buyers == set(extra[arm])
        history = past["at25/"+arm]
        start = S["opening"](history, roster, sink)
        source = old["cuts"]["at25"][arm]
        assert source["meters"][2]["feeder"] == 12
        price = S["price"](source)
        for key, case in trials.items():
            h = int(key)
            assert case["purchase"] == [h, len(history[key][2])//2, 1]
            words = {u: bytes(x & 7 for x in bytes.fromhex(w)).hex()
                     for u, w in case["books"].items()}
            plain = dict(case, books=words)
            for r in rounds[:-1]:
                if key in r["trials"][arm]:
                    assert plain == r["trials"][arm][key]
            if h in (7, 52):
                assert dict(books=words, purchase=case["purchase"]) == source["probes"][key]
            path, _ = SOURCE["ROUTE"](h, words, roster, sink)
            assert set(extra[arm][key]) <= set(case["books"])
            yield (group.get(h, 3), h, arm, price, path, start, case, extra[arm][key])


def read(path, start, case, extra):
    """Check every label on both copies and identify the first receipt independently."""
    original = case["books"]
    full = {int(k): deque(bytes.fromhex(extra.get(k, w))) for k, w in original.items()}
    for k in original:
        assert bytes(b & 63 for b in full[int(k)]).hex() == original[k]
    # One free unit makes a single path. Learned bits never have to be dropped.
    payload, saw14, visits = 1, False, 0
    holders = {path[0]}
    marks = defaultdict(Counter, {h: row.copy() for h, row in start.items()})
    seen = {h: [] for h in READERS}
    rows = {str(h): [] for h in READERS}
    for j, (u, v) in enumerate(zip(path, path[1:]), 1):
        if (u, v) == (14, 31) and not saw14:
            saw14 = True
            if marks[14][14] == 159:
                payload |= 4
        assert full[u].popleft() >> 3 == payload
        if v not in full:
            assert j == len(path)-1  # sink, already verified by recorded_route
            break
        assert full[v].popleft() >> 3 == payload
        S["deliver"](marks, v, marks[u])
        if v in READERS:
            r = marks[v].copy()
            seen[v].append((j, r))
            rows[str(v)].append([r[v], r[0], r[25]])
        if v not in holders and (u, v) in {(0, 7), (9, 18), (56, 35), (79, 52)}:
            payload |= 2
        holders.add(v)
        if v == 137:
            visits += 1
            payload |= 8 if visits == 1 else 16
    assert not any(full.values()) and rows == case["readings"]
    return seen


def sufficient(data, size):
    """Unlike outcomes need a differing delivered column. Solve the finite hitting problem."""
    constraints = set()
    for (a, x), (b, y) in combinations(data, 2):
        if x != y:
            edge = frozenset(k for k in a.keys() | b.keys() if a[k] != b[k])
            assert edge  # no collision of complete report vectors with unlike outcomes
            constraints.add(edge)
    edges = [s for s in constraints if not any(t < s for t in constraints)]

    def solve(tests, chosen):
        if not tests:
            yield chosen
        elif len(chosen) < size:
            for v in min(tests, key=len):
                yield from solve([s for s in tests if v not in s], chosen | {v})

    result = set(solve(edges, frozenset()))
    assert min(map(len, result)) == size
    return result


def other_pair(r, price):
    if (r[18], r[35]) in {(56, 39), (59, 41)}:
        return "14 first" if price == 2 else "14 alone"
    if (r[18], r[35]) in {(58, 39), (60, 41)}:
        return "46 first" if price == 2 else "neither"
    return "neither"


def decoder(r, bits):
    # Retrospective on the census. Only local inputs at 31.
    if bits & 16:
        return "46 alone"
    if bits & 8:
        return "46 first"
    if bits & 2:
        return "neither"
    if not bits & 4:
        return "46 first" if r[25] == 113 else "neither"
    return S["prediction"](r[0], r[25] == 114)


def check():
    S["check"]()
    counts = [Counter() for _ in range(4)]
    cases = [[] for _ in counts]
    errors = defaultdict(set)
    pairs = [set() for _ in counts]
    for group, buyer, arm, price, path, start, trial, extra in panels():
        seen = read(path, start, trial, extra)
        c = counts[group]
        c["trials"] += 1
        if not seen[31]:
            c["absent"] += 1
            continue
        j, r = seen[31][0]
        assert r[31] == 105
        if path[j-1] != 14:
            c["other"] += 1
            continue
        assert (r[0], r[25]) in {(x, y) for x in (156, 157) for y in (113, 114)}
        assert r[25] == 111+price
        assert all(pos > j for h, i in ((14, 4), (46, 3)) for pos, _ in seen[h][i-1:i])
        assert path[j+1] == 46 and seen[46][0][0] == j+1
        c["calls"] += 1
        answer = S["result"](seen)
        cases[group].append((r, answer))
        pairs[group].add((r[18], r[35]))
        word = bytes.fromhex(extra.get("31", trial["books"]["31"]))
        bits = next(x >> 3 for x in word if (x & 7) >= 3)
        assert bits & 1
        assert bool(bits & 4) == (r[14] == 159)
        assert r[14] in (158, 159)
        assert seen[14][0][0] < j
        for k in (0, 25, 18, 35):
            assert seen[46][0][1][k] == r[k]
        if r[14] == 159:
            assert seen[14][1][0] == j-1
            assert all(seen[14][1][1][k] == r[k] for k in (0, 25, 18, 35))
            c["dated"] += 1
        else:
            assert buyer == 14 and seen[14][1][0] > j
        base = S["prediction"](r[0], r[25] == 114)
        flag = "neither" if bits & 2 else base
        scores = dict(base=base, flag=flag, pair=other_pair(r, price),
                      buyer="neither" if start[buyer][buyer] < 38 else base,
                      final=decoder(r, bits))
        if bits & 4:
            scores["matched"] = flag
        for name, forecast in scores.items():
            if forecast == answer:
                c[name] += 1
            else:
                errors[group, name].add(buyer)
        assert scores["final"] == answer
    for n, c in enumerate(counts):
        print(n, dict(c), sorted(pairs[n]))
    assert [(c["trials"], c["calls"], c["base"], c["flag"], c["final"]) for c in counts] == [
        (6, 6, 6, 6, 6), (42, 30, 19, 30, 30), (39, 18, 7, 15, 18), (417, 18, 1, 9, 18)]
    assert counts[2]["buyer"] == counts[2]["pair"] == 15
    assert errors[2, "flag"] == {14} and errors[3, "matched"] == {50, 73, 104}
    small = sufficient(cases[0]+cases[1], 3)
    large = sufficient(sum(cases, []), 4)
    assert len(small) == 7 and frozenset((18, 25, 35)) in small
    assert len(large) == 8 and frozenset((18, 25, 35, 137)) in large
    print("Minimum fixed report sets of sizes 3 and 4. All 72 calls recover the source price.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
