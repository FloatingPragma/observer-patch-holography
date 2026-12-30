"""Reconstruct the 35 pulse routes, both ledgers and the first outlet tickets."""

from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE.parent / "read.py"))
OPT = run_path(str(HERE.parents[5] / "photon/charged_target/read.py"))
load = OPT["load"]
chart, incoming = OPT["neighbours"], OPT["inbound"]
S = P["SOURCES"]
Y = 32674307
IN = 32674310
DELIVERY = 32676868
FILLS = {
    IN: [IN],
    32674309: [32674309, IN],
    32674335: [32674335, 32674332, 32674309, IN],
}
OUTS = (32674328, 33360900, 33360898)
Q, B, add = P["Q"], P["B"], P["add"]
GUIDE = load(OPT["HERE"] / "guide.json.gz")[:-1] + [32676879, 32676876, 32676889]
RAILS = [[32676894, 32676893, DELIVERY], [32676866, 32676871, DELIVERY]]
OLD = load(OPT["HERE"].parent / "field_release/books.json.gz")
BASE = load(HERE.parent / "books.json.gz")


def route(entries, start):
    # At most one excess. Enforce the order of *all* words at each end.
    if start is None:
        assert not entries
        return []
    path = OPT["path_of"](entries, start)
    raw = defaultdict(bytearray)
    for u, v in zip(path, path[1:]):
        raw[str(u)].append(chart(u).index(v))
        raw[str(v)].append(3 + incoming(v).index(u))
    assert {u: w.hex() for u, w in raw.items()} == entries
    return path


def changes(old, new):
    assert old.keys() == new.keys()
    diff = {}
    for u, (n, k) in old.items():
        m, h = new[u]
        b = B.get(u, (0, 0, 0))
        add(diff, u, Q.get(u, 0) * (m - n) + b[h] - b[k])
    return diff


def priced(snapshot, roster, *paths):
    traffic = Counter(
        (u, v)
        for path in paths
        for u, v in zip(path, path[1:])
        if str(u) in roster or str(v) in roster
    )
    credits = Counter(v for path in paths for v in path[1:])
    return P["panel"](snapshot, roster, traffic, credits)


def follow(start, path):
    states = start.copy()
    if path:
        n, h = states[path[0]]
        states[path[0]] = n + 1, h
        for u, v in zip(path, path[1:]):
            n, h = states[u]
            assert n == 2 and chart(u)[h] == v
            m, k = states[v]
            states[u] = 1, (h + 1) % 3
            states[v] = m + 1, k
        assert max(n for n, k in states.values()) == 1
    return states


def reference(s):
    if s is None:
        return []
    case = BASE["cases"][f"0/catch/{s}"]
    return [s] + [
        next(int(u) for u, w in cut["entries"].items() if int(w, 16) >= 3)
        for cut in case["cuts"]
    ]


def target(data, label):
    fill, s = label.split("/")
    fill = int(fill)
    s = None if s == "None" else int(s)
    prep, launch = FILLS[fill], reference(s)
    before, after, caught = data["panels"][label]
    blank = priced(before, data["roster"])
    ready = priced(after, data["roster"], prep)
    held = priced(caught, data["roster"], prep, launch)
    assert follow(blank, prep) == ready and follow(ready, launch) == held
    assert len(held) == 31 and sum(n for n, h in ready.values()) == 28
    assert blank[IN][0] == 0 and ready[IN][0] == 1
    assert all(Q.get(k, 0) == 0 for k in (IN, 32674309, 32674335, Y))
    assert changes(blank, ready) == (
        {32674335: 2, 32674332: 1} if fill == 32674335 else {}
    )
    assert changes(ready, held) == ({} if s is None else P["EXPECTED"][S.index(s)])
    assert held[Y] == (int(s is not None), chart(Y).index(IN))
    assert held[32674328][0] == held[33360898][0] == 0
    return blank, held


def incident(turn, rail, mode):
    if mode == "local":
        return [DELIVERY, Y]
    record = OLD["runs"][f"{turn}/flight"][0]
    original = route(record["history"], 1940)
    if mode == "miss":
        assert original[5] == 2011
        return original[:6]
    baseline = OLD["runs"][f"{turn}/blank"][0]
    face = OPT["FIELD"]["face_read"]
    flux = tuple(
        face(f, record, OLD["rosters"]) - face(f, baseline, OLD["rosters"])
        for f in OLD["faces"]
    )
    assert flux == {1: (-2, 2), -1: (4, 1)}[turn]
    assert original[-2:] == [417, 160] and GUIDE[0] == 160
    path = original[:-1] + GUIDE + RAILS[rail] + [Y]
    assert [u for u in path if u in Q] == [RAILS[rail][0]]
    return path


def outgoing(held):
    # Predict each successive issue up to the first detection using pre-shot
    # prices only. No source address, launch record or optical word enters.
    if not held[Y][0]:
        return [Y]
    path = [Y]
    turns = Counter()
    while path[-1] not in OUTS:
        u = path[-1]
        assert len(path) < 30 and held[u][0] == 1
        path.append(chart(u)[(held[u][1] + turns[u]) % 3])
        turns[u] += 1
    return path


def main():
    data = load(HERE / "books.json.gz")
    roster = data["roster"]
    for u, (a, b) in roster.items():
        assert tuple(a) == chart(int(u)) and tuple(b) == incoming(int(u))
    states = {k: target(data, k) for k in data["panels"]}
    base = states[f"{IN}/{S[0]}"][0]
    assert all(blank == base for blank, h in states.values())
    for s in S[1:]:
        cold = states[f"{IN}/{s}"][1]
        other = states[f"32674309/{s}"][1]
        assert not changes(cold, other) and {
            u for u in cold if cold[u] != other[u]
        } == {32674309}
        assert cold[32674309][0] == other[32674309][0]
    expected = {f"{t}/{r}/shot" for t in (1, -1) for r in range(2)} | {
        "1/0/miss",
        "1/0/empty",
        "1/0/local",
    }
    assert data["heads"].keys() == expected == data["approach"].keys()
    trials = set()
    outputs = {}
    for name, head in data["heads"].items():
        t, r, mode = name.split("/")
        t, r = int(t), int(r)
        lead = incident(t, r, mode)
        a, b = data["approach"][name]
        measured = changes(priced(a, roster), priced(b, roster, lead))
        v = RAILS[r][0]
        assert measured == (
            {} if mode in ("miss", "local") else {32676889: 3 - Q[v], v: Q[v]}
        )
        for fill in FILLS if mode == "shot" else [IN]:
            for source in [None] if mode == "empty" else S[int(fill != IN) :]:
                label = f"{fill}/{source}"
                key = f"{name}/{label}"
                trials.add(key)
                first, second, tail = data["rows"][key]
                assert route(first, fill) == FILLS[fill]
                launch = route(second, source)
                assert launch == reference(source)
                assert head.keys().isdisjoint(tail)
                path = route(head | tail, lead[0])
                assert path[: len(lead)] == lead
                if mode == "miss":
                    assert path == lead and not tail
                    continue
                assert set(lead[:-1]).isdisjoint(base)
                reply = path[len(lead) - 1 :]
                prediction = outgoing(states[label][1])
                assert reply[: len(prediction)] == prediction
                if source is None:
                    assert reply == [Y]
                    continue
                assert (
                    launch[-2:] == [IN, Y]
                    and launch.count(Y) == 1
                    and lead[-2:] == [DELIVERY, Y]
                )
                detector = prediction[-1]
                assert detector not in launch[1:] + FILLS[fill][1:] + lead
                if fill == IN:
                    i = S.index(source)
                    assert (detector, len(prediction) - 1, len(reply) - 1) == (
                        OUTS[i],
                        (5, 7, 7)[i],
                        (5, 21, 7)[i],
                    )
                elif fill == 32674309:
                    assert reply == [Y, IN, 32674309, 32674332, 32674309, 33360898]
                else:
                    assert reply == [Y, IN, 32674309, 32674332, 32674335, 32674328]
                assert outputs.setdefault(label, tail) == tail
    assert set(data["rows"]) == trials and len(trials) == 35
    for fill, s in ((32674309, S[1]), (32674335, S[1])):
        assert outputs[f"{fill}/{s}"] == outputs[f"{fill}/{S[2]}"]
    assert outputs[f"32674335/{S[1]}"] == outputs[f"{IN}/{S[0]}"]
    print(
        "All 35 trials match. The two incident rails give opposite changes at 32676889."
    )
    print(
        "First detectors",
        OUTS,
        "at payments 5, 7, 7. One neutral prepayment merges minus and zero.",
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
