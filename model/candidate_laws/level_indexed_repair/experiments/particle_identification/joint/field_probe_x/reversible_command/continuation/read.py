"""Verify all paired tickets and decode hidden preparations from later observations."""

from collections import Counter
import gzip
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "sector.py"))
METER = run_path(str(HERE.parent / "read.py"))
N, W, P, Z = CREW = tuple(METER[u] for u in "NWPZ")
LOCAL = dict(zip("NWPZ", CREW, strict=True))
COMMAND = {"idle": (), "plus": (P, P, P, N), "minus": (N, N)}
LOADS = ("empty", "N", "P", "W", "Z", "WPZZ", "NNZZ", "WPNZ")


def read(name):
    return json.loads(gzip.decompress((HERE / name).read_bytes()))


def offsets(snapshot, home):
    return tuple((snapshot[str(v)][1] - home[str(v)][1]) % 3 for v in CREW)


def inspect(row, graph, ticks, before, funds=(), turns=()):
    assert row["before"] == before
    b = {int(u): [n, j] for u, (n, j) in before.items()}
    pages = {v: bytearray() for v in graph}
    for v in funds:
        b[v][0] += 1
    exits = []
    if turns:
        assert not funds and len(turns) == len(row["tickets"])
    for j, (u, v, k, i, debit, credit) in enumerate(row["tickets"]):
        if turns:
            assert turns[j] == u
            b[u][0] += 1
        assert u == next(w for w in CREW if b[w][0] > 1)
        assert b[u][1] == k and 0 <= k < 3 and graph[u][0][k] == v
        assert 3 <= i < 6 and graph[v][1][i - 3] == u
        for key, t in (((u, "paid"), debit), ((v, "received"), credit)):
            assert t > 0 and (key not in ticks or ticks[key] + 1 == t)
            ticks[key] = t
        pages[u].append(k)
        pages[v].append(i)
        b[u] = [b[u][0] - 1, (k + 1) % 3]
        if not turns:
            b[v][0] += 1
            if v not in CREW:
                exits.append(v)
    assert all(b[v][0] == 1 for v in CREW)
    assert len(exits) == len(funds) + sum(before[str(u)][0] - 1 for u in CREW)
    assert {str(u): p.hex() for u, p in pages.items()} == row["words"]
    assert {str(u): p for u, p in b.items()} == row["after"]
    return exits


def nword(row, n):
    return b"".join(bytes.fromhex(z["words"][str(N)]) for z in row["serial"][:n])


def first_unique(data, table):
    # Require an actual received or issued symbol. A silent scheduler is not a delimiter.
    for n in range(1, len(data) + 1):
        if sum(other.startswith(data[:n]) for other in table) == 1:
            return data[:n]
    raise AssertionError("No distinguishing prefix")


def continuations(row, graph, buyers, clock):
    start = row["start"]
    assert len(row["serial"]) == 7 and len(row["adaptive"]) == 3
    results = []
    for name in ("serial", "adaptive"):
        snap = start
        ticks = clock.copy()
        grants = []
        for j, r in enumerate(row[name]):
            source = N
            if name == "adaptive" and j == 1 and grants[0][1] == 2:
                source = LOCAL[grants[0][0]]
            if name == "adaptive":
                assert r["source"] == source
            (v,) = inspect(r, graph, ticks, snap, funds=[source])
            snap = r["after"]
            grants.append(buyers[v])
        results.append(tuple(grants[:4]))
    inspect(row["batch"], graph, clock.copy(), start, funds=[N] * 6)
    assert row["batch"]["after"] == row["serial"][5]["after"]
    return tuple(results)


def unique(table, key, value):
    assert table.setdefault(key, value) == value


def check(name, lab, prior, original_cuts):
    assert lab["flight"] == prior["flight"]
    original = prior["stops"]["N"]
    assert (
        lab["preparation"] == original["preparation"]
        and lab["chart"] == original["chart"]
    )
    home = lab["preparation"]["start"]
    graph = {int(u): v for u, v in lab["chart"].items()}
    buyers = {}
    for letter in "WPZ":
        u = LOCAL[letter]
        face = graph[u][0].index(N)
        assert home[str(u)] == [1, face]
        for slot in (1, 2):
            buyers[graph[u][0][(face + slot) % 3]] = (letter, slot)
    assert len(buyers) == 6 and set(buyers) == set(graph) - set(CREW)
    assert [graph[N][0][(home[str(N)][1] + k) % 3] for k in range(3)] == [W, P, Z]
    states = {}
    fixed, adaptive, stocks, batch = {}, {}, {}, {}
    for key, row in lab["offsets"].items():
        state = tuple(map(int, key))
        ticks = {}
        turns = [u for u, k in zip(CREW, state, strict=True) for _ in range(k)]
        inspect(row["turns"], graph, ticks, home, turns=turns)
        assert row["start"] == row["turns"]["after"]
        assert offsets(row["start"], home) == state
        f, a = continuations(row, graph, buyers, ticks)
        assert f == S["outputs"](state, "NNNN") and a == S["adaptive_outputs"](state)
        q = S["charge"](state)
        unique(fixed, f, q)
        unique(adaptive, a, q)
        states[state] = row
        batch.setdefault(row["batch"]["words"][str(N)], set()).add(q)
        stocks[state] = q
    assert set(states) == set(product(range(3), repeat=4))
    assert len(adaptive) == len(fixed) == 54
    assert len(batch) == 18 and any(len(z) > 1 for z in batch.values())
    reachable = S["reachable"]()
    unordered = {}
    for state in reachable:
        word = S["outputs"](state, "NNNN")
        unordered.setdefault(tuple(sorted(word)), set()).add(stocks[state][0] % 3)
    assert len(unordered) == 15 and sum(len(v) > 1 for v in unordered.values()) == 12
    for domain, n in ((reachable, 6), (states.keys(), 7)):
        words = [nword(states[s], n) for s in domain]
        short = {s: nword(states[s], n - 1) for s in domain}
        assert len(set(words)) == len(set(short.values())) == len(domain)
        assert any(
            x != y
            and short[x].startswith(short[y])
            and stocks[x][0] % 3 != stocks[y][0] % 3
            for x in domain
            for y in domain
        )
        prefixes = {first_unique(nword(states[s], n), words): stocks[s] for s in domain}
        assert len(prefixes) == len(domain)
        print(
            name,
            len(domain),
            "starts, serial N decision lengths",
            sorted(Counter(map(len, prefixes)).items()),
        )
    assert max(map(len, prefixes)) == 9
    assert max(sum(code >= 3 for code in word) for word in prefixes) == 3

    def decode(row, ticks):
        f, a = continuations(row, graph, buyers, ticks)
        local = nword(row, 7)
        (central,) = [
            value for prefix, value in prefixes.items() if local.startswith(prefix)
        ]
        assert central == fixed[f] == adaptive[a]
        return central

    observed = {}
    assert set(lab["preludes"]) == set(LOADS)
    for label, arms in lab["preludes"].items():
        payload = "" if label == "empty" else label
        assert set(arms) == set(COMMAND)
        for cmd, row in arms.items():
            ticks = {}
            inspect(row["command"], graph, ticks, home, turns=COMMAND[cmd])
            v = row["command"]["after"]
            inspect(row["prelude"], graph, ticks, v, funds=[LOCAL[i] for i in payload])
            assert row["start"] == row["prelude"]["after"]
            observed[label, cmd] = decode(row, ticks)
    for (label, cmd), q in observed.items():
        q0 = observed["empty", cmd]
        diff = tuple((x - y) % m for x, y, m in zip(q, q0, (18, 3), strict=True))
        assert diff == S["direct"]("" if label == "empty" else label)
    for cmd in COMMAND:
        left, right = (lab["preludes"][h][cmd] for h in ("WPZZ", "NNZZ"))
        assert all(
            left["prelude"]["words"][str(v)] == right["prelude"]["words"][str(v)]
            for v in buyers
        )
        assert observed["WPZZ", cmd][0] % 3 != observed["NNZZ", cmd][0] % 3
    assert set(lab["captures"]) == set(LOCAL)
    for label, row in lab["captures"].items():
        reference = prior["stops"][label]
        assert reference["preparation"] == row["preparation"]
        assert reference["rows"]["catch/idle"]["science"] == row["prelude"]["tickets"]
        ticks = {}
        inspect(
            row["prelude"],
            graph,
            ticks,
            row["preparation"]["start"],
            funds=[LOCAL[label]],
        )
        assert row["start"] == row["prelude"]["after"]
        assert decode(row, ticks) == observed[label, "idle"]
        fresh = lab["preludes"][label]["idle"]
        assert nword(row, 7) == nword(fresh, 7)
        assert all(row[k]["words"] == fresh[k]["words"] for k in ("prelude", "batch"))
        for k in ("serial", "adaptive"):
            assert [t["words"] for t in row[k]] == [t["words"] for t in fresh[k]]
    test = read("three.json.gz")[name]
    assert test["flight"] == lab["flight"] and test["preparation"] == lab["preparation"]
    cases = test["rows"]
    assert set(cases) == {"N", "WWW", "PPP", "ZZZ"}
    previous = set()
    for load, r in cases.items():
        ticks = {}
        inspect(r["prelude"], graph, ticks, home, funds=[LOCAL[s] for s in load])
        assert r["start"] == r["prelude"]["after"]
        previous.add(tuple(r["prelude"]["words"][str(v)] for v in sorted(buyers)))
        assert decode(r, ticks) == S["direct"](load) == (3, 0)
        for arm in ("serial", "adaptive"):
            assert [exposure["words"] for exposure in r[arm]] == [
                exposure["words"] for exposure in cases["N"][arm]
            ]
        assert r["batch"]["words"] == cases["N"]["batch"]["words"]
    assert len(previous) == 4
    compare_flight(original_cuts, prior, home, graph, decode, name)

    print(name, "idle readings", {label: observed[label, "idle"] for label in LOADS})


def compare_flight(cuts, prior, home, graph, decode, name):
    for key in ("flight", "alternate"):
        assert cuts[key] == prior[key]
    result = {}
    intact_words = []
    assert set(cuts["captures"]) == set(LOCAL)
    for label, pair in cuts["captures"].items():
        station = LOCAL[label]
        before = prior["stops"][label]["preparation"]["stock_before"]
        assert all(before[str(u)][0] == 1 + (u == station) for u in CREW)
        flight = prior["alternate" if label == "Z" else "flight"]["tickets"]
        k = {"W": 6, "N": 7, "P": 8, "Z": 8}[label]
        assert flight[k - 1][1] == station
        for arm in ("intact", "withdrawn"):
            row = pair[arm]
            phase = row["prelude"]
            assert phase["before"] == before
            ticks = {}
            for u, v, _, _, i, j in flight[:k]:
                ticks[u, "paid"] = i
                ticks[v, "received"] = j
            if arm == "intact":
                assert phase["tickets"][: 8 - k] == flight[k:]
                inspect(phase, graph, ticks, before)
                if label != "Z":
                    intact_words.append(nword(row, 7))
            else:
                # Only the captured unit is taken into custody, with no extra issue.
                empty = {s: z.copy() for s, z in before.items()}
                empty[str(station)][0] -= 1
                assert not phase["tickets"] and all(
                    not p for p in phase["words"].values()
                )
                assert phase["after"] == empty
            assert row["start"] == phase["after"]
            result[label, arm] = decode(row, ticks)
        base = result[label, "withdrawn"]
        value = result[label, "intact"]
        assert base == S["charge"](offsets(before, home))
        increment = tuple(
            (x - y) % m for x, y, m in zip(value, base, (18, 3), strict=True)
        )
        assert increment == S["direct"](label)
        print(label, "intact, withdrawn, increment", value, base, increment)
    assert len(set(intact_words)) == 1 and intact_words[0].startswith(
        bytes.fromhex("01020001020005")
    )
    # The nested stops rejoin on the same history. Check every new ticket, then
    # require the same W contribution when the guide actually changes its exit.
    standard = cuts["captures"]["W"]["intact"]
    for label in "NP":
        row = cuts["captures"][label]["intact"]
        assert all(
            row[q] == standard[q] for q in ("start", "serial", "batch", "adaptive")
        )
    held = read("fork.json.gz")[name]
    original = read(METER["OLD"])
    assert set(held) == {"W", "Z"}
    for branch, pair in held.items():
        expected = original[name + "/" + branch]["flight"]["tickets"]
        initial = pair["intact"]["prelude"]["before"]
        assert expected[5] == prior["flight"]["tickets"][5]
        for u in graph:
            assert initial[str(u)][0] == 1 + int(u == W)
            assert initial[str(u)][1] == (
                graph[N][0].index(LOCAL[branch])
                if u == N
                else standard["prelude"]["before"][str(u)][1]
            )
        blank = {u: v.copy() for u, v in initial.items()}
        blank[str(W)][0] -= 1
        values = []
        for arm in ("intact", "withdrawn"):
            row = pair[arm]
            pre = row["prelude"]
            assert pre["before"] == initial and pre["after"] == row["start"]
            ticks = {}
            for u, v, _, _, i, j in expected[:6]:
                ticks[u, "paid"] = i
                ticks[v, "received"] = j
            if arm == "intact":
                assert pre["tickets"][:2] == expected[6:]
                assert pre["tickets"][-1][1] == METER["BUY"][LOCAL[branch]]
                inspect(pre, graph, ticks, initial)
            else:
                assert (
                    pre["after"] == blank
                    and not pre["tickets"]
                    and not any(pre["words"].values())
                )
            values.append(decode(row, ticks))
        assert tuple(
            (x - y) % m for x, y, m in zip(*values, (18, 3), strict=True)
        ) == S["direct"]("W")
        assert values == {"W": [(3, 0), (2, 2)], "Z": [(7, 0), (6, 2)]}[branch]
        print("Held route via", branch, "intact and W withdrawal", values)
    assert {result[lbl, "intact"] for lbl in "WNP"} == {(5, 2)}


def main():
    prior = read("../current.json.gz")
    records = read("books.json.gz")
    assert set(records) == set(prior) == {"5/1", "6/-1"}
    cuts = read("intact.json.gz")
    for key, row in records.items():
        check(key, row, prior[key], cuts[key])


if __name__ == "__main__":
    assert __debug__
    main()
