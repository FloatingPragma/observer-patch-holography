"""Audit the local clock against eight separate releases without service times."""

from collections import Counter, defaultdict
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
L = run_path(str(HERE / "rate_bounds.py"))
J = run_path(str(HERE / "joint_read.py"))
S = run_path(str(HERE / "timing.py"))
W, A, add = S["W"], S["A"], S["add"]
D, T, U = J["D"], J["T"], J["U"]
H, I, K = 33360926, 33360914, 33360898
HASHES = {
    "reverse": "3977290065f156ebe4acb193c9221aa4db33a599b76e2b774ecbc10ce859bd25",
    "rate": "d40f4c89c9776f546b23a6e5897cc328627361fa4b6d0ba397898e290711e687",
    "divert": "de8e2019ae55c809116751f87198fd5a0f9294f10715049b24d5684d84b817d7",
    "compensate": "d2c0f287635f0cd956f51453b44a6fb500a2295d272dd9ae567b4e0f6f8ad599",
}


def load(name):
    raw = gzip.decompress((HERE / (name + ".json.gz")).read_bytes())
    assert sha256(raw).hexdigest() == HASHES[name]
    return json.loads(raw)


def graph(panel):
    """Signed delays on receipts. Reverse an edge by subtracting its delay."""
    adj = defaultdict(list)
    for a, b, delay, _ in panel:
        adj[a].append((b, delay, 1))
        adj[b].append((a, delay, -1))
    return adj


def span(adj, first, last):
    queue = [first]
    dates = {first: {}}
    for a in queue:
        for b, delay, sign in adj[a]:
            if b not in dates:
                dates[b] = add(dates[a].copy(), {delay: sign})
                if b == last:
                    return dates[b]
                queue.append(b)
    return None


def train(data):
    chart = {int(u): pair for u, pair in data["chart"].items()}
    homes = {D}
    for _ in range(3):
        homes |= {v for u in homes for v in chart[u][0] if v != -1}
    assert len(homes) == 19
    assert set(data["pulses"]) == set(map(str, range(700, 708)))
    panels = [list(A["passages"](chart, data["pulses"][str(i)], homes)) for i in range(700, 708)]
    cal = A["Calibration"](*panels, select=W["thin"])
    unit = span(graph(panels[0]), (D, H, 3), (D, H, 4))
    assert unit and sum(unit.values()) == 2
    return chart, homes, cal, unit


def view(chart, homes, books, hidden):
    allowed = homes - hidden
    visible = {k: v for k, v in books.items() if int(k) in allowed}
    panel = A["local_passages"](chart, visible, homes)
    # No claim transfers a passage ending at T across a change of T priority.
    return graph(e for e in panel if e[2][3] != T)


def check_gap(adj, cal, unit, u, i):
    row = span(adj, (D, u, i), (D, u, i+1))
    if row is None:
        return "."
    return "+" if cal.implies(add(row, unit, -1)) else "?"


def judge(chart, homes, cal, unit, books, m):
    first = view(chart, homes, books, {T})
    blind = view(chart, homes, books, {T, U})
    part = "".join(check_gap(first, cal, unit, U, i) for i in range(8, 12))
    three = tuple("".join(check_gap(blind, cal, unit, u, i) for i in range(9, 12)) for u in (U, H, I))
    phase = span(first, (D, U, m), (T, U, 1))
    return part, three, phase


def calibration(training, common):
    chart, homes, cal, unit = train(training)
    original = W["archive"]()
    for u, pair in original["chart"].items():
        assert chart.setdefault(int(u), pair) == pair
    sites = set(chart)
    pulses = training["pulses"]
    earlier = original["pulses"]
    for key in (*map(str, range(700, 708)), *map(str, range(194, 212))):
        books = (earlier if key in earlier else pulses)[key]
        panel = list(A["passages"](chart, books, sites))
        limits = L["certify"](chart, books, panel, common)
        if key == "700":
            assert L["difference"](limits, (D, H, 3), (D, H, 4)) == (1,)*4
            assert L["difference"](limits, (D, U, 2), (T, U, 2)) == (0, 1, 0, 1)
            assert bytes.fromhex(books[str(U)]).startswith(bytes(map(int, "234501234501234")))
            local = view(chart, homes, books, {T})
            phase = span(local, (D, U, 2), (T, U, 2))
            assert phase and check_gap(local, cal, unit, U, 2) == "+"
        if key == "194":
            reference, _ = W["standards"](chart, books, panel)
            assert L["difference"](limits, (W["K"], W["N"], 2), (W["K"], W["N"], 3)) == (1,)*4
            assert L["difference"](limits, (S["CLOCK"][-2], T, 2), (S["Y"], T, 2)) == (0, 0, 1, 1)
    # Only the cross-check of units uses an earlier purchase.
    ring = homes.copy()
    for _ in range(4):
        ring |= {v for u in ring for v in chart[u][0] if v in sites}
    bridge = [list(A["local_passages"](chart, b, ring)) for b in (*pulses.values(), earlier["194"])]
    assert A["Calibration"](*bridge, select=W["thin"]).implies(add(reference, unit, -1))
    return chart, homes, cal, unit, phase


def payments(opening, turns, mode, n, raw):
    # This detector can make three issues at the first reply. Check all of
    # them, including the third one outside the earlier two-issue snapshot.
    local = J["F"]["L"]["decode"](raw)
    assert local.keys() <= set(map(int, opening))
    for k, (amount, door) in opening.items():
        u = int(k)
        if u == J["F"]["J"]:
            door = (door + turns) % 3
        if u == D:
            amount += n
        if u in (S["GUIDE"][1], S["CLOCK"][1]):
            amount += 1
        if u == S["X"] and mode == "vacant":
            amount -= 1
        for op in local.get(u, b""):
            assert 0 <= op < 6
            if op < 3:
                assert amount > 1 and op == door
                amount -= 1
                door = (door+1) % 3
            else:
                amount += 1
        assert amount in (0, 1)
    return local


def jobs(row, h):
    # All prelaunch payouts are retired at their recipients.
    opening = row["setup"]["opening"].copy()
    assert opening[str(H)] == [0, 0] and opening[str(K)] == [0, 1]
    opening[str(H)] = [int(h > 0), min(2, max(0, h-1))]
    if h < 2:
        return opening
    setting = row["turns"][str(h)]
    expected = {str(H): "00", "33360923": "05"}
    actions = [["fill", H], ["turn", [H, 33360923, 0, 5]]]
    if h >= 3:
        expected.update({str(H): "0001", str(D): "05"})
        actions += [["turn", [H, D, 1, 5]]]
    if h == 4:
        expected.update({str(K): "01", str(T): "04"})
        actions += [["fill", K], ["turn", [K, T, 1, 4]], ["park", K]]
        opening[str(K)] = [0, 2]
    assert setting["books"] == expected
    assert [[name, a[:4] if name == "turn" else a] for name, a in setting["jobs"]] == actions
    return opening


def releases(data, base, settings, budgets):
    for sense in ("1", "-1"):
        lab = data[sense]
        assert {k: v for k, v in lab.items() if k != "panels"} == {
            k: v for k, v in base[sense].items() if k != "panels"}
        assert set(lab["panels"]) == {"0/0", "0/1", "1/0", "1/1"}
        for k, row in lab["panels"].items():
            old = base[sense]["panels"][k]
            assert row["setup"] == old["setup"]
            a, b = map(int, k.split("/"))
            assert len(row["trials"]) == len(settings)*len(budgets)*12
            for h in settings:
                opening = jobs(row, h)
                for n, i, mode, flip in product(budgets, range(3), ("plain", "vacant"), range(2)):
                    suffix = f"{n}/{i}/{mode}/{flip}"
                    raw = row["trials"][f"{h}/{suffix}"]
                    local = payments(opening, i, mode, n, raw)
                    value = -1 if mode == "vacant" else a+b+(0, 1, 3)[i]
                    if h == 3 and value == 5:
                        # T pays into Y before the side return. Only the guide
                        # to that meeting is verified, with no origin for the exit.
                        assert local[S["Y"]].startswith(bytes([3, 0, 4, 5, 1, 2]))
                        path, prefix = J["incoming"](J["F"]["L"]["decode"](old["trials"]["0/"+suffix]))
                        assert len(path) == 21
                        for addr, word in prefix.items():
                            if int(addr) != S["Y"]:
                                assert local[int(addr)].startswith(bytes.fromhex(word))
                    elif mode == "plain":
                        path, _ = J["incoming"](local)
                        assert len(path) == 11+2*value
                    else:
                        assert J["F"]["GUIDE"][2] not in local
                    yield h, flip, value, raw, local, old["trials"].get("0/"+suffix)


def priority(chart, flip):
    return chart if not flip else chart | {T: [chart[T][0], chart[T][1][::-1]]}


def date_checks(chart, raw, flip, m, common):
    local = priority(chart, flip)
    panel = list(A["passages"](local, raw, set(local)))
    limits = L["certify"](local, raw, panel, common, flip)
    assert L["difference"](limits, (D, U, m), (T, U, 1)) == (0, 1, 0, 1)
    for u in (U, H, I):
        for i in range(9, 12):
            assert L["difference"](limits, (D, u, i), (D, u, i+1)) == (1,)*4
    return panel


def supplement(chart, homes, training, common):
    """Use only for the follow-up with T and U partially revealed."""
    normal = training["pulses"] | {"194": W["archive"]()["pulses"]["194"]}
    reverse = load("reverse")
    assert reverse["pulses"].keys() == normal.keys()
    ring = homes | {v for u in homes for v in chart[u][0] if v in chart}
    results = []
    for flip, data in enumerate((normal, reverse["pulses"])):
        local = priority(chart, flip)
        if flip:
            assert all(local[int(u)] == pair for u, pair in reverse["chart"].items())
        panels = []
        for seed, books in data.items():
            if flip:
                assert books.keys() == normal[seed].keys()
                assert all(books[k] == w for k, w in normal[seed].items() if int(k) != T)
                panel = list(A["passages"](local, books, set(local)))
                L["certify"](local, books, panel, common, flip)
            panels.append(list(A["local_passages"](local, books, ring)))
        results.append(A["Calibration"](*panels, select=W["thin"]))
    return results


def required(panel, m, cal, unit):
    """Minimum number of additional T or U passage equations for all nine gaps."""
    adj = graph(panel)
    start, end = (D, U, 10), (D, U, 11)
    queue = [start]
    dist = {start: 0}
    for a in queue:
        for b, term, _ in adj[a]:
            n = dist[a] + int(term[1] in (T, U))
            if b not in dist or dist[b] > n:
                dist[b] = n
                queue.append(b)

    # Without a connecting path, shifting the whole receipt component
    # changes the interval while preserving every selected equation.
    path = [start, (U, D, 4)]
    if m == 11:
        path = [start, (U, T, 3), (T, U, 1), (U, D, 4), end]
    pairs = set(zip(path, path[1:]))
    assert dist[end] == len(pairs)
    extra = [e for e in panel if e[:2] in pairs or e[:2][::-1] in pairs]
    assert len(extra) == len(pairs) and all(e[2][1] in (T, U) for e in extra)
    adj = graph([e for e in panel if e[2][1] not in (T, U)] + extra)
    assert all(check_gap(adj, cal, unit, u, i) == "+" for u in (U, H, I) for i in range(9, 12))
    return len(extra)


def check():
    common = {}
    base = load("rate")
    chart, homes, cal, unit, phase = calibration(base["training"], common)
    extra = supplement(chart, homes, base["training"], common)
    sizes, misses, changed, needed = Counter(), Counter(), Counter(), Counter()
    for name, modes, budgets in (
        ("rate", (0, 1), (25, 28)),
        ("compensate", (2, 3), (25, 28)),
        ("divert", (4,), (25, 26, 28, 29)),
    ):
        for h, flip, v, raw, local, old in releases(load(name), base, modes, budgets):
            sizes[h] += 1
            u, t = local[U], local[T]
            m = u[:u.index(5)].count(4)
            assert m == ((8, 8, 9, 10, 11, 11)[v] if v >= 0 else 11)
            if h == 3:
                changed[t.hex() != old[str(T)], u.hex() != old[str(U)]] += 1
            if h == 4:
                assert 4 not in t[:t.index(2)]  # K has not yet paid T.
                assert local[K].startswith(bytes([4, 3, 2]))
            if h == 3 and v == 4:
                # The original reader permits four or five places before
                # the first issue to U. The three-payer intake gives six.
                assert t.index(1) == 6 and t[6:9] == bytes([1, 2, 0])
                assert t.index(0) < t.index(3 if flip else 5) < t.index(1)
                misses["outside"] += 1
            else:
                value = J["compare"](t, u, flip)
                if h == 3 and v == 5:
                    assert value == -1
                    misses["blank"] += 1
                else:
                    assert value == v

            part, three, delta = judge(chart, homes, cal, unit, raw, m)
            assert delta and cal.implies(add(delta, phase, -1))
            panel = date_checks(chart, raw, flip, m, common)
            if h in (1, 2):
                assert part == ("++.+" if m == 11 else "++++")
                assert three == ("+.." if m == 11 else "+.+", "+.+", "+.+")
                if m == 11:
                    censored = graph(e for e in panel if e[2][1] != T)
                    assert span(censored, (D, U, 10), (D, U, 11)) is None
                needed[required(panel, m, extra[flip], unit)] += 1
            else:
                assert part == "++++" and three == ("+++",)*3
    assert sizes == {0: 192, 1: 192, 2: 192, 3: 192, 4: 384}
    assert misses == {"outside": 16, "blank": 8}
    assert changed == {(True, False): 48, (True, True): 144}
    assert needed == {1: 144, 4: 240}
    print("Three clock comparisons restored. Original reader: 168/192 before diversion, 384/384 after.")
    print("Extra equations with H on doors zero or one: 144 need one, 240 need four.")
    print("Both phases vary independently over the open unit interval.")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Enable assertions. No arguments needed.")
    check()
