"""Read the first paid responses, the delayed replacement and every later probe."""
from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE.parent/"stamps.py"))
BANK, SOURCE, load = S["BANK"], S["SOURCE"], S["archived"]
HOMES = (14, 31, 46)
BUYERS = (0, 3, 5, 25)
EXPECTED = {
    0: ((157, 117), (157, 116)),
    3: ((156, 117), (156, 116)),
    5: ((156, 113), (158, 116)),
    25: ((156, 116), (156, 115)),
}


def plain(case):
    return {k: bytes(b & 7 for b in bytes.fromhex(w)).hex() for k, w in case["books"].items()}


def duplicate(rows):
    return defaultdict(Counter, {h: v.copy() for h, v in rows.items()})


def play(case, buyer, roster, sink, marks, words, label=0):
    """Match both ends and every report. Return the sequence of delivered tickets."""
    assert case["purchase"] == [buyer, len(words.get(buyer, ""))//2, 1]
    path, _ = SOURCE["ROUTE"](buyer, plain(case), roster, sink)
    rows, arrivals, first = {str(h): [] for h in HOMES}, [], {}
    for u, v in zip(path, path[1:]):
        if v == sink:
            break
        S["deliver"](marks, v, marks[u])
        row = [marks[v][v], marks[v][0], marks[v][25]]
        arrivals.append([v, *row])
        if v in HOMES:
            rows[str(v)].append(row)
            first.setdefault(v, (u, *row))
    if "readings" in case:
        assert case["readings"] == rows
    else:
        assert case["arrivals"] == arrivals
    for key, w in case["books"].items():
        h = int(key)
        if label is not None:
            assert all(x >> 3 == label for x in bytes.fromhex(w))
        words[h] = words.get(h, "")+plain_word(w)
    return first, arrivals


def plain_word(w):
    return bytes(b & 7 for b in bytes.fromhex(w)).hex()


def compare(roster, sink, past, trials, panels):
    """Keep closure 0 as an adverse case. No clock outcome is dropped."""
    observed = {}
    snapshots = {}
    for arm in ("original", "replaced", "parked"):
        opening = past["at25/"+arm]
        start = S["opening"](opening, roster, sink)
        for buyer in BUYERS:
            words = {int(h): row[2] for h, row in opening.items()}
            marks = duplicate(start)
            first, receipts = play(trials[arm][str(buyer)], buyer, roster, sink,
                                   marks, words, label=None)
            if arm == "original" and buyer == 0:
                snapshots["early"] = (words, marks, receipts)
            if arm == "parked" and buyer == 25:
                snapshots["intermediate"] = (words, marks)
            if arm == "parked":
                assert set(first) == ({14} if buyer == 5 else set())
            else:
                assert set(first) == set(HOMES)
            for panel in panels:
                for key, case in panel["trials"][arm][str(buyer)].items():
                    after, final = words.copy(), duplicate(marks)
                    end, tickets = play(case, int(key), roster, sink, final, after)
                    if (arm, buyer, key) == ("parked", 25, "0"):
                        snapshots["late"] = (after, final, tickets)
                    row = {**end, **first}
                    assert set(row) == set(HOMES)
                    assert tuple(row[h][1] for h in HOMES) == (158, 105, 90)
                    observed[int(key), arm, buyer] = row
    assert len(observed) == 96
    for (caller, arm, buyer), row in observed.items():
        if arm != "parked":
            a, b = EXPECTED[buyer]
            assert row == {14: (5, 158, *a), 31: (46, 105, *b), 46: (71, 90, *b)}
        elif caller != 0:
            assert row[14][0] == (5 if buyer == 5 else 29)
            if buyer == 5:
                assert row[14] == (5, 158, 156, 114)
            assert row[31][0] == 14 and row[46][0] == 31
            assert row[31][2:] == row[46][2:] and row[31][3] == 114
        if caller in (16, 18, 33, 35, 79):
            assert row == observed[7 if caller == 18 else 52, arm, buyer]
    assert observed[0, "original", 0] == observed[0, "parked", 25]
    print("24 initial and 72 fresh purchases. All 144 reserved local readings match.")
    return observed, snapshots


def recovery(roster, sink, past, trials, snapshots, data):
    original = past["at25/original"]
    delayed, before = snapshots["intermediate"]
    assert {h for h in delayed if delayed[h] != original[str(h)][2]} == {12, 25}
    assert set(delayed) == set(map(int, original))
    start = S["opening"](original, roster, sink)
    diff = {(h, u, start[h][u], before[h][u]) for h in start.keys() | before.keys()
            for u in start[h].keys() | before[h].keys() if start[h][u] != before[h][u]}
    assert diff == {(5, 25, 113, 114), (12, 25, 113, 114), (27, 25, 113, 114), (42, 25, 112, 113)}
    early, marks, r = snapshots["early"]
    late, final, t = snapshots["late"]
    assert r == t and len(t) == 200 and marks == final
    route, _ = SOURCE["ROUTE"](25, plain(trials["parked"]["25"]), roster, sink)
    assert len(route)-1 == 20 and route[-1] == 207
    assert set(early) == set(late) and {h for h in early if early[h] != late[h]} == {12, 25}
    assert {h: len(w) for h, w in early.items()} == {h: len(w) for h, w in late.items()}
    assert plain(trials["original"]["0"]) == load(HERE/"held.json.gz")["trials"]["parked"]["25"]["0"]["books"]
    assert set(data["trials"]) == set(trials["original"]) and len(data["trials"]) == 168
    count = 0
    for key, probe in data["trials"].items():
        _, visits = play(probe, int(key), roster, sink, duplicate(marks), early.copy())
        count += len(visits)
    assert count == 2390
    for arm, label in (("blank", 0), ("original", 1), ("parked", 2)):
        state, books = duplicate(marks), early.copy()
        reached = {}
        assert len(data[arm]) == 32
        for i, (case, blank) in enumerate(zip(data[arm], data["blank"]), 1):
            assert plain(case) == blank["books"] and case["arrivals"] == blank["arrivals"]
            first, _ = play(case, 12, roster, sink, state, books, label)
            for h, event in first.items():
                reached.setdefault(h, (i, event[1]))
        assert reached == {14: (2, 161), 31: (3, 108), 46: (3, 93)}
    print("Delayed replacement. The 200 arrivals and all final marks agree.")
    print("168 further releases, 2390 arrivals. Asking 12 brings the bit on 161, 108 and 93.")


def check():
    S["BASE"]["measured"]()
    _, _, roster, sink, _ = SOURCE["F"]["F"]["PRIOR"]["input_opening"]()
    past = load(HERE.parent/"past.json.gz")
    records = load(HERE.parent/"census.json.gz")
    panels = [load(HERE/name) for name in ("closings.json.gz", "held.json.gz")]
    data = load(HERE/"restore.json.gz")
    bank = load(BANK/"books.json.gz")
    for r in [load(BANK.parent/"books.json.gz")["enrolled"], bank["roster"],
              records["roster"], panels[0]["roster"], panels[1]["roster"], data["roster"]]:
        SOURCE["R"]["register"](roster, r)
    for arm, trial in bank["cuts"]["at25"].items():
        assert S["price"](trial) == (3 if arm == "parked" else 2)
    observed, snapshots = compare(roster, sink, past, records["trials"], panels)
    recovery(roster, sink, past, records["trials"], snapshots, data)
    return observed


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
