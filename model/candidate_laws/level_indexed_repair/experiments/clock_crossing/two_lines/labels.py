"""Identify the same source bit at the tip. Date the receipt before checking its echo."""

from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
from statistics import median


HERE = Path(__file__).resolve().parent
D = run_path(str(HERE / "detour.py"))
ROUTE = run_path(str(HERE / "routes.py"))
R = D["P"]["R"]


def read_tip(raw):
    words = bytes.fromhex(raw)
    receipts = [b for b in words if b % 8 >= 3]
    assert all(3 <= b % 8 < 6 for b in receipts)
    groups = D["P"]["intakes"](raw)
    counts = [0]*3
    dates = []
    for group in groups[:-1]:
        for side in group:
            counts[side] += 1
        dates.extend([median(counts)]*len(group))
    first = []
    for j in range(5):
        pos = next(i for i, b in enumerate(receipts) if b >> 3 & (1 << j))
        first.append((pos+1, dates[pos], receipts[pos] % 8 - 3))
    return first


def audit(row, base, tip, sources):
    books = row["books"]
    priority = base["books"][str(tip)][1]
    if row["reverse"]:
        priority = priority[::-1]
    for j, u in enumerate(sources):
        b = bytes.fromhex(books[str(u)])[0]
        assert b % 8 < 3 and b >> 3 == 1 << j
    raw = books[str(tip)]
    prefix = bytes.fromhex(raw)[:54]
    assert len(D["P"]["intakes"](prefix.hex())) > 7
    assert max(credit for credit, _, _ in read_tip(raw)) <= sum(b % 8 >= 3 for b in prefix)
    for slot, u in enumerate(priority):
        near = base["books"][str(u)][0]
        sent = [b >> 3 for b in bytes.fromhex(books[str(u)]) if b % 8 == near.index(tip)]
        # Prefixes end on different operations. Match through the last scored intake.
        received = [b >> 3 for b in prefix if b % 8 == slot+3]
        assert received and sent[:len(received)] == received, (u, len(sent), len(received))
    return priority


DIGESTS = {
    "label-whole": "8eb224757531e0812fac6837856fdabd64efb9cb4f4dacc724677b2715bfc0f6",
    "label-patch": "aa01fb91be6f5fb51856696146325e9031af55cac50d08ccb819046e7ca2036a",
    "route-whole": "8add98190caa226a8ff1f6667f2dffd4bf8e74470e7c177b9f4a27b2199c8aeb",
    "route-patch": "c378069aa4ae001d41e92d966f6fd2579b90feffe09787a0b720a640403e1e68",
    "route-follow": "304a1ca815bd7cde191a221405ce7b2d1d3b87a6f458615a318a41d40f29e731",
}


def load(key, family="label"):
    name = family+"-"+key
    raw = gzip.decompress((HERE / (name+".json.gz")).read_bytes())
    assert sha256(raw).hexdigest() == DIGESTS[name]
    return json.loads(raw)


def check(key):
    base = R["load"](key)
    graph = R["Books"](base).graph
    data = load(key)
    sources = data["sources"]
    totals = Counter()
    failures = []
    for trial, pair in zip(D["load"](key), data["trials"], strict=True):
        audit_wave(base, trial)
        tip, payer = trial["path"][:2]
        order = base["books"][str(tip)][1]
        paths = R["MOUNT"]["routes"](graph, tip, 7)
        assert [len(paths[u])-1 for u in sources] == [7]*5
        choices = [R["MOUNT"]["routes"](graph, u, 6) for u in order]
        inlets = [tuple(i for i, visited in enumerate(choices) if u in visited) for u in sources]
        assert inlets == [(0,), (1,), (2,), (0, 2), (0, 1)]
        assert [row["reverse"] for row in pair] == [False, True]
        dates = []
        for row in pair:
            priority = audit(row, base, tip, sources)
            seen = read_tip(row["books"][str(tip)])
            dates.append(seen)
            for k, (credit, date, slot) in enumerate(seen):
                ack = next(i for i, mark in enumerate(row["known"], 1) if mark >= credit)
                close = (ack+2)//3
                live = [order[i] for i in inlets[k] if trial["gap"] != 7 or order[i] != payer]
                guess = 4 if live else 5
                totals["read"] += 1
                totals["date"] += date == guess
                totals["echo"] += close == guess+3
                totals["agree"] += close == date+3
                totals["delayed"] += date == 5
                totals["spare"] += len(inlets[k]) == 2 and len(live) == 1
                totals["route"] += bool(live) and priority[slot] in live
                if date != guess or close != guess+3:
                    failures.append((sources[k], payer, trial["gap"], date, close))
        for a, b in zip(*dates, strict=True):
            totals["credit_change"] += a[0] != b[0]
            totals["date_change"] += a[1] != b[1]
    return totals, failures


def audit_wave(base, trial):
    gap = trial["gap"]
    path = trial["path"]
    for i in range(1, gap+1):
        u = path[i]
        words = bytes.fromhex(trial["books"][str(u)])
        near = base["books"][str(u)][0]
        groups = []
        incoming = True
        for b in words:
            side = b % 8
            if side < 3:
                if incoming:
                    groups.append([])
                groups[-1].append(near[side])
            incoming = side >= 3
        k = (gap-i)//2
        assert len(groups) > k+2
        assert all(set(g) == set(near) for g in groups[:k])
        assert set(groups[k]) == set(near)-{path[i-1]}
        assert set(groups[k+1]) == set(near)


def carriers(raw, k, priority, bit):
    batches = []
    issuing = True
    for b in bytes.fromhex(raw):
        if b % 8 >= 3:
            if issuing:
                batches.append(set())
            if b >> 3 & (1 << bit):
                batches[-1].add(priority[b % 8-3])
        issuing = b % 8 < 3
    assert k < len(batches)
    return batches[k-1]


def verify_routes(key):
    follow = key == "follow"
    case = "whole" if follow else key
    base = R["load"](case)
    graph = R["Books"](base).graph
    runs = load(key, "route")
    bank = D["load"](case)
    if follow:
        controls = [(row, d) for d in (3, 5, 7, 9, 11)
                    for row in bank[15:30] if row["gap"] in (0, d+2)]
    else:
        controls = [(row, d) for row in bank for d in (3, 5, 9, 11)
                    if row["gap"] in (d, d-2)]
    totals = Counter()
    failures, late = [], []
    for (control, d), row in zip(controls, runs, strict=True):
        tip, gap, path = row["tip"], row["gap"], control["path"]
        assert d == row["distance"] and tip == path[0] and gap == control["gap"]
        sources = row["sources"]
        assert sources == ROUTE["challenge" if follow else "select"](graph, path, d)
        priority = audit(row, base, tip, sources)
        audit_wave(base, control)
        raw = row["books"][str(tip)]
        answers = read_tip(raw)
        assert [b % 8 for b in bytes.fromhex(raw)[:54]] == [
            b % 8 for b in bytes.fromhex(control["books"][str(tip)])[:54]]
        first = (d+1)//2
        if follow:
            prefix = bytes(b % 8 for b in bytes.fromhex(row["books"][str(tip)])[:6*first])
            if not gap:
                original = prefix
            else:
                totals["same"] += prefix == original
                groups = D["P"]["intakes"](raw)
                assert groups[:first] == [[0, 1, 2]]*first and groups[first] == [0, 2]
        forecast = ROUTE["fronts"](graph, path, d, gap, timed=follow)
        corrected = ROUTE["fronts"](graph, path, d, gap, timed=True)
        for k, (credit, date, slot) in enumerate(answers):
            ack = next(i for i, mark in enumerate(row["known"], 1) if mark >= credit)
            close = (ack+2)//3
            expected, good, blocked = forecast[sources[k]]
            actual = carriers(row["books"][str(tip)], first, priority, k)
            guess = first + int(not good)
            totals["read"] += 1
            totals["date"] += date == guess
            totals["echo"] += close == guess+3
            totals["doors"] += expected == actual
            totals["late"] += date == first+1
            totals["mixed"] += bool(good and blocked)
            if actual != expected or date != guess or close != guess+3:
                failures.append((d, gap, path[1], sources[k], date, guess))
            if date > first:
                late.append((d, sources[k], priority[slot]))
            live = corrected[sources[k]][0]
            totals["timed"] += (actual == live and date == first+int(not live)
                                and close == date+3)
    return totals, failures, late


def switch_test():
    raw = gzip.decompress((HERE / "switch.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == "82e27c1cd91b2c442ae72653daf86ddcf4353791994c33067bd9800f38b42dc0"
    rows = json.loads(raw)
    base = R["load"]("whole")
    graph = R["Books"](base).graph
    result = []
    for a, b in zip(rows[::2], rows[1::2], strict=True):
        assert (a["switch"], b["switch"]) == (2112, 2114)
        assert (a["gap"], a["reverse"]) == (b["gap"], b["reverse"])
        for row in (a, b):
            sources = row["sources"]
            assert sources == [2208, 2438, 1344, 1302, 1472]
            assert set(row["path"]).isdisjoint(sources)
            priority = audit(row, base, 1455, sources)
            audit_wave(base, row)
            reports, tip = row["clocks"]
            assert (reports["station"], tip["station"]) == (2302, 1455)
            for clock in row["clocks"]:
                words = bytes.fromhex(row["books"][str(clock["station"])])
                operations = bytes.fromhex(clock["operations"])
                assert operations[:120] == bytes(x % 8 for x in words)
                assert len(clock["marks"]) == sum(x >= 3 for x in operations)
            raw_tip = row["books"]["1455"]
            predictions = ROUTE["fronts"](graph, row["path"], 9, row["gap"], timed=True)
            readings = read_tip(raw_tip)
            for bit, (credit, date, slot) in enumerate(readings):
                late = bit < 2 and row["gap"] == 11 and row["switch"] == 2112
                assert date == 5+late
                assert priority[slot] == [1452, 1452, 1452, 1450, 1448][bit]
                assert carriers(raw_tip, 5, priority, bit) == predictions[sources[bit]][0]
                back = next(i for i, v in enumerate(reports["marks"], 1) if v >= credit)
                assert (back+2)//3 == 8+late
            assert readings[0] == readings[1]
            assert (readings[0] != readings[2]) == (row["gap"] == 11 and row["switch"] == 2112)
        common = []
        for x, y in zip(a["clocks"], b["clocks"], strict=True):
            left, right = bytes.fromhex(x["operations"]), bytes.fromhex(y["operations"])
            ops = next(i for i, (u, v) in enumerate(zip(left, right)) if u != v)
            marks = next(i for i, (u, v) in enumerate(zip(x["marks"], y["marks"])) if u != v)
            common.append((ops, marks))
        result.append((a["gap"], a["reverse"], common))
    return result


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    for name in ("whole", "patch"):
        print(name, check(name))
        print(name, verify_routes(name)[:2])
    print("follow", verify_routes("follow"))
    print("switch", switch_test())
