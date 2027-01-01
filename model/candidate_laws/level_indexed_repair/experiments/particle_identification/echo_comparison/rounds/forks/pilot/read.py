"""Audit one native reading against the paid contacts and both matched controls."""
from collections import Counter, defaultdict, deque
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "read.py"))["LAB"]
LOOPS = run_path(str(LAB / "loops.py"))
S = LOOPS["S"]
BUYERS = {178: 18, 225: 18, 143: 14, 174: 12, 219: 4, 264: 2, 319: 2}
REFERENCE = (260, 213, 168, 133, 98, 69, 96, 71, 96, 69, 44, 27, 46, 71, 100, 135)
RELAY = (135, 174, 219, 264, 215)


def history(roster, books, start):
    """Match issues to receipts in order on each contact. Carry every report."""
    current = defaultdict(Counter, {u: row.copy() for u, row in start.items()})
    q = defaultdict(deque)
    remaining = {int(h): deque(bytes.fromhex(word)) for h, word in books.items()}
    at = defaultdict(list)
    while any(remaining.values()):
        progress = False
        for u, word in remaining.items():
            near, priority = roster[str(u)]
            while word:
                door = word[0]
                assert door < 6
                if door < 3:
                    v = near[door]
                    if v != 6452:
                        q[u, v].append(current[u].copy())
                else:
                    v = priority[door-3]
                    if not q[v, u]:
                        break
                    S["deliver"](current, u, q[v, u].popleft())
                    at[u].append((v, current[u].copy()))
                progress = True
                word.popleft()
        assert progress
    assert not any(q.values())
    return at


def after(sample):
    """Use local lengths through the funding event. Check every prefix."""
    books = sample["books"]
    for h, prefix in sample["before"].items():
        assert books[h].startswith(prefix)
    return {h: word[len(sample["before"].get(h, "")):] for h, word in books.items()}


def ops(roster, books, u):
    near, priority = roster[str(u)]
    return [near[d] if d < 3 else -priority[d-3]
            for d in bytes.fromhex(books.get(str(u), ""))]


EXTRA = {102: 18, 104: 18, 106: 18, 137: 18, 139: 18, 73: 18, 50: 20, 77: 20}
DIGESTS = {
    "readings": "a7ff88dc4b40a30e69732b1ea66a0ad719729c9db2ce2f81b0e676d2b1e1f585",
    "extra": "333cbb039ea1c06cfb8f9fafe988687b0e4265f8749a9bc4041ff7b81fdeae3e",
    "passive": "6aaf4277b7e241e633d6ee6ee52b35109b35143e988d801cd17f323bea52be1e",
}


def load(name):
    raw = decompress((HERE / f"{name}.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGESTS[name]
    data = json.loads(raw)
    assert set(data["arms"]) == set(LOOPS["ARMS"])
    assert data["arms"]["original"] == data["arms"]["replaced"]
    return data


def bare(census, arm, buyer):
    case = census["trials"][arm][str(buyer)]
    books = {k: bytes(x & 7 for x in bytes.fromhex(w)).hex() for k, w in case["books"].items()}
    near = {int(k): v for k, v in census["roster"].items()}
    return S["SOURCE"]["ROUTE"](buyer, books, near, 6452)[0], books, case["purchase"]


def prefix(roster, books, path):
    """Match every local operation up to the last issue. Allow later traffic."""
    need = defaultdict(list)
    for u, v in zip(path, path[1:]):
        need[u].append(v)
        need[v].append(-u)
    for u, row in need.items():
        assert ops(roster, books, u)[:len(row)] == row, (u, row)
    return need


def check_routes(roster, plain, pilot, route, length):
    assert plain["before"] == pilot["before"]
    assert plain["tickets"] + [[260, 8, 1]] == pilot["tickets"]
    assert pilot["books"]["215"] == plain["books"]["215"] == "030204000501"
    # One unit moves up to the extra grant. Rebuild that prefix from its route.
    split = route.index(260)
    pre = route[:split+1]
    expected = prefix(roster, pilot["before"], pre)
    assert sum(map(len, expected.values())) == sum(len(w)//2 for w in pilot["before"].values())
    assert pre[-2] == 215
    j, k = [p for p in range(split, len(route)) if route[p] == 215]
    assert j == split+1 and k-j == length
    if length <= 4:
        return
    assert tuple(route[k-4:k+1]) == RELAY
    assert route[k-6:k-3] == [135, 170, 135]
    # At 260 the first issue goes to 215 and the second to 213. Check
    # every operation inside each branch, including repeat visits.
    tail = after(pilot)
    assert ops(roster, tail, 260)[:2] == [215, 213]
    main = route[split:k+1]
    assert set(main) & set(REFERENCE) == {260, 135}
    branch = defaultdict(list)
    for p in (main, REFERENCE):
        for u, v in zip(p, p[1:]):
            branch[u].append(v)
            branch[v].append(-u)
    for u, row in branch.items():
        if u != 135:
            assert ops(roster, tail, u)[:len(row)] == row, (u, row)
    if length == 20:
        expect = [-100, -174, 170, 174, -170, 100]
    elif length == 18:
        expect = [-174, 170, -100, -170, 174, 100]
    else:
        expect = [-174, 170, -170, 174, -100, 100]
    assert ops(roster, tail, 135)[:6] == expect
    assert ops(roster, after(plain), 135)[:4] == [-174, 170, -170, 174]


def reference_view(case, rows):
    """For each reference reader retain its history through its final required issue."""
    view = {}
    for u in set(REFERENCE[:-1]):
        h = str(u)
        pre = case["before"].get(h, "")
        # 260 pays the probe first. Other sites each receive and pay once per visit.
        word = case["books"][h][:len(pre)+4*REFERENCE.count(u)]
        n = sum(d >= 3 for d in bytes.fromhex(word))
        reports = tuple((v, m[u], m[0], m[71]) for v, m in rows[u][:n])
        view[u] = (pre, word, reports)
    # Include the common first encounter at 135 and the reply at 170.
    for u in (135, 170):
        h = str(u)
        pre = case["before"].get(h, "")
        word = case["books"][h][:len(pre)+4]
        n = sum(d >= 3 for d in bytes.fromhex(word))
        view[u] = pre, word, tuple((v, m[u], m[0], m[71]) for v, m in rows[u][:n])
    return view


def check_case(start, roster, sample, reporter):
    at = history(roster, sample["books"], start)
    assert [v for v, _ in at[215]] == [170, 260, 264]
    assert [[row[215], row[0], row[reporter]] for _, row in at[215]] == sample["readings"]
    return [row for _, row in at[215]]


def counterexample(loops):
    """Transfer within each apparatus setting only. Equal unassisted totals survive."""
    special = (219, 174, 135)
    for u, count, flight in ((178, 0, 15), (174, 1, 9)):
        p = loops[u]
        i, j, k = [z for z, h in enumerate(p) if h == 215]
        assert p[j-1] == 260 and tuple(p[k-5:k+1]) == (170, *RELAY)
        assert k-4-(j-1) == flight
        assert len(REFERENCE)-1 == 15
        for path, total in (([31]+p, 48), (p[j-1:k+1], 18)):
            turns = list(zip(path, path[1:], path[2:]))
            assert turns.count(special) == count
            assert len(turns)+6*count == total


def audit():
    counterexample(LOOPS["paths"]())
    initial, extra, passive = map(load, ("readings", "extra", "passive"))
    menu = {**BUYERS, **EXTRA}
    past = LOOPS["load"](LAB / "past.json.gz")
    census = LOOPS["load"](LAB / "census.json.gz")
    selected = set()
    for u in census["trials"]["original"]:
        route = bare(census, "original", int(u))[0]
        hits = [i for i, v in enumerate(route) if i and v == 215]
        if len(hits) >= 3 and tuple(route[hits[2]-4:hits[2]+1]) == RELAY:
            selected.add(int(u))
    assert selected - set(BUYERS) == set(EXTRA)
    for arm in LOOPS["ARMS"]:
        start = LOOPS["clocks"](past["at25/"+arm])
        for data, buyers in ((initial, BUYERS), (extra, EXTRA), (passive, menu)):
            assert set(map(int, data["arms"][arm])) == set(buyers)
        views = []
        for buyer, length in menu.items():
            data = initial if buyer in BUYERS else extra
            roster = data["roster"]
            route, books, ticket = bare(census, arm, buyer)
            plain, pilot = data["arms"][arm][str(buyer)]
            other, = passive["arms"][arm][str(buyer)]
            assert plain["books"] == other["books"] == books
            assert plain["tickets"] == other["tickets"] == [ticket]
            check_routes(roster, plain, pilot, route, length)
            baseline = check_case(start, roster, plain, 71)
            separate = check_case(start, passive["roster"], other, 143)
            assert separate == baseline
            # Make the forecast without reading the active copy.
            call = other["readings"][1][2] < 21
            active = check_case(start, roster, pilot, 71)
            assert [row[71] for row in baseline] == [57]*3
            assert [row[71] for row in active] == [57, 57, 59 if call else 57]
            assert [row[100] for row in baseline] == [42]*3
            assert [row[100] for row in active] == [42, 42, 43 if call else 42]
            assert call == (length in (18, 20))
            if buyer in (178, 174, 143, 225):
                rows = history(roster, pilot["books"], start)
                views.append(reference_view(pilot, rows))
        assert len(views) == 4 and all(v == views[0] for v in views)
        print(arm, "15 comparisons at 215, 10 rises. Two earlier meetings at 135.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Require assertions.")
    audit()
