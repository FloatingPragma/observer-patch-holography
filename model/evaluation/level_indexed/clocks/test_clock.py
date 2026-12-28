"""Offline book checks and optional full replays with the public archives."""
from collections import Counter
from fractions import Fraction
from graphlib import CycleError
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
from zipfile import ZipFile

import numpy as np
import pytest

from .books import certify, decode, layers, meter, regions, tick_layers
from .crossing import diaries
from .diamonds import bounds, brackets, intervals, scan
from .phase import compare, period_bound, relay

HERE = Path(__file__).parent
NEAR = json.loads((HERE.parent/"contacts.json").read_text())
FIXTURE = (HERE/"books.jsonl").read_text().splitlines()
REPLAY = os.environ.get("OPH_LEVEL_REPLAY")
ARCHIVES = os.environ.get("OPH_PAID_RELEASE")
TIMING = os.environ.get("OPH_TIMING_RECEIPT")


def unpack(case):
    return [bytes.fromhex(s) for s in case["books"]]


def check_panels(near, words, reverse=False):
    a, b = regions(near)
    books, source = decode(near, words, reverse)
    # The forecast uses the inner panel plus the preparation of the ring.
    # Check the annulus and all local prefix bounds separately.
    inner = meter(books, a)
    outer = meter(books, b)
    net = certify(books, source)
    ring = sum(net[i] for i in b-a)
    assert inner == sum(net[i] for i in a)
    assert outer == inner + ring
    listeners = [{i//2 for i in c if any(j not in c for j in near[i])} for c in (a, b)]
    assert listeners[0].isdisjoint(listeners[1])
    return inner, outer, ring


def check_initial(near, words, level):
    assert check_panels(near, words) == (12, 30, 18)
    books, source = decode(near, words)
    assert len(source) == [3070, 77018][level]
    dates = layers(books, source)
    inner, outer = [tick_layers(books, source, dates, region) for region in regions(near)]
    assert len(inner) == 12 and len(outer) == 30
    assert all(a[0] < b[0] for a, b in zip(inner, outer[18:], strict=True))
    assert [len({h for h, _ in row}) for row in (inner, outer)] == [[10, 13], [12, 18]][level]
    assert [sum(len(ids) == 1 for _, ids in row) for row in (inner, outer)] == [[1, 0], [0, 0]][level]
    check_diamonds(books, source, level)


def check_diamonds(books, source, level):
    # Even granting every entry in the settlement to the whole, while
    # retaining only each register's own interior entries in its parts.
    total = sum(map(len, books))
    minimum = []
    for row in books:
        tips = [k for k, (_, s) in enumerate(row) if s < 0]
        cuts = [tips[j*(len(tips)-1)//8] for j in range(9)]
        minimum.append(bounds(total, [b-a-1 for a, b in zip(cuts, cuts[1:])])[0])
    assert min(minimum) >= [249000, 50000][level]
    # The sharper bounds need the pooled causal order.
    expected = [
        {0: (5622, 582, 354, 2162), 11: (5716, 591, 433, 2025)},
        {0: (150903, 637, 2237, 82082), 7: (151376, 637, 2301, 83232)},
    ]
    for i, (whole, permille, contrast, windows) in expected[level].items():
        all_events, only_credits = intervals(books, source, i)
        assert all_events[0, -1] == whole
        cuts = [j*(len(all_events)-1)//8 for j in range(9)]
        parts = [all_events[a, b] for a, b in zip(cuts, cuts[1:])]
        error, ratio = bounds(whole, parts)
        assert error//1000 == permille and ratio == contrast
        assert scan(all_events) == scan(only_credits) == (windows, windows)
        check_support(all_events, level, i)


def check_support(counts, level, i):
    anchors = [j*(len(counts)-1)//3 for j in range(4)]
    wide = counts[np.ix_(anchors, anchors)]
    assert brackets(wide)[0, 3] == 0
    expected = [{0: (3462, 3595, 1435), 11: (3615, 3695, 1594)},
                {0: (98707, 95410, 43214), 7: (99375, 95787, 43786)}]
    assert (wide[0,2], wide[1,3], wide[1,2]) == expected[level][i]

    small = brackets(counts[:10:3, :10:3])
    assert min(small.values()) > 0
    for dates in ([0, 1, 2, 3], [0, 1, 3, 7]):
        t = np.array(dates)
        target = (t[None,:] - t[:,None])**4
        weight = {key: Fraction(mass, small[key]) for key, mass in brackets(target).items()}
        assert min(weight.values()) > 0
        for a, b in small:
            assert target[a,b] == sum(small[p,q]*weight[p,q] for p,q in small if a <= p < q <= b)


def test_diamond_controls():
    # Two local tips surround an intermediate send and a complete return.
    books = [[(1,-1), (1,1), (1,-1)], [(0,1), (0,-1), (0,1)]]
    source = {(0,0): (1,0), (1,1): (0,1), (0,2): (1,2)}
    full, credits = intervals(books, source, 0)
    assert full[0,1] == 3 and credits[0,1] == 1
    # A clock on exact fourth powers composes with zero error.
    assert bounds(5**4, [2**4, 3**4])[0] == 0
    exact = np.fromfunction(lambda i, j: (j-i)**4, (9,9), dtype=int)
    assert scan(exact) == (4, 0)


def test_two_panels():
    words = unpack(json.loads(FIXTURE[0]))
    assert sha256(b"".join(words)).hexdigest() == "b5c8e0724d53f514bf449c36df0453d5d7e785017d262736f3baaf4ae58cec96"
    check_initial(NEAR, words, 0)
    books, source = decode(NEAR, words)
    period = period_bound(NEAR)
    assert period == 5494
    versions = {e: h//2 for e, h in layers(books, source).items()}
    assert relay(books, source, period=period) == versions
    assert relay(books, source, period=2) != versions


def test_checks_reject_bad_evidence():
    # A missing receipt cannot be silently removed from either clock.
    words = unpack(json.loads(FIXTURE[0]))
    k = max(k for k, byte in enumerate(words[0]) if (byte & 7) >= 3)
    corrupt = words.copy()
    corrupt[0] = words[0][:k] + bytes([words[0][k] ^ 8]) + words[0][k+1:]
    with pytest.raises(AssertionError):
        decode(NEAR, corrupt)
    words[0] = words[0][:k] + words[0][k+1:]
    with pytest.raises(ValueError):
        decode(NEAR, words)
    # A final net of zero is not a ceiling when a debit comes first.
    with pytest.raises(AssertionError):
        certify([[(1, 1), (1, -1)], [(0, 1), (0, -1)]], {(0, 1):(1, 0), (1, 1):(0, 0)})
    # Both waits pass their local ceilings but depend on one another.
    with pytest.raises(CycleError):
        certify([[(1, -1), (1, 1)], [(0, -1), (0, 1)]], {(0, 0):(1, 1), (1, 0):(0, 1)})


def test_crossing():
    cases = list(map(json.loads, FIXTURE[1:]))
    common = [5, 34, 36, 35, 15, 37, 31, 7, 31]
    assert [x["setting"]["grants"] for x in cases] == [common+[9], common+[24]]
    observed = [diaries(NEAR, unpack(x)) for x in cases]
    (left, first), (right, second) = observed
    for home, count in [(7, 30), (15, 24), (14, 18)]:
        assert left[home][:count] == right[home][:count]
        assert left[home][count] != right[home][count]
    for i, send, early, grade in [(15, [3,13,23], [7,15], [3,11]),
                                  (31, [3,11,20], [3,9], [1,7])]:
        for row in [first, second]:
            outgoing, incoming, issue = row[i]
            assert outgoing == send and incoming[:2] == early and issue[:2] == grade
    for (book, row), contacts, labels in zip(observed, [(19,21), (21,19)],
                                             [(21,23), (23,21)], strict=True):
        assert tuple(row[i][1][2] for i in (15,31)) == contacts
        assert tuple(row[i][2][2] for i in (15,31)) == labels
        # The intermediate event is an actual debit by the receiving register.
        owner, _, byte, _ = book[14][19]
        assert owner == 28 and (byte & 7) < 3


def forecast(case):
    """Keep the two offers separate from the receiver scoring them."""
    reverse = case["setting"].get("reverse", False)
    books, source = decode(NEAR, unpack(case), reverse)
    marks = relay(books, source)
    assert marks == {pay: min(18, h//2) for pay, h in layers(books, source).items()}
    offers = [[marks[i, k] for k, item in enumerate(books[i]) if item == (28, 1)]
              for i in (15, 31)]
    return offers, books[28]


def score(offers, received, reverse, n):
    if min(map(len, offers)) < n:
        return "missing"
    x, y = (row[n-1] for row in offers)
    order = compare(x, y)
    if order is None:
        return "capped"
    # A debit between these two credits distinguishes different services.
    a, b = ([k for k, item in enumerate(received) if item == (i, -1)][n-1]
            for i in (15, 31))
    separate = any(sign > 0 for _, sign in received[min(a,b):max(a,b)])
    assert (order != 0) == separate
    assert (order or (1 if reverse else -1)) == ((a > b) - (a < b))
    if not separate:
        return "same"
    return "one capped" if max(x, y) == 18 else "strict"


def test_extra_message():
    for line, expected in zip(FIXTURE[1:], [(10, 11), (11, 10)], strict=True):
        case = json.loads(line)
        offers, received = forecast(case)
        assert tuple(row[2] for row in offers) == expected
        assert score(offers, received, False, 3) == "strict"
        books, source = decode(NEAR, unpack(case))
        shorter = relay(books, source, cap=10)
        third = [[shorter[i, k] for k, item in enumerate(books[i]) if item == (28, 1)][2]
                 for i in (15, 31)]
        assert compare(*third, cap=10) is None


def test_opposite_delays():
    # Two descriptions of the very same entries. All individual local
    # orders, including the merged home orders, must survive both.
    for line in FIXTURE[1:]:
        words = unpack(json.loads(line))
        books, source = decode(NEAR, words)
        marks = relay(books, source, period=period_bound(NEAR))
        slots = Counter()
        issued = {}
        for i, k in sorted(marks):
            h = 2*marks[i, k] + i%2
            pos = slots[i, h]
            assert pos < 3
            issued[i, k] = 9*(38*h+i) + 3*pos
            slots[i, h] += 1
        by_home = diaries(NEAR, words)[0]
        for first in (1, 2):
            dates = issued.copy()
            delays = {(15, 28): first, (28, 31): 3-first}
            used = set()
            for take, pay in source.items():
                contact = tuple(sorted((take[0], pay[0])))
                used.add(contact)
                dates[take] = issued[pay] + delays.get(contact, 1)
            assert delays.keys() <= used
            for home, diary in by_home.items():
                last, index = -1, Counter()
                for i, _, byte, _ in diary:
                    assert i//2 == home and words[i][index[i]] == byte
                    assert dates[i, index[i]] > last
                    last = dates[i, index[i]]
                    index[i] += 1


def replay(mode, payload=None):
    cmd = ["node", str(HERE/"replay.mjs"), REPLAY, mode]
    raw = None if payload is None else json.dumps(payload).encode()
    return subprocess.check_output(cmd, input=raw).decode().splitlines()


@pytest.mark.skipif(not REPLAY, reason="Pinned Collider files required")
def test_new_releases():
    lines = replay("controls")
    assert lines[:3] == FIXTURE
    totals = Counter()
    seen = set()
    for line in lines[3:]:
        case = json.loads(line)
        s = case["setting"]
        key = s["k"], s["reverse"], s["moved"]
        assert key not in seen
        seen.add(key)
        inner, outer, ring = check_panels(NEAR, unpack(case), s["reverse"])
        assert ring == s["moved"] and inner == s["amount"] - s["moved"]
        assert outer == s["amount"]
        totals[s["moved"]] += outer
    assert seen == {(k, r, m) for k in range(40) for r in (False, True) for m in (False, True)}
    assert totals == {False:972, True:972}


@pytest.mark.skipif(not (ARCHIVES and REPLAY), reason="R1 archives and pinned Collider files required")
def test_published_histories():
    directory = Path(ARCHIVES)
    manifest = (directory/"manifest.json").read_bytes()
    assert sha256(manifest).hexdigest() == "a4ae94857c9b84c7984e102e87211edbaf9623ba19a99882e519f11a3ecf3ca1"
    runs = {r["id"]:r for r in json.loads(manifest)["runs"]}
    openings, expected = [], []
    for name in ("LIR-01-WHOLE-L0", "LIR-01-WHOLE-L0-PLACEMENT-12", "LIR-01-WHOLE-L1"):
        f, = (x for x in runs[name]["files"] if x["role"] == "history")
        path = directory/f["name"]
        assert sha256(path.read_bytes()).hexdigest() == f["sha256"]
        with np.load(path, allow_pickle=False) as data:
            meta = json.loads(str(data["metadata"]))
            level = meta["level"]
            assert meta["law"] == "level_indexed_repair/0.1"
            active = int(data["active"].sum())
            assert np.flatnonzero(data["active"]).tolist() == list(range(active))
            assert np.all(data["opening_stock"] == data["active"]*4)
            mask = np.zeros_like(data["opening_mask"])
            mask[data["sources"]] = [1, 2, 4, 8, 16]
            assert np.array_equal(mask, data["opening_mask"])
            start = data["start"]
            words = [data["tape"][start[i]:start[i+1]].tobytes() for i in range(active)]
            check_initial(data["near"][:active].tolist(), words, level)
            openings.append(dict(names=data["names"].tolist(), hand=data["opening_hand"].tolist(),
                                 near=data["near"].ravel().tolist(), sources=data["sources"].tolist(),
                                 inactive=list(range(active,meta["sink"])), bea=meta["bea"]))
            exclude = {"metadata","names","sources","active","opening_hand","opening_stock","opening_mask","near"}
            expected.append({k:data[k].ravel().tolist() for k in data if k not in exclude})
    for line, wanted in zip(replay("archives", openings), expected, strict=True):
        actual = json.loads(line)
        assert len(wanted) == 17
        for key in wanted:
            assert actual[key] == wanted[key], key


@pytest.mark.skipif(not TIMING, reason="R22 receipt required")
def test_prepared_phase():
    assert sha256(Path(TIMING).read_bytes()).hexdigest() == "568a13dfbeef157fadfd089bc17c6b20e360ad775dd8f4c557c0b8801f696c5e"
    with ZipFile(TIMING) as archive:
        inside = json.loads(archive.read("LIR-01-TIMING-PHASE/interior/receipt.json"))
    assert inside["law"] == "level_indexed_repair/0.1"
    count = 0
    for site in inside["stations"]:
        for row in site["cases"]:
            r, s = row["R19and20"]
            a, b = row["D13and14"]
            answer = row["R21to32"]
            assert [r, s] == [int(x) for x in row["Rword"][18:20]]
            assert answer == [int(x) for x in row["Rword"][20:32]]
            assert answer == [(r + (k+2)*(s-r)) % 3 for k in range(12)]
            assert answer == [(a + 1 + k*(b-a)) % 3 for k in range(12)]
            count += 1
    assert count == 21
    site, = (s for s in inside["stations"] if s["level"] == 5)
    normal, = (v for v in site["cases"] if (v["sign"], v["shift"]) == (1, 1))
    outside, = (v for v in site["controls"] if v["control"] == "outside")
    for key in ("path","Rword","D13and14","R19and20","R21to32"):
        assert normal[key] == outside[key]
    assert len(normal["Rword"]) == 33
    assert (normal["credits"], outside["credits"]) == (214, 4272)


@pytest.mark.skipif(not REPLAY, reason="Pinned Collider files required")
def test_relay_coverage():
    lines = replay("phase")
    assert lines[:3] == FIXTURE
    results = {(r, n): Counter() for r in (False, True) for n in (3, 7)}
    for index, line in enumerate(lines[3:-1]):
        case = json.loads(line)
        reverse = bool(index%2)
        assert case["setting"] == {"k": index//2, "reverse": reverse}
        offers, received = forecast(case)
        for n in (3, 7):
            results[reverse, n][score(offers, received, reverse, n)] += 1
    for r in (False, True):
        assert results[r, 3] == {"strict":279, "one capped":46, "same":16, "missing":22, "capped":21}
        assert results[r, 7] == {"missing":383, "capped":1}
    # Reading a residue as the shortest signed separation would reverse this.
    skew = json.loads(lines[-1])
    assert skew["setting"] == {"skew": 31}
    offers, received = forecast(skew)
    assert [row[2] for row in offers] == [12, 2]
    assert score(offers, received, False, 3) == "strict"


@pytest.mark.skipif(not REPLAY, reason="Pinned Collider files required")
def test_wrap():
    period = period_bound(NEAR)
    for reverse, line in zip((False, True), replay("wrap")[3:], strict=True):
        case = json.loads(line)
        assert case["setting"]["reverse"] is reverse
        books, source = decode(NEAR, unpack(case), reverse)
        marks = relay(books, source, period=period)
        assert {i for (i, _), v in marks.items() if v >= period} == set(range(38))
        for pay, h in layers(books, source).items():
            assert marks[pay] == h//2
        # Merge only the issuers' messages and the calibrated priority.
        # Compare with every actual receiver's credit order.
        incoming = [[] for _ in books]
        for (i, k), v in marks.items():
            j = books[i][k][0]
            if j < len(books):
                incoming[j].append((v, -i if reverse else i, i))
        for j, row in enumerate(books):
            assert [i for _, _, i in sorted(incoming[j])] == [i for i, s in row if s < 0]
