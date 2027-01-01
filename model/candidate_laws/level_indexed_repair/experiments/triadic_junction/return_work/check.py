"""Verify paid books, grant lower bounds, controlled admission dates and follow-ups."""

from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent)]
import ledger  # noqa: E402
from layout import CHART, DATA, SITES  # noqa: E402
from read import clear, plain  # noqa: E402
from repair import setups  # noqa: E402

RIM = tuple(range(32, 38))


def words(u, *pages):
    return [w for page in pages for w in bytes.fromhex(page.get(str(u), ""))]


def receipts(pr, u, *pages):
    return [(pr[u][w % 8 - 3], w // 8) for w in words(u, *pages) if w % 8 >= 3]


def count(*pages):
    return Counter(
        (u, CHART[u][w % 8]) for u in SITES for w in words(u, *pages) if w % 8 < 3
    )


def outlets(edges):
    return sorted(u for (u, v), n in edges.items() for _ in range(n) if v is None)


def working(state):
    loads, doors, _, lane = state
    assert loads == [1] * 38
    return doors, lane


def prefix(initial, k, pr, page):
    """Read k transfers of a single free surplus, stopping before the next admission."""
    loads, doors, marks, lane = initial
    loads, doors, marks = loads.copy(), doors.copy(), marks.copy()
    tape = defaultdict(bytearray)
    u = 16
    loads[u] += 1
    for _ in range(k):
        assert u is not None and loads[u] == 2
        port = doors[u]
        v = CHART[u][port]
        tape[u].append(8 * marks[u] + port)
        loads[u] -= 1
        doors[u] = (port + 1) % 3
        lane = 1 - u % 2
        if v is not None:
            tape[v].append(8 * marks[u] + 3 + pr[v].index(u))
            marks[v] |= marks[u]
            loads[v] += 1
        u = v
    assert {str(u): raw.hex() for u, raw in tape.items()} == page
    return loads, doors, marks, lane


def opening(pr, t, bit, d):
    setup = dict(setups())["16"]
    ready = [
        setup.get(u, next(k for k, v in enumerate(CHART[u]) if v is not None))
        for u in SITES
    ]
    ready[27] = CHART[27].index(t)
    marks = [bit * int(u == 3) for u in SITES]
    initial = ([int(u not in (7, 19)) for u in SITES], ready, marks, 0)
    stock = initial[0].copy()
    for u in (9, 27):
        stock[u] = 3
    stock[24] = 2
    for u in (4, 6, 16, 33, 36):
        stock[u] = 0
    pilot = d["pilot"]
    calibrated = clear((stock, ready, marks, 0), (), pr, pilot)
    assert calibrated == initial and count(pilot).total() == 9
    assert not words(19, pilot) and not words(7, pilot)
    w = words(27, pilot)
    assert receipts(pr, 27, pilot) == [(24, 0)] and w[0] >= 3
    assert sorted(w[1:]) == [0, 1, 2] and CHART[27][w[1]] == t
    assert d["calibrated"] == d["miss"]
    miss = clear(initial, (3, 5), pr, d["miss"])
    assert receipts(pr, 19, d["miss"]) == [(16, 0)]
    assert receipts(pr, 5, d["miss"]) == [(0, bit)]
    assert not words(27, d["miss"])
    assert count(d["miss"]) == Counter(
        {(3, 0): 1, (0, 5): 1, (5, 16): 1, (5, 8): 1, (8, 7): 1, (16, 19): 1}
    )
    assert miss[3] == 1
    working(miss)
    return miss


def timing(pr, t, bit, d, miss, serial):
    pair = (d["first"], d["second"])
    assert d["pilotSerial"] == list(pair)
    assert d["pilotTogether"] == [d["cuts"][0][1]]
    bill = count(*pair)
    assert bill.total() == (52 if t == 36 else 54) and outlets(bill) == [33, 35]
    threshold = {16: 13, 36: 0, 24: 15}[t]
    exposure = {16: 50, 36: 28, 24: 30}[t]
    assert count(d["first"]).total() == exposure and len(d["cuts"]) == exposure + 1
    for k, (before, after) in enumerate(d["cuts"]):
        state = prefix(miss, k, pr, before)
        final = clear(state, [16], pr, after)
        if k == 0:
            together = final
        assert working(final) == working(serial) and count(before, after) == bill
        assert receipts(pr, 19, before, after) == [(16, bit * int(k >= threshold))]
        # 16 predicts success from a local ordering with all payloads hidden.
        local = [w % 8 for w in words(16, before, after)]
        pay = CHART[16].index(19)
        receive = 3 + pr[16].index(5)
        assert local.count(pay) == local.count(receive) == 1
        assert (local.index(receive) < local.index(pay)) == (k >= threshold)
        if t != 36:
            assert words(5, before, after) == words(5, *pair)
        seen = receipts(pr, 5, before)
        if t != 36:
            assert (k >= threshold) == (seen == [(16, 0), (8, bit)])
        if k == exposure:
            assert before == d["first"] and after == d["second"]
    assert receipts(pr, 19, d["first"]) == ([] if t == 36 else [(16, bit)])
    before, after = d["local"]
    k = count(before).total()
    assert k == (13 if t == 16 else 15)
    assert before == d["cuts"][k][0]
    assert receipts(pr, 5, before) == ([(8, bit)] if t == 36 else [(16, 0), (8, bit)])
    clear(prefix(miss, k, pr, before), [5], pr, after)
    assert receipts(pr, 19, before, after) == ([] if t == 36 else [(16, bit)])
    for st, probe, mark, base in (
        (together, d["witness"][0], bit * int(t == 36), d["cuts"][0]),
        (serial, d["witness"][1], bit, pair),
    ):
        clear(st, [19], pr, probe)
        assert not words(30, d["miss"], *base)
        assert receipts(pr, 30, probe) == [(19, mark)]
    assert plain(d["witness"][0]) == plain(d["witness"][1])
    return together


def turns(pr, bit, state, pages):
    assert len(pages) == 2
    for page in pages:
        following = clear(state, RIM, pr, page)
        assert working(following) == working(state)
        assert following[2] == [bit] * 38
        assert count(page) == Counter((u, v) for u in SITES for v in CHART[u])
        assert outlets(count(page)) == list(RIM)
        state = following
    return state


def panel(pr, t, bit, d, old):
    miss = opening(pr, t, bit, d)
    assert d["miss"] == old["16"][bit]["start"]
    after_one = clear(miss, [16], pr, d["first"])
    serial = clear(after_one, [16], pr, d["second"])
    together = timing(pr, t, bit, d, miss, serial)
    if t == 24:
        return
    archive = old[str(t)][bit]
    assert (d["first"], d["second"]) == (archive["16"], archive["again"])
    if t == 16:
        match = clear(after_one, [27], pr, d["complete"])
        pages = (d["first"], d["complete"])
        swapped = clear(clear(miss, [27], pr, d["swap"][0]), [16], pr, d["swap"][1])
        alternate = clear(miss, [16, 27], pr, d["alternate"])
        assert (
            receipts(pr, 19, *d["swap"])
            == receipts(pr, 19, d["alternate"])
            == [(16, bit)]
        )
        assert swapped == alternate and working(match) == working(swapped)
        assert count(*pages) == count(*d["swap"]) == count(d["alternate"])
    else:
        match = serial
        pages = (d["first"], d["second"])
        swapped = serial
    assert outlets(count(*pages)) == [33, 35]
    assert words(19, *pages) == [
        8 * bit + 3 + pr[19].index(16),
        8 * bit + CHART[19].index(10),
    ]
    assert receipts(pr, 36, *pages) == [(27, bit * int(t == 16))]
    assert not words(36, d["miss"])
    next_states = {}
    for u in SITES:
        probe = d["next"][str(u)]
        next_states[u] = clear(match, [u], pr, probe)
        assert words(u, probe)[0] % 8 == match[1][u]
    for tag, state in (("matched", match), ("serial", serial), ("together", together)):
        turns(pr, bit, state, d["cycles"][tag])
    assert d["cycles"]["serial"][1] == d["cycles"]["together"][1]
    return match, swapped, next_states, count(*pages)


def audit():
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    previous = json.loads(
        gzip.decompress((HERE.parent / "repair.json.gz").read_bytes())
    )
    assert set(data) == set(DATA)
    assert ledger.check(CHART) == 1770
    # A single corrupted incoming payload must fail even if all bills agree.
    original = data["ordinary"]["16"][1]
    altered = original.copy()
    altered["miss"] = dict(original["miss"])
    altered["miss"]["19"] = bytes([words(19, original["miss"])[0] ^ 8]).hex()
    try:
        opening(DATA["ordinary"]["priority"], 16, 1, altered)
    except AssertionError:
        pass
    else:
        raise AssertionError("Accepted a changed mark on the missed receipt")
    for name, rows in data.items():
        pr = DATA[name]["priority"]
        assert set(rows) == {"16", "36", "24"}
        for bit in (0, 1):
            a, b, c = (
                panel(pr, t, bit, rows[str(t)][bit], previous[name])
                for t in (16, 36, 24)
            )
            assert c is None
            assert working(a[0]) == working(b[0]) and a[1] == b[0]
            assert a[3] == b[3] + Counter({(27, 16): 1})
            assert [u for u in SITES if a[0][2][u] != b[0][2][u]] == (
                [31, 36] if bit else []
            )
            left, right = rows["16"][bit], rows["36"][bit]
            assert left["cycles"]["matched"][1] == right["cycles"]["matched"][1]
            merges = []
            changes = []
            for u in SITES:
                x, y = (r["next"][str(u)] for r in (left, right))
                assert plain(x) == plain(y)
                assert working(a[2][u]) == working(b[2][u])
                if x != y:
                    changes.append(u)
                if a[2][u] == b[2][u]:
                    merges.append(u)
            assert changes == ([31, 36] if bit else [])
            assert merges == (
                [0, 3, 6, 9, 11, 13, 14, 18, 21, 22, 28, 35] if bit else list(SITES)
            )
            for r, value in ((left, bit), (right, 0)):
                assert receipts(pr, 36, r["next"]["31"]) == [(31, value)]
                assert receipts(pr, 36, r["next"]["18"]) == [(31, bit)]
                assert count(r["next"]["18"]) == Counter(
                    {(18, 31): 1, (31, 36): 1, (36, None): 1}
                )
    print(
        "All paid books agree. 1,770 deletions, 3,003 grant multisets, 111 admission cuts per message and priority."
    )
    print(
        "One extra grant matches working directions. Three extra grants match paid marks. Twelve common final sites."
    )
    print(
        "Observer 19 at credit two switches at 13, 0, 15. Observer 30 verifies the split. Every return circuit costs six."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    audit()
