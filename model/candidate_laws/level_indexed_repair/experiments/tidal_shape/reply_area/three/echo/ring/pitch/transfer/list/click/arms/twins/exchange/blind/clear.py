"""One payment clears a local grant. Check both recipients on registered copies."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
from itertools import groupby
from pathlib import Path
from runpy import run_path
from collections import Counter
import json
import sys

HERE = Path(__file__).resolve().parent
BASE = HERE
ADV = run_path(str(BASE / "advance.py"))
R = ADV["R"]
D, IDS, C, P = (R[k] for k in ("D", "IDS", "C", "P"))
grants = R["grants"]
OUT = HERE / "clear.json.gz"


def run(A, a, idx, key, src, mask, q, delay, recipient, rev):
    _, pair, hand, first = key
    h = a.hand.copy()
    s = a.stock.copy()
    for i, v in enumerate(IDS):
        h[idx[v]] = hand[i]
        s[idx[v]] = int(v not in pair)
    native = A["N"]
    b = native["reserve"](native["Settlement"](replace(a, stock=s, hand=h)), [idx[src]])
    A["FUND"](b, [idx[src]], reverse=rev)
    assert b.settled and not b.credit.any() and not b.debit.any()
    x, y = map(int, (idx[first], idx[59 - first]))
    count = C["T"]["BUDGET"]
    home, near, relay, other, side, far = D["outside"](pair)
    budget = grants(pair, mask, q, {near: 0, side: 0})
    r = native["reserve"](
        b,
        {
            x: count,
            y: count,
            int(idx[relay]): 1,
            **{int(idx[u]): g for u, (_, g) in budget.items()},
        },
    )
    offset = (first - int(r.progress[0])) % 2
    A["FUND"](r, {x: count}, limit=1 + offset, reverse=rev)
    assert r.debit[x] == 3 and not r.debit[y] and not r.credit[y]
    pay = {y: count}
    at = 1
    end = 2 * C["T"]["TURNS"]
    doors = {}
    while len(doors) < 2:
        if pay:
            A["FUND"](r, pay, limit=1, reverse=rev)
        else:
            r.advance(limit=1, reverse=rev)
        pay = {}
        at += 1
        assert at < end
        for u in (near, side):
            if r.debit[idx[u]]:
                doors[u] = next(c for c in r.words(idx[u]).tolist() if c < 3)
    settings = grants(pair, mask, q, doors)
    todo = {int(idx[u]): item for u, item in settings.items()}
    assert all(r.credit[i] < t for i, (t, n) in todo.items())
    # A fixed threshold on the relay's own receipt counter.
    irelay = int(idx[relay])
    assert r.credit[irelay] < 2 * q
    cut = None
    while todo or cut is None:
        assert at < end - 1
        if pay:
            A["FUND"](r, pay, limit=1, reverse=rev)
        else:
            r.advance(limit=1, reverse=rev)
        at += 1
        pay = {}
        for i, (threshold, g) in list(todo.items()):
            if r.credit[i] >= threshold:
                pay[i] = g
                del todo[i]
        if cut is None and r.credit[irelay] >= 2 * q:
            w = r.words(irelay).tolist()
            door = next(v for v in w if v < 3)
            if r.credit[irelay] >= 2 * q + 2 - door + 2 * delay:
                assert int(idx[near]) not in todo
                assert (int(idx[pair[1]]) in todo) == (not delay and src == pair[1])
                cut = len(w)
                pay[irelay] = 1
    A["FUND"](r, pay, limit=end - at, reverse=rev)
    assert not r.remaining and not r.settled and r.debit[x] == r.debit[y] == 480
    assert r.funding_log[irelay, cut] == (1,)
    log = []
    for u, (_, g) in settings.items():
        loc = [
            k
            for (worker, k), gifts in r.funding_log.items()
            if worker == idx[u] and k and gifts == (g,)
        ]
        assert len(loc) == 1
        log.append([u, loc[0], g])
    books = [r.words(idx[v]).tobytes().hex() for v in IDS]
    owner = int(idx[recipient])
    assert owner in (0, a.bea)
    j = int(owner != 0)
    allmarks = r.front[j, : int(r.credit[owner])].tolist()
    nativepages = [e for e in r.journal(owner) if e["kind"] == "credit"]
    assert [e["latestForeignCredit"] for e in nativepages] == allmarks
    direct = [
        [e["clock"]["credit"], e["latestForeignCredit"], e["peerFirstGateway"]]
        for e in nativepages
        if "peerFirstGateway" in e
    ]
    return [log, cut, books, direct]


def acquire():
    A = run_path(str(BASE.parent / "acquire.py"))["A"]
    setups = {}
    for key in D["singles"]():
        pr, pair, _, first = key
        home, near, relay, other, side, far = D["outside"](pair)
        for src in pair:
            for rule in "AD":
                for m in R["M"]:
                    for delay in (0, 2):
                        raw = None
                        signals = []
                        for recipient in (far, other):
                            tag = pr, relay, recipient
                            if tag not in setups:
                                setups[tag] = A["R"]["SWAP"](
                                    A["R"]["A"]["apparatus"](pr), recipient, relay
                                )
                            args = (
                                A,
                                *setups[tag],
                                key,
                                src,
                                rule,
                                m,
                                delay,
                                recipient,
                            )
                            row = run(*args, False)
                            assert row == run(*args, True)
                            if raw is None:
                                raw = row[:3]
                            assert raw == row[:3]
                            signals.append(row[3])
                        yield [*key, src, rule, m, delay, *raw, signals]


def native(record):
    rows = list(acquire())
    data = json.dumps(rows, separators=(",", ":")).encode()
    print(len(rows), sha256(data).hexdigest(), flush=True)
    if record:
        with OUT.open("xb") as f:
            f.write(compress(data, mtime=0))
    assert data == decompress(OUT.read_bytes())


SHA = "c50b8f81eaf6b28c700e7e9a3b28023076dd27df08faaf3f5041d13eae2aae15"
GATE = {0: 0, 1: 1, 7: 2}


def accepted(m, door, direct):
    """One customer's registered direct receipts, in their original order."""
    previous = None
    for ticket, (credit, mark, gateway) in enumerate(direct, 1):
        delta = mark - (2 * m + 1 - GATE[gateway])
        if door == 0:
            ok = delta == 1 or (previous == 3 and delta == 4)
        else:
            assert door == 1
            ok = delta == 2
        if ok:
            yield door, ticket, credit
        previous = delta


def read(row, slots, baseline):
    pr, pair, h, first, src, rule, m, delay, log, cut, raw, direct = row
    pair = tuple(pair)
    key = pr, pair, tuple(h), first
    index = pair.index(src)
    _, near, relay, other, side, far = D["outside"](pair)
    b = tuple(map(bytes.fromhex, raw))
    w = b[IDS.index(relay)]
    firstdoor = next(x for x in w if x < 3)
    settings = grants(
        pair, rule, m, {near: next(x for x in b[IDS.index(near)] if x < 3)}
    )
    assert [(u, g) for u, t, g in log] == [(u, g) for u, (c, g) in settings.items()]
    for u, t, g in log:
        word = b[IDS.index(u)]
        z = [j + 1 for j, c in enumerate(word) if c >= 3][settings[u][0] - 1]
        while z < len(word) and word[z] >= 3:
            z += 1
        assert z == t
    groups = [tuple(z) for _, z in groupby(w, lambda c: c >= 3)]
    blocks = []
    for arrivals, exits in zip(groups[::2], groups[1::2] + [()]):
        payers = [slots[relay][c - 3] for c in arrivals]
        assert payers.count(far) == 1 and len(set(payers)) == len(payers)
        blocks.append((int(pair[1] in payers), int(other in payers), exits))
    assert len(blocks) == 160
    n = (
        next(i for i in range(25, 29) if blocks[i - 1][:2] == (1, 1))
        + 7
        + 4 * ((m - 23) // 3)
    )
    assert blocks[: n - 1] == baseline[: n - 1]
    assert [t[:2] for t in blocks[n - 1 : n + 1]] == [
        t[:2] for t in baseline[n - 1 : n + 1]
    ]
    assert sum(map(len, groups[: 2 * (n + delay) - 1])) == cut
    before = sum(len(a) for a in groups[: 2 * (n + delay) - 2 : 2])
    assert before + 1 == 2 * m + 2 - firstdoor + 2 * delay
    assert D["P"]["NEAR"][IDS.index(relay)] == (far, other, pair[1])
    registered = []
    for customer in (far, other):
        z = 3 + slots[customer].index(relay)
        receipts = [x for x in b[IDS.index(customer)] if x >= 3]
        registered.append([i for i, c in enumerate(receipts, 1) if c == z])
    paid = [[], [], []]
    count = balance = 0
    event = None
    for j, (x, y, e) in enumerate(blocks, 1):
        count += 1 + x + y
        if j == n:
            assert count - 1 - x - y == 2 * m + 1 - firstdoor
        balance += 1 + x + y + int(j == n + delay)
        if j < 160 or e:
            assert len(e) == min(balance, 3)
        for outlet in e:
            paid[outlet].append(count)
            balance -= 1
            if j >= n + delay and balance == 0 and event is None:
                event = j, outlet, len(paid[outlet])
    assert event is not None
    for door, report in enumerate(direct):
        assert [credit for credit, mark, gateway in report] == registered[door]
        assert [mark for credit, mark, gateway in report] == paid[door]
        assert all(GATE[gateway] == firstdoor for credit, mark, gateway in report)
    selected = [
        t for door, report in enumerate(direct) for t in accepted(m, door, report)
    ]
    j, outlet, k = event
    if not delay:
        assert selected == [(outlet, k, registered[outlet][k - 1])]
        assert j == n + int((index, rule) == (0, "D"))
        assert outlet == 1 - int(index ^ (rule == "D"))
        assert [u for x, y, e in blocks[n - 1 : n + 1] for u in e] == [2, 0, 1, 2, 0]
    else:
        assert delay == 2 and j == n + 2 and outlet == 2 and not selected
    streams = tuple(tuple(z[i] for z in blocks) for i in (0, 1))
    assert all(sum(z) == 40 for z in streams)
    return (
        (key, m),
        (index, rule, delay),
        (
            streams,
            event,
            selected,
            n,
            blocks,
            direct,
            (b[IDS.index(far)], b[IDS.index(other)]),
        ),
    )


def collect():
    data = decompress(OUT.read_bytes())
    assert sha256(data).hexdigest() == SHA
    baselines = {"A": R["collect"](), "D": R["collect"](ADV["OUT"], ADV["SHA"])}
    tables = {key: {} for key in baselines["A"]}
    slots = {pr: D["P"]["slots"](pr) for pr in (False, True)}
    for row in json.loads(data):
        pr, pair, h, first, src, rule, m = row[:7]
        key = pr, tuple(pair), tuple(h), first
        base = baselines[rule][key, m][pair.index(src), rule][1]
        group, idx, result = read(row, slots[pr], base)
        assert idx not in tables[group]
        tables[group][idx] = result
    return tables


def inspect(panel):
    assert set(panel) == {(i, r, t) for i in range(2) for r in "AD" for t in (0, 2)}
    # The two customers can have identical complete signed books and still
    # receive different answers when the relay reports are included.
    assert panel[0, "D", 0][6] == panel[1, "D", 0][6]
    assert len({panel[i, r, 0][6][0] for i in (0, 1) for r in "AD"}) == 1
    for i in range(2):
        for rule in "AD":
            x, y = panel[i, rule, 0][0]
            assert (x, y) == panel[i, rule, 2][0]
            assert x == panel[i, "A", 0][0][0]
            assert y == panel[0, rule, 0][0][1]
        # The complete individual streams have the same multiplicity
        # when separated by the outlet that takes the clearing payment.
        assert Counter(v[0][i] for v in panel.values() if v[1][1] == 0) == Counter(
            v[0][i] for v in panel.values() if v[1][1] == 1
        )


def check():
    panels = collect()
    assert len(panels) == 40
    for panel in panels.values():
        inspect(panel)
    print(
        "160 immediate grants, one accepted payment each. Both customers reject all 160 delayed controls."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    if "--record" in sys.argv or "--native" in sys.argv:
        native("--record" in sys.argv)
    check()
