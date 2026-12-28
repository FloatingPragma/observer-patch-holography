"""Enumerate every single-excess continuation of six measured prefixes."""

from collections import Counter
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
CHARGE = HERE.parents[2]
local = runpy.run_path(str(CHARGE / "neighbourhood/check.py"))
contacts, working, calibrate = (local[k] for k in ("contacts", "working", "calibrate"))
panel = runpy.run_path(str(CHARGE / "transfer/check.py"))["panel"]


def book(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def add(ledger, site, increment):
    value = (ledger.get(site, 0) + increment) % 3
    if value:
        ledger[site] = value
    else:
        ledger.pop(site, None)


def read_prefix(case, roster, guide, weights):
    s, u, t, b, w, z, p, r, y, end = guide
    traffic, credits = Counter(), Counter()
    cold = panel(case["cold"], roster, traffic, credits)
    assert set(cold) == set(guide[:-1])
    residents = set(guide[:-1]) - {t}
    assert {k: n for k, (n, _) in cold.items()} == {k: int(k in residents) for k in cold}
    assert Counter(case["grants"]) == {s: 1, u: 4}
    stock = Counter(residents)
    stock.update(case["grants"])
    signed = {s: weights[s]}
    next_door = {}
    capture = None
    for cut in case["cuts"]:
        issues, receipts = Counter(), Counter()
        for name, raw in cut["entries"].items():
            station = int(name)
            doors, payers = roster[name]
            assert tuple(doors) == contacts(station)
            for mark in bytes.fromhex(raw):
                assert 0 <= mark < 6
                if mark < 3:
                    assert mark == next_door.get(station, cold[station][1])
                    next_door[station] = (mark + 1) % 3
                    issues[station, doors[mark]] += 1
                else:
                    receipts[payers[mark - 3], station] += 1
                    credits[station] += 1
        assert issues == receipts and issues
        was_captured = capture is not None
        for (payer, receiver), n in issues.items():
            stock[payer] -= n
            stock[receiver] += n
            price = weights.get(receiver, 0) * n
            add(signed, payer, -price)
            add(signed, receiver, price)
        traffic.update(issues)
        if (b, w) in receipts:
            assert credits[w] == 1 and capture is None
            assert signed == {w: weights[s]} and weights[w] == weights[s]
            assert {v: n for v, n in stock.items() if n > 1} == {w: 2}
            held = panel(cut["panel"], roster, traffic, credits)
            assert all(n == stock[k] for k, (n, _) in held.items())
            assert {k: held[k][1] for k in next_door} == next_door
            assert contacts(w)[held[w][1]] == end
            capture = frozenset(k for k, n in stock.items() if n == 1 or k == w), next_door.copy()
        if was_captured:
            assert issues == {(w, end): 1} and stock[end] == 1
    assert capture is not None and traffic[w, end] == 1
    assert max(stock.values()) == 1
    return capture


def search(guide, capture, weights, allowance):
    s, _, t, _, w = guide[:5]
    occupied, ready = capture
    assert occupied & weights.keys() == {s, t, w}
    occupied = set(occupied)
    ready = ready.copy()
    sign = weights[s]
    ledger = {w: sign}
    paths = 0
    stops = Counter()
    payable = Counter()
    stranded = Counter()
    neutral = Counter()

    def visit(site, length, extra):
        nonlocal paths
        paths += 1
        fresh = site not in occupied
        open_site = working(site)
        can_pay = open_site and (not fresh or extra < allowance)
        local_signal = length > 0 and len(ledger) == 1 and ledger.get(site) == sign
        if fresh or not open_site:
            stops[length] += 1
            if local_signal and site in weights:
                stranded[site] += 1
        if not can_pay:
            return
        if local_signal:
            (payable if site in weights else neutral)[site] += 1
        if fresh:
            occupied.add(site)
        old = ready.get(site)
        doors = contacts(site)
        for side in range(3) if old is None else (old,):
            dest = doors[side]
            ready[site] = (side + 1) % 3
            delta = weights.get(dest, 0)
            if delta:
                add(ledger, site, -delta)
                add(ledger, dest, delta)
            visit(dest, length + 1, extra + int(fresh))
            if delta:
                add(ledger, dest, -delta)
                add(ledger, site, delta)
        if old is None:
            del ready[site]
        else:
            ready[site] = old
        if fresh:
            occupied.remove(site)

    visit(w, 0, 0)
    assert ledger == {w: sign} and occupied == capture[0] and ready == capture[1]
    return paths, stops, payable, stranded, neutral


def local_controls(guide, capture, weights):
    s, _, t, _, w = guide[:5]
    occupied, ready = capture
    (relay,) = set(contacts(s)) & set(contacts(w))
    (other,) = set(contacts(relay)) - {s, w}
    assert other != t and other not in occupied and relay in occupied
    assert w not in ready and relay not in ready and working(other)
    sign = weights[s]
    assert weights.get(relay, 0) == 0 and weights[other] == sign
    for dest in (w, other):
        # All sites in occupied have one resident under the moving excess.
        # For the fourth site only, add one resident before the release.
        stock = Counter(occupied)
        stock[w] += 1
        stock[dest] += int(dest == other)
        ledger = {w: sign}
        for a, b in ((w, relay), (relay, dest)):
            assert a not in ready and stock[a] == 2 and b in contacts(a)
            stock[a] -= 1
            stock[b] += 1
            add(ledger, a, -weights.get(b, 0))
            add(ledger, b, weights.get(b, 0))
        assert {a: n for a, n in stock.items() if n > 1} == {dest: 2}
        expected = {w: -sign % 3, relay: -sign % 3} if dest == w else {
            w: sign, relay: -sign % 3, other: sign
        }
        assert ledger == expected
    return relay, other


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for this certificate.")
    weights, _ = calibrate(book(CHARGE / "books.json.gz"))
    archive = book(HERE.parent / "books.json.gz")
    assert len(archive["guides"]) == 6
    for i, guide in enumerate(archive["guides"]):
        captures = [
            read_prefix(archive["cases"][f"{i}/{j}/full"], roster, guide, weights)
            for j, roster in enumerate(archive["rosters"])
        ]
        assert len(captures) == 2 and captures[0] == captures[1]
        relay, fourth = local_controls(guide, captures[0], weights)
        print(f"guide {i}: the two-payment local control pays {fourth} via {relay}")
        for allowance in (0, 7):
            paths, stops, payable, stranded, neutral = search(guide, captures[0], weights, allowance)
            assert not payable and not stranded and not neutral
            if allowance == 0:
                assert stops == {1: 1, 2: 1, 3: 2, 4: 2, 6: 1}
            else:
                assert max(stops) == 49 and paths in (61915, 69051)
            print(f"guide {i}, extras {allowance}, prefixes {paths}, longest {max(stops)},"
                  f" signed payable/stranded {sum(payable.values())}/{sum(stranded.values())},"
                  f" neutral payable prefixes {sum(neutral.values())}")
