"""Check receipts, prices, clock comparisons and the role of the last issue."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
EX = HERE.parents[1] / (
    "experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/"
    "list/click/arms/twins/exchange"
)
Z = run_path(str(EX / "visits" / "check.py"))
W, D, P, IDS = (Z[k] for k in ("W", "D", "P", "IDS"))
THRESHOLDS = (70, 72, 74, 76, 77, 80, 90, 94)
QUARTETS = ((20, 160, 15, 155), (3, 168, 13, 138))
SHA = {
    "others": "30c9d208fce9633d0607364fcc22448cd1638a93bf7978b0eb4a92618d54cd16",
    "register": "5b6fb546eff1230b0083a4f11e026779c7b33ef2f8d1a46b61e28af8fec9ef9e",
    "boundary": "d98e3f357d70a9dc8673fe59ca7c5e80f427dd66dd49332648bc60a267c39864",
    "source": "931c366fca0f44cd08a1157f5f5c5cce72a8988b75e16c6cdb2b0c7693742c73",
    "customers": "81c6836b4a715f81e3bcd6e10e854ef7ca276d19443ecf097be26b6d6098ff97",
    "long": "c0ef0ad04d42d6b39524a85868267f6e1918c603f597b5a0ab255813a5571a39",
}


def load(name):
    raw = decompress((HERE / (name + ".json.gz")).read_bytes())
    assert sha256(raw).hexdigest() == SHA[name]
    return json.loads(raw)


def passive():
    return {
        (pr, tuple(pair), tuple(hand), 40, prep, 0): (j, tests[0])
        for j, (pr, pair, hand, prep, _, _, tests) in enumerate(D["records"]())
        if any(j in q for q in QUARTETS)
    }


def response(bits):
    # Compare complete turns 141..156, taking a genuine predecessor at 140.
    returns = sum(bits[140:156])
    starts = sum(a == 0 and b == 1 for a, b in zip(bits[139:155], bits[140:156]))
    assert returns == 8 and starts in (4, 8)
    return starts


def check_main(key, fired, raw, reports, sales, controls, known):
    pr, pair, hand, first, prep, m = key
    if m:
        u = pair[prep - 1]
        expected, triggers = Z["S"]["trial"](key[:4], u, (5, 0), threshold=m)
        assert tuple(map(bytes.fromhex, raw)) == expected
        assert [item for batch in triggers.values() for item in batch if item[0] == pair[1]] == [
            (pair[1], 5, fired)
        ]
        assert reports == Z["C"]["reports"](pr, expected)
        if key in known:
            old_at, old_raw, old_reports, prior = known.pop(key)
            assert (fired, raw, reports) == (old_at, old_raw, old_reports)
            for (pos, bill, _), (cut, branches) in zip(prior, sales, strict=True):
                assert pos == cut and branches[3][0][0][:3] == bill
    else:
        assert [raw, reports] == controls[key][1] and fired == 0
    rel, bits = W["arrivals"](raw, pr, pair)
    for (x, y, issues), paid in zip(rel[:159], bits[:159], strict=True):
        assert len(issues) == 1 + x + y and paid == int(0 in issues)
    return rel, bits


def signed_job(priority, relay, recipient, prefix, job):
    pages = defaultdict(bytearray)
    for u, doors in ((relay, prefix), (recipient, job)):
        for door in doors:
            pages[u].append(door)
            v = P["NEAR"][IDS.index(u)][door]
            if v != 42:
                pages[v].append(3 + priority[v].index(u))
    return {str(u): word.hex() for u, word in pages.items()}


def cuts(key, fired, raw, rel, short, long, totals):
    pr, pair, hand, first, prep, m = key
    _, _, relay, other, _, _ = D["outside"](pair)
    priority = P["slots"](pr)
    assert P["NEAR"][IDS.index(relay)][1:] == (other, pair[1])
    position = sum(1 + x + y + len(z) for x, y, z in rel[:120])
    prices, baselines, full = [], [], []
    savings = Counter()
    for j, ((at, small), (pos, large)) in enumerate(zip(short, long, strict=True)):
        x, y, issued = rel[120+j]
        q = 1 + x + y
        position += q
        assert position == at == pos
        position += q
        doors = tuple((issued[0] + k) % 3 for k in range(3))
        assert doors[:q] == issued and len(small) == len(large) == 4
        assert len(small[0]) == len(large[0]) == 2
        row = []
        baseline = []
        for i, buyer in enumerate((pair[1], other)):
            index = IDS.index(buyer)
            cut = large[0][i][2]
            w = bytes.fromhex(raw[index])[:cut]
            assert len(w) == cut and (not m or i or fired != cut)
            # The buyer in this replay receives the grant strictly before or
            # after the cut. The copy is never stopped at the grant itself.
            n = sum(v < 3 for v in w)
            local = int(buyer not in pair or buyer in D["deposits"](pair)[prep])
            if m and i == 0 and fired < cut:
                local += 5
            spare = local + len(w) - 2*n - 1
            assert 0 <= spare <= 4
            job = tuple((hand[index] + n + k) % 3 for k in range(9))
            baseline.append(spare)
            if spare >= 3:
                totals["saturated"] += 1
            for k in range(4):
                sent = int(2 - i in doors[:k])
                assert large[k][i][2] == cut
                for size, sale in ((3, small[k][i]), (9, large[k][i])):
                    paid, words = sale[:2]
                    relay_cost = [int(r >= q) for r in range(k)]
                    recipient_cost = [int(r >= spare + sent) for r in range(size)]
                    assert paid == relay_cost + recipient_cost
                    assert words == signed_job(priority, relay, buyer, doors[:k], job[:size])
                    row.append(tuple(paid))
                    totals["jobs", size] += 1
                saved = sum(large[0][i][0]) - sum(large[k][i][0][k:])
                assert saved == sent
                totals["hits"] += sent
                if k == q:
                    savings[i] += saved
            if i == 0 and doors[0] == 0 and q in (2, 3) and m in THRESHOLDS[:6]:
                before, after = (large[k][i][0] for k in (2, 3))
                assert sum(before[:2]) == 0 and sum(after[:3]) == int(q == 2)
                assert sum(before[2:]) == 9 and sum(after[3:]) == 8
                totals["third", q] += 1
        prices.append(tuple(row))
        baselines.append(tuple(baseline))
        full.append(large)
    assert len(prices) == 4
    if m != 90:
        assert savings == {0: 2, 1: 2} and not any(map(sum, baselines))
    return tuple(prices), tuple(baselines), full


def compare(controls, pulses):
    groups = defaultdict(dict)
    summary = Counter()
    for (pr, pair, hand, first, prep, m), data in pulses.items():
        rel, bits, prices, baselines, full = data
        groups[pr, pair, hand, first, m][prep] = data
        starts = response(bits)
        assert starts == (8 if prep == 1 else 4)
        jobs = sum(len(z) >= 2 for x, y, z in rel[120:124])
        if m in THRESHOLDS[:6]:
            assert starts == 4*jobs and jobs == 3 - prep
        if m == 90:
            peak = max(v for v, _ in baselines)
            assert peak == 5 - prep and starts == 4 * (peak - 2)
            summary[prep, jobs] += 1
        if m == 94:
            assert jobs == 1
    for (_, pair, hand, _, m), cases in groups.items():
        left, right = cases[1], cases[2]
        if m in (90, 94):
            assert left[0][120:124] == right[0][120:124]
            assert (left[2] == right[2]) == (m == 94)
            assert left[4] != right[4]
    print("Threshold 90 by preparation and job count", summary)
    assert summary == {(i, j): c for i in (1, 2) for j, c in ((2, 8), (3, 8), (4, 4))}
    for quartet in QUARTETS:
        panels = [controls[j] for j in quartet]
        assert [response(t[1]) for t in panels] == [4, 4, 8, 8]
        for i in range(4):
            a, b, c, d = [panel[2][i] for panel in panels]
            assert Counter([a, b]) == Counter([c, d])


def check():
    reference = passive()
    domain = set(reference) | {
        (*key, prep, m)
        for key in D["singles"]()
        for prep in (1, 2)
        for m in THRESHOLDS
    }
    known = {
        (pr, tuple(pair), tuple(h), first, pair.index(u)+1, m): (pos, raw, f, bills)
        for pr, pair, h, first, u, a, m, pos, raw, f, bills in Z["load"]("sales")
        if a == 5
    }
    assert len(domain) == 328 and len(known) == 160
    controls, pulses, totals = {}, {}, Counter()
    for brief, extended in zip(load("customers"), load("long"), strict=True):
        assert brief[:-1] == extended[:-1]
        pr, pair, h, first, prep, m, fired, raw, f, sales = brief
        key = pr, tuple(pair), tuple(h), first, prep, m
        domain.remove(key)
        rel, bits = check_main(key, fired, raw, f, sales, reference, known)
        vals = cuts(key, fired, raw, rel, sales, extended[-1], totals)
        if m:
            pulses[key] = rel, bits, *vals
        else:
            controls[reference[key][0]] = rel, bits, *vals
    print(totals)
    assert not domain and not known
    assert totals["jobs", 3] == totals["jobs", 9] == 10496
    assert totals["hits"] == 4792 and totals["saturated"] == 40
    assert totals["third", 2] == 240 and totals["third", 3] == 120
    compare(controls, pulses)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
