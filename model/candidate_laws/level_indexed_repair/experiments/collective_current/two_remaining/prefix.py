"""An indistinguishable local prefix and a clock comparison using other books."""

from collections import Counter
from fractions import Fraction
from itertools import groupby
import gzip
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
D = run_path(str(HERE / "drift.py"))
R = D["R"]
FILE = HERE / "prefix.json.gz"
CENTRE = 123592
RELAY = 123599
OTHER = 123594


def verify_runs(records):
    """Check all books used in the proof and both directions of the drift bound."""
    first, second = records
    target = str(CENTRE)
    left, right = (bytes.fromhex(r[target]) for r in records)
    assert left[:183] == right[:183] and left[183] != right[183]
    panel = R["region"](CENTRE, 4)
    assert len(panel) == 28
    saved = json.loads(gzip.decompress(R["sample"]["EXTRA"].read_bytes()))
    reference, = [pages for seed, _, pages in saved if seed == 86068]
    assert first == {str(u): reference[str(u)] for u in panel}
    proof = json.loads((HERE / "prefix_proof.json").read_text(encoding="utf-8"))
    total = Counter()
    budget = 0
    ratios = []
    tied = []
    spread = []
    for run, (pages, item) in enumerate(zip(records, proof, strict=True)):
        assert set(pages) == set(map(str, panel))
        books = {v: R["Ledger"](v, pages[str(v)]) for v in panel}
        words, edges, credits = D["tickets"](pages, books, panel)
        assert [credits[CENTRE][j] for j in (0, 1, 25, 39)] == [3, 6, 63, 90]
        own = [words[CENTRE, j] for j in range(40)]
        assert own[0] == own[1] and own[25] == own[39]
        assert bytes.fromhex(pages[target])[3:183] == b"".join(x + y for _, x, y in own)
        a, b, c, d = [(CENTRE, j) for j in (0, 1, 25, 39)]
        ratio = 15 - run
        endpoints, cost = D["combination"](item["ratio"], edges, words)
        m = -endpoints[d]
        assert m > 0
        assert endpoints == Counter({a: -m*ratio, b: m*ratio, c: m, d: -m})
        activity = D["uniform"](words, edges)
        assert activity[d] - activity[c] == ratio * (activity[b] - activity[a])
        ratios.append((ratio, Fraction(cost, m)))

        # A second sum tests the *whole* common prefix at once. The repeated
        # classes must cancel separately in each preparation.
        endpoints, charge = D["combination"](item["common"], edges, words)
        assert all(v == CENTRE and j < 40 for (v, j), x in endpoints.items() if x)
        total.update(endpoints)
        budget += charge

        dates = {(v, j): t for v, row in item["dates"] for j, t in enumerate(row)}
        diameter = D["spread"](dates, words, edges)
        tied.append([dates[CENTRE, j] for j in range(40)])
        spread.append(Fraction(diameter, dates[b] - dates[a]))
    assert tied[0] == tied[1]
    weight = total[CENTRE, 1]
    assert weight > 0 and total == Counter({(CENTRE, 0): -weight, (CENTRE, 1): weight})
    assert max(spread) == Fraction(weight, budget)
    return ratios, spread


def entry(pages, flip, at, peer, outgoing, number):
    sides = R["neighbours"](at)
    others = sorted((v for v in sides if v >= 0), reverse=flip)
    tag = sides.index(peer) if outgoing else others.index(peer) + 3
    hits = [i for i, b in enumerate(bytes.fromhex(pages[str(at)])) if b % 8 == tag]
    return hits[number - 1] if len(hits) >= number else None


def forecasts(pages, flip):
    """Use only the third book, including its own incoming priority."""
    x = entry(pages, flip, OTHER, RELAY, True, 33)
    y = entry(pages, flip, OTHER, RELAY, False, 35)
    z = entry(pages, flip, OTHER, 123637, False, 23)
    word = bytes.fromhex(pages[str(OTHER)])
    first = None if x is None or y is None else x < y
    if y is None or z is None:
        return first, None
    separate = any(b % 8 < 3 for b in word[min(y, z):max(y, z)])
    return first, separate


def cutoff(pages, flip):
    """Stop at intake closure. No outgoing side from the next dispatch is read."""
    word = bytes.fromhex(pages[str(RELAY)])
    i = entry(pages, flip, RELAY, CENTRE, False, 31)
    if i is None:
        return None
    end = next((p for p in range(i + 1, len(word)) if word[p] % 8 < 3), None)
    if end is None:
        return None
    return word[:end]


def relay_bit(prefix):
    """One local comparison, after checking the operating conditions."""
    if not prefix or prefix[-1] % 8 < 3:
        return None
    slots = [b % 8 for b in prefix]
    issues = [b for b in slots if b < 3]
    door = R["neighbours"](RELAY).index(CENTRE)
    if not issues or issues[0] != 0 or door != 2:
        return None
    assert all(side == i % 3 for i, side in enumerate(issues))
    if issues.count(door) != 34:
        return None
    # A previous short batch ended with only the resident. No later intake
    # can build a queue in this unmodified stock-four preparation.
    if not any(len(list(row)) < 3 for paid, row in groupby(slots, lambda k: k < 3) if paid):
        return None
    credits = len(slots) - len(issues)
    assert 1 <= credits + 3 - len(issues) <= 3
    return credits >= 102


def immediate(pages, flip):
    """Does the first dispatch after receiving 31 include reply 35?"""
    prefix = cutoff(pages, flip)
    if prefix is None:
        return None
    local = bytes.fromhex(pages[str(CENTRE)])
    other = bytes.fromhex(pages[str(RELAY)])
    for outgoing, number in ((False, 31), (True, 35)):
        j = entry(pages, flip, CENTRE, RELAY, not outgoing, number)
        k = entry(pages, flip, RELAY, CENTRE, outgoing, number)
        if j is None or k is None:
            return None
        assert local[j] >> 3 == other[k] >> 3
    first = len(prefix)
    reply = entry(pages, flip, RELAY, CENTRE, True, 35)
    end = next((p for p in range(first + 1, len(other)) if other[p] % 8 >= 3), len(other))
    assert end - first <= 3
    return first <= reply < end


def read(controls=False):
    path = HERE / "prefix_controls.json.gz" if controls else FILE
    rows = json.loads(gzip.decompress(path.read_bytes()))
    expected = {(False, i, j) for i in range(4) for j in range(3)} if controls else {
        (flip, i, j) for flip in (False, True) for i in range(3) for j in range(4)
    }
    assert len(rows) == len(expected)
    assert {(f, i, j) for f, i, j, _, _ in rows} == expected
    return {(f, i, j): pages for f, i, j, pages, _ in rows}


def predictions(records):
    for (flip, i, j), pages in records.items():
        first, revised = forecasts({str(OTHER): pages[str(OTHER)]}, flip)
        measured = immediate({str(v): pages[str(v)] for v in (CENTRE, RELAY)}, flip)
        direct = relay_bit(cutoff({str(RELAY): pages[str(RELAY)]}, flip))
        yield flip, i, j, first, revised, direct, measured


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    primary = read()
    print(verify_runs([primary[False, j, j] for j in (0, 1)]))
    for label, records in (("primary", primary), ("controls", read(True))):
        for result in predictions(records):
            print(label, *result)
