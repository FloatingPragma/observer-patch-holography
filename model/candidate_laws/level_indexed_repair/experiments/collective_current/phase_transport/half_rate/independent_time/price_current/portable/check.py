"""Check signed purchases using the prefix at each stop. Compare phase afterwards."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
from itertools import product
from json import loads
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = HERE.parents[1]
M = run_path(str(HERE.parent / "check.py"))
P = M["P"]
U, C, X, H, V, Y, D, PAYER = 65180, 65183, 65176, 65165, 65166, 65163, 65178, 65157
BUYERS = (X, C, D, V)
ORDER = tuple(w for w in BUYERS for _ in range(3))
END = (1, 1, 0, 0)
DIGEST = "25b80dd04bde39fe881abf19acb9ff29430c85e440dd8d497b830dfb394b22ea"
OPENINGS = "c724ee63b0a961803a3e500f58366d5acd39cc995ec9a81db31fc0ef05383c1b"


def load(path, digest):
    raw = decompress(path.read_bytes())
    assert sha256(raw).hexdigest() == digest
    return loads(raw)


def inspect_sale(chart, doors, spare, order, job):
    """Rebuild the buyer and recipient books in issue order, including marks."""
    bids, hexes = job
    words = {int(w): bytes.fromhex(s) for w, s in hexes.items()}
    pos = Counter()
    available = spare.copy()
    next_door = doors.copy()
    sent = Counter()
    for a, bid in zip(order, bids, strict=True):
        assert bid in (0, 1) and bid == (available[a] == 0)
        available[a] += bid - 1
        code = words[a][pos[a]]
        pos[a] += 1
        tag, door = divmod(code, 8)
        assert door == next_door[a]
        next_door[a] = (door + 1) % 3
        b = chart[a][0][door]
        assert words[b][pos[b]] == 8 * tag + 3 + chart[b][1].index(a)
        pos[b] += 1
        sent[a, b] += 1
        if b in available:
            available[b] += 1
    assert dict(pos) == {w: len(s) for w, s in words.items()}
    if order == ORDER:
        assert next_door == doors and tuple(available[w] for w in BUYERS) == END
        assert all(sent[a, b] == 1 for a in BUYERS for b in chart[a][0])
        assert sum(n for (a, b), n in sent.items() if b not in BUYERS) == 8
    return available


def stop(k, chart, amounts, prefix, sales):
    """Use only the appointment prefix, preparation and new purchase books."""
    old, turn, repeat, advance = sales
    pages = {w: word.translate(P["STRIP"]) for w, word in prefix.items()}
    slot = 3 + chart[U][1].index(PAYER)
    intake = pages[U][max(i for i, q in enumerate(pages[U]) if q < 3) + 1 :]
    assert pages[U].count(slot) == k and slot in intake
    start = dict(zip((U, X, V, D), amounts, strict=True))
    doors, spare, issued = {}, {}, {}
    for w in (U, C, X, H, V, Y, D):
        jobs = [q for q in pages[w] if q < 3]
        assert jobs and all(q == (jobs[0] + j) % 3 for j, q in enumerate(jobs))
        doors[w] = (jobs[-1] + 1) % 3
        issued[w] = len(jobs)
        spare[w] = start.get(w, 0) + len(pages[w]) - 2 * len(jobs)
        assert 0 <= spare[w] <= 3
    assert sum(spare.values()) == 6 and spare[H] == spare[Y] == spare[C] == 0
    buyers = {w: spare[w] for w in BUYERS}

    count = max(0, 3 * k + 1 - issued[C])
    legacy = (X, D, D) + (C,) * count + (X, X, D)
    left = inspect_sale(chart, doors, buyers, legacy, old)
    legacy_bill = sum(old[0])
    drained = not any(left[w] for w in (X, C, D))

    final = inspect_sale(chart, doors, buyers, ORDER, turn)
    inspect_sale(chart, doors, final, ORDER, repeat)
    inspect_sale(chart, doors, {**buyers, V: spare[V] + 1}, ORDER, advance)
    prices = tuple(sum(turn[0][j : j + 3]) for j in range(0, 12, 3))
    assert prices == (3 - spare[X], 2, 2 - spare[D], 3 - spare[V])
    assert sum(repeat[0]) == 8 and sum(advance[0]) == sum(prices) - 1
    assert advance[1] == turn[1]
    assert sum(prices) == 4 + spare[U] and spare[U] in (1, 2)
    assert sum(prices) == 5 + int((3 + chart[U][1].index(C)) in intake)
    return prices, legacy_bill, drained


def predict(pair):
    """Both full-turn bills suffice. No phase input."""
    g = 12 - sum(pair)
    z5 = (-1) ** (6 - pair[0])
    expected = [z5 * (1j**g) ** j for j in range(12)]
    assert expected[2] == (-1) ** (6 - pair[1])
    return g, expected


def launches(data, phases, amounts):
    """Predict the full-turn prices analytically on the older pulse purchases."""
    lab = M["SALE"]
    counts = Counter()
    for lv, rev, priority, plan, trials, words in lab["read"](
        lab["FILE"], lab["DIGEST"]
    ):
        if lv != 202 or priority == 2:
            continue
        roles = lab["layout"](lv, priority)[1]
        start = dict(zip((U, X, V, D), amounts, strict=True))
        bills = []
        for k, pos, *_ in trials[:2]:
            cuts = {
                w: bytes.fromhex(word)[:j]
                for w, j, word in zip(roles, pos, words, strict=True)
            }
            available = {
                w: start.get(w, 0) + len(cuts[w]) - 2 * lab["issues"](cuts[w])
                for w in BUYERS
            }
            x, c, d, v = (available[w] for w in BUYERS)
            assert c == 0 and 0 <= x <= 3 and 0 <= d <= 2 and 0 <= v <= 1
            bills.append(10 - x - d - v)
        original, pairs = data[lv, rev, priority, plan]
        g, expected = predict(bills)
        assert g == original and expected == [phases[q] for q in pairs[:12]]
        counts[tuple(bills)] += 1
    assert counts == {(6, 6): 12, (5, 6): 12, (6, 5): 12, (5, 5): 12}
    print("Full-turn prices inferred on previous launches", counts)


def main():
    rows = load(HERE / "turns.json.gz", DIGEST)
    initial = load(LAB / "aliases.json.gz", OPENINGS)
    original = P["load"]()
    assert [tuple(r[:3]) for r in rows] == list(
        product((False, True), (False, True), range(96))
    )
    data, _ = M["paired"]()
    phases = M["calibration"](data)
    launches(data, phases, initial[3][0])
    for rev, priority in product((False, True), repeat=2):
        chart = P["layout"](202, priority)[0]
        trials = list(P["trials"](original[f"202/{int(rev)}/{int(priority)}"]))
        totals, legacy = Counter(), Counter()
        hidden = defaultdict(dict)
        for a, b, i, sales in rows:
            if (a, b) != (rev, priority):
                continue
            free = trials[i]
            assert len(free) == 166
            results = []
            for k, (lengths, *jobs) in zip((5, 6), sales, strict=True):
                prefix = {
                    w: free[w][:j] for w, j in zip(sorted(free), lengths, strict=True)
                }
                assert all(
                    len(prefix[w]) == j
                    for w, j in zip(sorted(free), lengths, strict=True)
                )
                results.append(stop(k, chart, initial[i][0], prefix, jobs))

            pair = tuple(sum(r[0]) for r in results)
            totals[pair] += 1
            g, expected = predict(pair)
            current = M["currents"](202, priority, free)
            actual = [phases[q] for q in current[:12]]
            assert expected == actual
            raw = [(z.real, z.imag) for z in expected] if g else [(1, 1), (-1, -1)] * 6
            assert list(current[:12]) == raw

            _, bill, empty = results[0]
            legacy[g, bill, empty] += 1
            quotes = tuple(r[0][:3] for r in results)
            hidden[quotes][g] = i
            if i in (63, 94):
                assert quotes == ((1, 2, 0),) * 2 and pair == (
                    (6, 6) if i == 63 else (5, 5)
                )
        assert totals == {(6, 6): 37, (5, 6): 3, (6, 5): 2, (5, 5): 54}
        hits = sum(m for (g, b, _), m in legacy.items() if g == 2 - b)
        exhausted = sum(m for (g, b, e), m in legacy.items() if e and g == 2 - b)
        assert (hits, exhausted) == (18, 7)
        assert set(hidden[((1, 2, 0),) * 2]) == {0, 2}
        print(
            "Placement and priority",
            int(rev),
            int(priority),
            "P5/P6",
            totals,
            "old job",
            hits,
            "also drained",
            exhausted,
            "same XCD prices",
            hidden[((1, 2, 0),) * 2],
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
