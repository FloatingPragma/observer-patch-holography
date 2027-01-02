"""Replay the three-buyer purchases and the independently recorded loop currents."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import pairwise
from json import loads
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parents[1]
SALE = run_path(str(HERE / "capture.py"))
LOOPS = run_path(str(HERE / "joint_current.py"))
P = LOOPS["P"]


def currents(level, priority, books):
    chart, address = LOOPS["layout"](level, priority)
    _, flow = LOOPS["measure"](
        chart, {v: books[k] for v, k in address.items()}, 12 if level == 202 else 10
    )
    return tuple((entry[1], entry[5]) for entry in flow)


def purchases():
    # This also verifies the minima, completed jobs, seven-buyer control and
    # the third receipt priority, which has no corresponding loop panel here.
    SALE["verify"]()
    bills = {}
    for level, rev, priority, plan, trials, words in SALE["read"](
        SALE["FILE"], SALE["DIGEST"]
    ):
        if priority == 2:
            continue
        key = level, rev, priority, plan
        chart, roles = SALE["layout"](level, priority)
        pages = {w: bytes.fromhex(s) for w, s in zip(roles, words, strict=True)}
        prices = []
        for k, pos, sale, _ in trials:
            cuts = {w: pages[w][:n] for w, n in zip(roles, pos, strict=True)}
            paid, _, _ = SALE["check_sale"](chart, roles, cuts, sale)
            prices.append(paid.total())
        assert trials[0][0] == 5 and len(set(prices)) == 1 and key not in bills
        bills[key] = (2 - prices[0], pages)
    return bills


def paired():
    bills = purchases()
    baseline = LOOPS["T"]["archive"](2) | LOOPS["T"]["archive"](3)
    raw = decompress(LOOPS["FILE"].read_bytes())
    assert sha256(raw).hexdigest() == LOOPS["DIGEST"]
    data, references = {}, {}
    for level, rev, priority, plan, extra in loads(raw):
        key = level, rev, priority, plan
        g, pages = bills.pop(key)
        original = baseline.pop(key)[2]
        assert not original.keys() & extra.keys()
        books = {int(k): bytes.fromhex(w) for k, w in (original | extra).items()}
        assert len(books) == 24 and len(pages) == 11 and pages.items() <= books.items()
        data[key] = g, currents(level, priority, books)
        if plan == "-":
            references[key[:3]] = books
    assert not bills and not baseline and len(data) == 72
    return data, references


def calibration(data):
    # Orient one paid rotation positively. Propagate the phase only along
    # observed transitions on one reference and one single on the first panel.
    assert data[202, False, 0, "4"][1][:5] == ((1, 1), (0, 1), (-1, 0), (0, -1), (1, 0))
    z = {(1, 0): 1}
    edges = []
    for plan, expected in (("-", 0), ("4", 1)):
        g, pairs = data[202, False, 0, plan]
        assert g == expected
        edges.extend((a, b, 1j**g) for a, b in pairwise(pairs[:5]))
    for _ in range(6):
        for a, b, step in edges:
            if a in z:
                z.setdefault(b, z[a] * step)
            if b in z:
                z.setdefault(a, z[b] / step)
    assert all(z[b] == step * z[a] for a, b, step in edges)
    assert z == {
        (1, 1): 1,
        (-1, -1): 1,
        (1, 0): 1,
        (-1, 0): -1,
        (0, 1): 1j,
        (0, -1): -1j,
    }
    return z


def compare(data, phase):
    success, totals = Counter(), Counter()
    linear = Counter()
    for (level, _, _, plan), (g, pairs) in data.items():
        totals[level, g] += 1
        for n, (a, b) in enumerate(pairwise(pairs)):
            # Reject any pair outside the six-pair instrument.
            if a in phase and b in phase and phase[b] == 1j**g * phase[a]:
                success[level, n] += 1
        if level == 202:
            if g == 0:
                assert pairs[14] == (1, 2)
            if g == 2:
                assert pairs[:12] == ((-1, 0), (1, 0)) * 6
            r = [a - b for a, b in pairs]
            assert (r[0] + r[2] != 2 * (1 - g) * r[1]) == (plan == "4")
            for n in range(1, 11):
                linear[n] += r[n - 1] + r[n + 1] == 2 * (1 - g) * r[n]
            assert all(abs(q) == (g != 0) for q in r[1:12])
    assert totals == {
        (202, 0): 12,
        (202, 1): 24,
        (202, 2): 12,
        (5, 0): 6,
        (5, 1): 12,
        (5, 2): 6,
    }
    for level, expected in (
        (202, [48] * 13 + [36, 12]),
        (5, [24] * 3 + [18, 6, 12] + [6] * 5),
    ):
        counts = [success[level, n] for n in range(len(expected))]
        assert counts == expected
        print(level, "adjacent phase matches starting at P5", counts)
    assert [linear[n] for n in range(1, 11)] == [44] + [48] * 9
    print("Linear recurrence from S5 through S10", sum(linear.values()) - linear[1])


def other_purchase(references, phase):
    # On the passive preparations Y's first job saves one grant on every
    # occupied opening. See CAUGHT_SIGNAL.md and TRANSFER_PRICE.md.
    comparisons = 0
    for key, raw in sorted(P["load"]().items()):
        level, rev, priority = map(int, key.split("/"))
        if level != 202:
            continue
        rates = Counter()
        for i, trial in enumerate(P["trials"](raw)):
            if i == 3:
                ref = references[level, rev, priority]
                assert all(trial[k].translate(P["STRIP"]) == w for k, w in ref.items())
            marks = [phase[q] for q in currents(level, priority, trial)[:12]]
            steps = {b / a for a, b in pairwise(marks)}
            assert len(steps) == 1
            rates[steps.pop()] += 1
        assert rates == {1: 37, 1j: 5, -1: 54}
        comparisons += 1
    assert comparisons == 4
    print("Y comparison in each of four panels, steps 1, i, -1", 37, 5, 54)


if __name__ == "__main__":
    data, references = paired()
    phase = calibration(data)
    compare(data, phase)
    other_purchase(references, phase)
