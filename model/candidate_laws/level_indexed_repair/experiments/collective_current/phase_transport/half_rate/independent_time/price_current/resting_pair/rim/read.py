"""Read rim payments and U's current panel on four arms at every rim site."""

from collections import Counter
from functools import cache
from gzip import decompress
from hashlib import sha256
from itertools import groupby
from json import loads
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
FILE = HERE / "runs.json.gz"
DIGEST = "97c2eeaabe5459cd4931611f5cbea93635e09440daef70bea373f1a3161bb6c9"
CONTROL = "e558a59e0975db2796c6967faeb39553ed676330d3a6a8834ff92adb7c301fec"
PARENT = run_path(str(HERE.parent / "read.py"))
J = PARENT["PRICE"]["LOOPS"]
U, P, S = J["U"], J["PAYER"], J["S"]
FEES = (88, 89, 89, 90)
SINGLE = ((-1, 0), (0, -1), (1, 0), (0, 1)) * 3
EXPECTED = (((1, 1), (-1, -1)) * 6, SINGLE, SINGLE, ((-1, 0), (1, 0)) * 6)


@cache
def layout():
    chart = PARENT["layout"](202, False)[0]
    inside, rim = PARENT["cuts"](chart)
    return chart, rim, inside


def decode(readers, page):
    assert readers == sorted(layout()[0])
    books = {u: bytes.fromhex(w) for u, w in zip(readers, page, strict=True)}
    PARENT["tickets"](layout()[0], books)
    return books


def trials():
    raw = decompress(FILE.read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    for site, (grant, readers, arms) in zip(
        sorted(layout()[1]), loads(raw), strict=True
    ):
        assert site == grant and len(arms) == 4
        for k, page in enumerate(arms):
            yield site, k, decode(readers, page)


def controls():
    raw = decompress((HERE.parent / "second.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == CONTROL
    ((readers, arms),) = [
        (readers, arms)
        for rev, flip, case, readers, arms in loads(raw)
        if not rev and not flip and case == 54
    ]
    assert [a[0] for a in arms] == [[0, 0], [1, 0], [0, 1], [1, 1]]
    return [decode(readers, arm[3]) for arm in arms]


def outside(books):
    chart, rim, inside = layout()
    return PARENT["flow"](chart, inside, rim, books)


def panel(books):
    """Reconstruct every prefix consumed by the existing 24-reader instrument."""
    chart, address = J["layout"](202, False)
    words = {v: books[u] for v, u in address.items()}
    ends = []
    for incoming, group in groupby(enumerate(words[U]), lambda t: t[1] >= 3):
        if not incoming:
            continue
        entries = list(group)
        senders = [chart[U][1][op - 3] for _, op in entries]
        marks = [v for v in senders if v in (P, S)]
        if not marks:
            continue
        if marks != [(P, S)[len(ends) % 2]]:
            return None
        ends.append(entries[-1][0] + 1)
        if len(ends) == 20:
            break
    if len(ends) != 20:
        return None

    # Follow each in-panel receipt back to the same directed issue ordinal.
    # A receipt from outside the panel is itself retained, with no further trace.
    pos = Counter()

    def include(u, end):
        while pos[u] < end:
            op = words[u][pos[u]]
            pos[u] += 1
            if op >= 3:
                v = chart[u][1][op - 3]
                if v in words:
                    n = words[u].count(op, 0, pos[u])
                    door = chart[v][0].index(u)
                    j = -1
                    for _ in range(n):
                        j = words[v].index(door, j + 1)
                    include(v, j + 1)

    include(U, ends[-1])
    observed = {v: w[: pos[v]] for v, w in words.items()}
    # Recompute using these bytes alone. No change after S10 can count.
    _, flow = J["measure"](chart, observed, 10)
    assert J["measure"](chart, words, 10)[1] == flow
    return tuple((v[1], v[5]) for v in flow), observed


@cache
def observations():
    """Map (rim site, arm index) to the net payment, pairs and changed readers."""
    _, rim, _ = layout()
    reference = controls()
    original = [panel(books) for books in reference]
    assert all(s[0] == EXPECTED[i] for i, s in enumerate(original))
    assert all(
        outside({u: books[u] for u in rim}) == FEES[i]
        for i, books in enumerate(reference)
    )
    results = {}
    for site, i, books in trials():
        fee = outside({u: books[u] for u in rim})
        outcome = panel(books)
        changed = (
            tuple(
                sorted(v for v, page in outcome[1].items() if page != original[i][1][v])
            )
            if outcome is not None
            else ()
        )
        results[site, i] = fee, outcome and outcome[0], changed
    return results


def audit():
    results = {}
    for (site, i), (fee, pairs, changed) in observations().items():
        price_ok = fee == FEES[i]
        current_ok = pairs == EXPECTED[i]
        results[site, i] = price_ok, current_ok, bool(changed)
        if not (price_ok and current_ok):
            first = next(
                (
                    k
                    for k, (x, y) in enumerate(zip(pairs or (), EXPECTED[i]), 9)
                    if x != y
                ),
                None,
            )
            print("Miss", site, i, "net", fee, "first differing intake", first)
    print("Rim, currents, panel changed", Counter(results.values()))
    return results


@cache
def joined():
    """Net, pairs, changed readers and (gap count, forecast, return, calibrated)."""
    timings = run_path(str(HERE / "timing.py"))["audit"]()
    readings = observations()
    assert len(readings) == 120 and timings.keys() == readings.keys()
    return {key: (*reading, timings[key]) for key, reading in readings.items()}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    readings = audit()
    passed, changes, misses = Counter(), {}, Counter()
    for key, (_, _, stations, timing) in joined().items():
        price, current, changed = readings[key]
        if not current:
            misses[U in stations] += 1
        gaps, predicted, observed, calibrated = timing
        if price and current and gaps == 21 and calibrated and predicted == observed:
            site, arm = key
            passed[arm] += 1
            if changed:
                changes.setdefault(site, []).append(arm)
    print("Joint successes by arm", passed, "total", passed.total())
    print("Among successes, different panel through S10", changes)
    print("Current misses by whether U's prefix changed", misses)
    assert passed == {0: 23, 1: 20, 2: 16, 3: 20}
    assert misses == {False: 32, True: 8}
    assert sum(map(len, changes.values())) == 26
    assert all(price for price, _, _ in readings.values())
    assert sum(current for _, current, _ in readings.values()) == 80
    assert sum(changed for _, _, changed in readings.values()) == 67
    assert sum(current and changed for _, current, changed in readings.values()) == 27
    wrong = {}
    for key, (_, _, _, (gaps, predicted, observed, valid)) in joined().items():
        assert gaps == 21 and valid
        if observed != predicted:
            wrong[key] = (predicted, observed)
    assert wrong == {
        (63134, 1): (15, 16),
        (63134, 2): (15, 16),
        (64844, 0): (17, 15),
        (65238, 0): (17, 15),
        (65256, 0): (17, 15),
    }
    assert [key for key in wrong if readings[key][1]] == [(64844, 0)]
