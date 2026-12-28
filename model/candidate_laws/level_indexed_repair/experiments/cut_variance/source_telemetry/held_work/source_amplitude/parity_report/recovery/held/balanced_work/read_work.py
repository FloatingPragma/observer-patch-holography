"""Check the two source stages, relayed work, native clock marks and task panel."""

from argparse import ArgumentParser
from collections import Counter, defaultdict, deque
from fractions import Fraction
import json
from math import log
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from read_recovery import after_source, book, incidence, load  # noqa: E402


def join(left, right):
    return {h: left.get(h, b"") + right.get(h, b"") for h in left.keys() | right.keys()}


def reconstruct_marks(opening, initial, words):
    rows, _, _, send, _, order, _ = incidence(opening, words)
    following, prior, ok = order
    assert ok
    indegree = list(map(len, prior))
    pending = deque(i for i, n in enumerate(indegree) if n == 0)
    marks = [tuple(stamp) for stamp in initial]
    launched, fronts = {}, {0: [], 5: []}
    while pending:
        i = pending.popleft()
        home, entry, credit, op, ticket, _ = rows[i]
        if op < 3:
            launched[ticket] = marks[home]
        else:
            merged = [
                max(a, b) for a, b in zip(marks[home], launched[ticket], strict=True)
            ]
            if home in fronts:
                side = int(home == 5)
                merged[side] = credit
                fronts[home].append((credit, merged[1 - side]))
            marks[home] = tuple(merged)
        for j in following[i]:
            indegree[j] -= 1
            if indegree[j] == 0:
                pending.append(j)
    assert len(launched) == len(send) and all(n == 0 for n in indegree)
    return tuple(marks), {
        str(h): [v for _, v in sorted(data)] for h, data in fronts.items()
    }


def local_relay(state, arm, source_bits, mode):
    raw = book(arm["relay"])
    rows, _, _, sent, hit, _, _ = incidence(state, raw)
    assert sent.keys() == hit.keys()
    totals = Counter()
    data = []
    bit = None
    for h, w, v, cut in arm["windows"]:
        for payer in (h, w):
            totals[payer] += 3
        local = [
            (r[1], r[4][0])
            for r in rows
            if r[0] == v and cut < r[1] <= cut + 2 and r[3] >= 3
        ]
        assert sorted(payer for _, payer in local) == sorted((w, h))
        if bit is None:
            bit = source_bits[len(data)] if mode != "blind" else 0
        assert int(local[0][1] == h) == bit
        if v == 30:
            data.append(bit)
            bit = None
    assert len(data) == 4 and bit is None
    assert Counter(x[0] for x in sent) == totals
    assert sum(totals.values()) + len(arm["windows"]) + 6 == arm["grants"]
    return tuple(data), after_source(state, raw)


def task(state, raw, reset=False):
    entries = book(raw)
    rows, _, _, sent, hits, _, _ = incidence(state, entries)
    assert sent.keys() == hits.keys()
    local = [r for r in rows if r[0] == 51]
    tickets = [r for r in local if r[3] < 3]
    if reset:
        assert len(tickets) == 2 and [r[4][0] for r in local if r[3] >= 3] == [72]
        return after_source(state, entries)
    assert len(tickets) in (1, 3)
    first = tickets[0]
    (marker,) = [r for r in local if r[3] >= 3 and r[4][0] == 76]
    (pulse,) = [r for r in local if r[3] >= 3 and r[4][0] == 30]
    early = first[1] < marker[1]
    assert pulse[1] < first[1] if early else marker[1] < first[1]
    assert sorted(r[4][0] for r in local if r[3] >= 3) == (
        [30, 76] if len(tickets) == 1 else [30, 72, 76]
    )
    receipt = rows[hits[first[4]]]
    return (
        int(early),
        dict(
            workTicket=first[4],
            issuedAt=first[:3],
            collectedAt=receipt[:3],
            markerAt=marker[:3],
            fundedAt=pulse[:3],
        ),
        after_source(state, entries),
    )


def classes(keys):
    groups = defaultdict(list)
    for m, key in enumerate(keys):
        groups[key].append(m)
    return sorted(groups.values())


def check():
    raw = load(HERE / "books.json.gz")
    held = load(HERE.parent / "books.json.gz")
    sites = {int(h): v for h, v in held["sites"].items()}
    initial = raw["initialStamps"]
    masks = range(16)
    signatures, native_words, panels, counts, examples = [], [], [], [], {}
    passive = None
    terminal = None
    panel_terminal = None
    for m in masks:
        row = raw[str(m)]
        phase1 = book(held["modes"]["location"]["runs"][str(m)]["words"])
        phase2 = book(row["second"])
        first = after_source(sites, phase1)
        bits = [first[h]["debit"] - first[h]["credit"] - 3 for h in (0, 2, 4, 6)]
        assert bits == [1 - ((m >> k) & 1) for k in range(4)]
        count = (bits[2] + bits[3], bits[0] + bits[1])
        counts.append(count)
        end = after_source(first, phase2)
        if terminal is None:
            terminal = end
        assert end == terminal
        marks, fronts = reconstruct_marks(sites, initial, join(phase1, phase2))
        assert fronts == row["nativeMarks"]
        signatures.append(marks)
        native_words.append(tuple(tuple(fronts[str(h)]) for h in (0, 5)))
        probe = book(row["probe"])
        incidence(end, probe)
        if passive is None:
            passive = probe
        assert passive == probe and row["lane"] == 0
        for mode, trial in row["trials"].items():
            displayed, stop = local_relay(end, trial, bits, mode)
            early, dates, finish = task(stop, trial["deadline"])
            yes = sum(bits) % 2 == 0
            assert early == (
                True if mode == "blind" else yes if mode == "true" else not yes
            )
            if mode == "true":
                signal = early
                answer = displayed
                continuation = finish
                if m in (0, 1, 3, 14):
                    examples[str(m)] = dates
        remainder = row["panel"]
        cursor = task(continuation, remainder["reset"], reset=True)
        vector = [signal]
        for corner, window in zip(
            ((0, 0), (0, 2), (2, 0)), remainder["windows"], strict=True
        ):
            flag, _, cursor = task(cursor, window)
            assert flag == (count == corner)
            vector.append(flag)
        assert tuple(answer) == tuple(bits)
        if panel_terminal is None:
            panel_terminal = cursor
        assert panel_terminal == cursor
        panels.append(vector)
    groups = classes(signatures)
    assert (
        groups
        == classes(native_words)
        == [[0, 2, 4, 6, 8, 10, 12], [1, 3, 5, 7, 9, 11, 13, 15], [14]]
    )
    assert all(len(set(raw[str(i)]["retainedClass"] for i in g)) == 1 for g in groups)
    # The registered first-stage weights are (1+t*s)/16. The largest slope
    # of any bounded output of a state partition is the positive mass slope.
    partition_slope = sum(max(0, sum((-1) ** m.bit_count() for m in g)) for g in groups)
    assert Fraction(partition_slope, 16) == Fraction(1, 16)
    # Every inherited difference is older than what BOTH clock owners know.
    # max(floor, stamp) commutes with every subsequent message merge.
    owners = (0, 5)
    reference = signatures[0]
    floor = tuple(min(reference[h][j] for h in owners) for j in range(2))
    assert floor == (1931, 1910)
    assert all(s[h] == reference[h] for h in owners for s in signatures)
    clipped = [
        tuple(
            tuple(max(value, lower) for value, lower in zip(mark, floor, strict=True))
            for mark in s
        )
        for s in signatures
    ]
    assert len(set(clipped)) == 1
    at = 1929 - sites[0]["credit"] - 1
    snapshot = [words[0][at] for words in native_words]
    assert [m for m in masks if snapshot[m] == 1906] == [14]
    assert set(snapshot) == {1906, 1907}
    prob = [Fraction(3 if m.bit_count() % 2 == 0 else 1, 32) for m in masks]
    tilted = prob.copy()
    for m, delta in ((0, 1), (15, 1), (3, -1), (12, -1)):
        tilted[m] += Fraction(delta, 32)
    # This is an exact odds identity on every measured setting. Taking its log
    # gives the correlation modular score at the positive reference for any
    # perturbation of the observed count table, not just the parity tilt.
    baseline = Counter()
    for pair, weight in zip(counts, prob, strict=True):
        baseline[pair] += weight
    marg = (Fraction(1, 4), Fraction(1, 2), Fraction(1, 4))
    for (x, y), vector in zip(counts, panels, strict=True):
        assert baseline[x, y] / (marg[x] * marg[y]) == Fraction(1, 2) * 3 ** vector[0]
    means = []
    for exposure in (prob, tilted):
        bars = [
            sum(p * v[j] for p, v in zip(exposure, panels, strict=True))
            for j in range(4)
        ]
        # Reconstruct every underlying cell using only four task frequencies
        # and the measured individual count marginals; validate independently.
        table = Counter()
        for pair, p in zip(counts, exposure, strict=True):
            table[pair] += p
        margin = (Fraction(1, 4), Fraction(1, 2), Fraction(1, 4))
        law = {
            (0, 0): bars[1],
            (0, 2): bars[2],
            (2, 0): bars[3],
            (2, 2): bars[0] / 2 - sum(bars[1:]),
        }
        for i in (0, 2):
            law[i, 1] = margin[i] - law[i, 0] - law[i, 2]
            law[1, i] = margin[i] - law[0, i] - law[2, i]
        law[1, 1] = margin[1] - law[1, 0] - law[1, 2]
        assert law == table
        info = sum(
            float(p) * log(float(p / (margin[i] * margin[j])))
            for (i, j), p in law.items()
        )
        means.append(
            dict(workFrequencies=list(map(str, bars)), mutualInformationNats=info)
        )
    assert means[0]["workFrequencies"][0] == means[1]["workFrequencies"][0]
    diff = means[1]["mutualInformationNats"] - means[0]["mutualInformationNats"]
    expected = 2 * (4 / 32 * log(4 / 3) + 2 / 32 * log(2 / 3))
    assert abs(expected - diff) < 1e-14 and diff > 0
    return dict(
        opening=1502,
        origins=[0, 5],
        nativeMarkClasses=groups,
        localMarkAt1929=snapshot,
        maxClassResponseSlope="1/16",
        originClockFloor=floor,
        maxFreshCompactOrOriginClockSlope="0",
        forwardWorkSlope="1/2",
        paidPanelByMask=panels,
        sourceCounts=counts,
        workExamples=examples,
        ensembles=means,
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    data = json.dumps(check(), indent=2) + "\n"
    dest = HERE / "readings.json"
    if args.record:
        dest.write_text(data)
    assert data == dest.read_text()
    print(
        "Balanced books, propagated local clock marks, matched work and four task frequencies verified."
    )
