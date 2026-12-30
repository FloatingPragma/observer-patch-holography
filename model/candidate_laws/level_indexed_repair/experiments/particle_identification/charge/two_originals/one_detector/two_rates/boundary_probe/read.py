"""Reconstruct every transfer and test which local observations determine the sign."""

from collections import defaultdict
import gzip
from itertools import combinations, product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = (0, 11, 14, 18)
FOUR = (6, 4, 12, 34)
PROGRAMME = (17, 34, 14, 18, 0, 0)
FIVE = (8, 11, 14, 17, 19)


def load(name):
    with gzip.open(HERE / name, "rt") as archive:
        return json.load(archive)


class Chart:
    def __init__(self, panel):
        self.doors, self.priority = panel["doors"], panel["priority"]
        self.size = 38
        self.sink = 40
        self.slots = [{p: i for i, p in enumerate(row)} for row in self.priority]
        assert panel["opening"]["mask"][:38] == [7] * 38
        self.base = (
            bytes(panel["opening"]["hand"]),
            sum(1 << u for u, n in enumerate(panel["opening"]["stock"][:38]) if n == 1),
        )
        assert all(n in (0, 1) for n in panel["opening"]["stock"][:38])

    def pay(self, state, u, cut=None, park=False):
        """One excess follows its ready doors; at most one worker is eligible."""
        old, occupied = state
        h = bytearray(old)
        words = defaultdict(bytearray)
        path = [u]
        while (
            u != self.sink and (occupied >> u) & 1 and (cut is None or len(path) <= cut)
        ):
            side = h[u]
            v = self.doors[u][side]
            h[u] = (side + 1) % 3
            words[u].append(56 + side)
            if v != self.sink:
                words[v].append(59 + self.slots[v][u])
            path.append(v)
            u = v
        if cut is not None:
            assert len(path) == cut + 1 and park
        if not park and u != self.sink:
            assert not occupied >> u & 1
            occupied |= 1 << u
        return (bytes(h), occupied), {i: bytes(w) for i, w in words.items()}, path

    def lab(self, state, grants):
        steps = []
        for u in grants:
            state, w, _ = self.pay(state, u)
            steps.append(tuple(w.get(x, b"") for x in LAB))
        return steps

    def check_trial(self, grant, case, programme, park, q):
        state, w, path = self.pay(self.base, grant, case["cut"], park)
        assert path[-1] == case["endpoint"] and packed(w) == case["source"]
        # At the cut the change in ready-door offsets and the one surplus
        # recover the original calibrated grant phase before any withdrawal.
        gain = sum(q[u] - q[v] for u, v in zip(path, path[1:]))
        assert (q[path[-1]] + gain) % 3 == q[grant]
        pulses = []
        for u, ref in zip(programme, case["steps"], strict=True):
            state, hits, _ = self.pay(state, u)
            assert packed(hits) == ref
            pulses.append(hits.get(11, b""))
        return path, pulses


def packed(words):
    return {str(u): w.hex() for u, w in words.items()}


def separates(labels, results):
    groups = {}
    for label, x in zip(labels, results, strict=True):
        if x in groups and groups[x] != label:
            return False
        groups[x] = label
    return True


def scoped_words(rows, delimited=False):
    if delimited:
        return tuple(rows)
    return tuple(b"".join(col) for col in zip(*rows, strict=True))


def menu(chart, labels):
    cases = [chart.pay(chart.base, u)[0] for u in FOUR]
    marked, plain = set(), set()
    for first in range(chart.size):
        rows = [chart.pay(s, first) for s in cases]
        words = [tuple(d.get(x, b"") for x in LAB) for _, d, _ in rows]
        assert not separates(labels, words)
        assert words[1] == words[2]  # negative 4 and zero 12
        for second in range(chart.size):
            second_words = [chart.lab(s, [second])[0] for s, _, _ in rows]
            grouped = list(zip(words, second_words, strict=True))
            if separates(labels, grouped):
                marked.add((first, second))
            if separates(labels, [scoped_words(g) for g in grouped]):
                plain.add((first, second))
    assert marked == {(17, 34), (34, 17), (34, 4)} and plain == {(17, 34), (34, 17)}

    all_states = []
    for parked in (False, True):
        for u in FOUR:
            st = chart.pay(chart.base, u, park=parked)[0]
            for query in (17, 34):
                st = chart.pay(st, query)[0]
            all_states.append(st)
    # Positive first receipt, even if the decoder is not told about withdrawal.
    winners = []
    for length in range(1, 5):
        for tail in product(LAB, repeat=length):
            first_hit = []
            for st in all_states:
                word = b"".join(row[1] for row in chart.lab(st, tail))
                first_hit.append(next((x for x in word if x % 8 >= 3), None))
            if None not in first_hit and separates(labels * 2, first_hit):
                winners.append(tail)
    assert winners == [(14, 18, 0, 0), (18, 14, 0, 0)]


def first_peer(chart, pulses):
    return next(chart.priority[11][x % 8 - 3] for w in pulses for x in w if x % 8 >= 3)


def calibration(chart):
    rooms = [[38 if v == 40 else v for v in row] for row in chart.doors[:38]]
    lib = run_path(str(HERE.parents[4] / "fresh_capture/read.py"))
    q = list(lib["channels"](rooms)[-1][1]) + [0, 0]
    assert [q[u] for u in FOUR] == [1, 2, 0, 0]
    return q


def predict():
    """Derive the dictionary from the older commissioning book, before opening any of the new trials."""
    old = next(
        x
        for x in load("../../books.json.gz")
        if x["uniform"] and not x["late"] and not x["reverse"] and x["guide"] is None
    )
    origin = old["opening"]
    chart = Chart(
        dict(doors=origin["doors"], priority=origin["priority"], opening=origin)
    )
    written = defaultdict(bytearray)
    for u in (27, 9, 20, 23):
        chart.base, book, _ = chart.pay(chart.base, u)
        for v, w in book.items():
            written[v].extend(w)
    assert packed(written) == {k: v["words"] for k, v in old["mount"].items()}
    q = calibration(chart)
    table = {}
    for u in range(38):
        for park in (False, True):
            state, _, path = chart.pay(chart.base, u, park=park)
            if path[-2:] != [5, 0]:
                continue
            bills = [
                sum(c % 8 >= 3 for c in step[1]) for step in chart.lab(state, [11] * 19)
            ]
            record = tuple(bills[i - 1] for i in FIVE)
            assert table.setdefault(record, q[u]) == q[u]
    assert len(table) == 26
    return table


def audit(panel, buyer):
    chart = Chart(panel)
    q = calibration(chart)
    eligible = {u for u in range(38) if chart.pay(chart.base, u)[2][-2:] == [5, 0]}
    assert len(eligible) == 19 and eligible == set(map(int, panel["other"])) | set(FOUR)
    menu(chart, [q[u] for u in FOUR])
    correct = set()
    for u in sorted(eligible):
        if u in FOUR:
            arms = panel["original"][str(u)]
            for k in range(7):
                path, pulses = chart.check_trial(u, arms[str(k)], PROGRAMME, True, q)
                assert len(path) == k + 1
                if k == 6:
                    assert first_peer(chart, pulses) == {1: 14, 2: 18, 0: 0}[q[u]]
            ref = arms["intact"]
        else:
            ref = panel["other"][str(u)]
        if u in FOUR:
            for example in (ref, arms["6"]):
                for k, step in enumerate(example["steps"][:2]):
                    actual = {
                        v: bytes.fromhex(step[str(v)]) for v in LAB if str(v) in step
                    }
                    expected = {}
                    if k and u in (4, 6):
                        winner, peer = (14, 29) if u == 6 else (18, 17)
                        expected[winner] = bytes([59 + chart.slots[winner][peer]])
                    assert actual == expected
        path, pulses = chart.check_trial(u, ref, PROGRAMME, False, q)
        assert path[-2:] == [5, 0]
        if {14: 1, 18: 2, 0: 0}[first_peer(chart, pulses)] == q[u]:
            correct.add(u)
    assert correct == set(FOUR) | {1, 8, 15, 30}
    assert set(buyer["cases"]) == set(map(str, eligible))
    _, pulses = chart.check_trial(0, buyer["fresh"], PROGRAMME, False, q)
    assert first_peer(chart, pulses) == 0

    for k in range(7):
        signatures = []
        for u in FOUR:
            c = panel["original"][str(u)][str(k)]
            signatures.append(
                tuple(
                    b"".join(bytes.fromhex(w.get(str(v), "")) for w in c["steps"][:2])
                    for v in LAB
                )
            )
        assert separates([q[u] for u in FOUR], signatures) == (k >= 4)
    signatures = {}
    for u in sorted(eligible):
        for mode, case in buyer["cases"][str(u)].items():
            _, pulses = chart.check_trial(u, case, [11] * 20, mode == "parked", q)
            bills = tuple(sum(k % 8 >= 3 for k in w) for w in pulses)
            assert any(x % 8 < 3 for x in pulses[19])  # positive closing inquiry
            signatures[u, mode] = bills
    return q, signatures


def subsets(q, signatures):
    def contrast(a, b):
        return tuple(
            x - y
            for x, y in zip(
                signatures[a, "retained"][:14],
                signatures[b, "retained"][:14],
                strict=True,
            )
        )

    assert contrast(6, 9) == contrast(12, 16) == (0,) * 11 + (2, -1, -1)
    assert (q[6] - q[9]) % 3 == 1 and (q[12] - q[16]) % 3 == 0

    for mode, n in (("retained", 14), ("parked", 19), (None, 19)):
        keys = [k for k in signatures if mode is None or k[1] == mode]
        values = [signatures[k] for k in keys]
        labels = [q[k[0]] for k in keys]
        assert not separates(labels, [v[: n - 1] for v in values])
        assert separates(labels, [v[:n] for v in values])
    keys = list(signatures)
    constraints = {
        sum(
            1 << k
            for k, (a, b) in enumerate(
                zip(signatures[i][:19], signatures[j][:19], strict=True)
            )
            if a != b
        )
        for i, j in combinations(keys, 2)
        if q[i[0]] != q[j[0]]
    }
    winners = []
    for k in range(1, 6):
        for coords in combinations(range(19), k):
            mask = sum(1 << i for i in coords)
            if all(mask & required for required in constraints):
                winners.append(tuple(i + 1 for i in coords))
    assert winners == [FIVE]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    key = predict()
    data = load("books.json.gz")
    buyers = load("buyer.json.gz")
    assert (
        [p["reverse"] for p in data] == [p["reverse"] for p in buyers] == [False, True]
    )
    for source, buyer in zip(data, buyers, strict=True):
        q, profiles = audit(source, buyer)
        subsets(q, profiles)
        reports = {k: tuple(v[i - 1] for i in FIVE) for k, v in profiles.items()}
        assert len(key) == 26 and all(key[v] == q[k[0]] for k, v in reports.items())
    print(
        "Two exterior grants suffice for the four original sources; only 4/15 additional origins pass the short decoder."
    )
    print(
        "All 19 eligible source signs, with unknown retention: only the five bills 8,11,14,17,19 suffice among subsets of size at most 5."
    )
