"""Recover paid copies from local books and the label placement, without service time."""

from collections import Counter, defaultdict, deque
from copy import deepcopy
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CHART = run_path(str(HERE / "page_chart.py"))
INLET = run_path(str(HERE / "inlet_read.py"))


def load(file):
    return json.loads(gzip.decompress((HERE / file).read_bytes()))


class Match:
    def __init__(self, roster, hands, tags, holes, reverse):
        self.routes = roster
        self.payers = {u: sorted((v for v in row if v is not None), reverse=reverse)
                       for u, row in roster.items()}
        self.hand = {u: roster[u].index(v) for u, v in hands.items()}
        self.balance = {u: int(u not in holes) for u in roster}
        self.labels = Counter(tags)
        self.clock = Counter()
        self.pages = defaultdict(dict)

    def transfer(self, grants, records):
        """Join the two ends of each contact in ordinal order, ignoring the saved pages."""
        for u in grants:
            self.balance[u] += 1
        pending = defaultdict(deque)
        remaining = {int(u): deque(bytes.fromhex(b)) for u, (b, _) in records.items()}
        assert len(remaining) == len(records) and all(remaining.values())
        while remaining:
            progress = False
            for u, word in list(remaining.items()):
                tag, side = divmod(word[0], 8)
                if side < 3:
                    assert self.balance[u] >= 2 and self.hand[u] == side
                    assert self.labels[u] == tag
                    v = self.routes[u][side]
                    self.hand[u] = (side+1) % 3
                    self.balance[u] -= 1
                    pending[u, v].append((tag, self.pages[u].copy()))
                else:
                    v = self.payers[u][side-3]
                    if not pending[v, u]:
                        continue
                    incoming, pages = pending[v, u].popleft()
                    assert tag == incoming
                    self.balance[u] += 1
                    self.clock[u] += 1
                    union = self.labels[u] | tag
                    if union != self.labels[u] and union.bit_count() == 2:
                        assert str(union) not in self.pages[u]
                        self.pages[u][str(union)] = [u, self.clock[u]]
                    self.labels[u] = union
                    for key, stamp in pages.items():
                        self.pages[u].setdefault(key, stamp)
                progress = True
                word.popleft()
                if not word:
                    del remaining[u]
            assert progress
        assert not any(pending.values()) and max(self.balance.values()) == 1
        assert all(self.pages[int(u)] == page for u, (_, page) in records.items())


def receipt(records, u):
    ticket, pages = records[str(u)]
    value, slot = divmod(bytes.fromhex(ticket)[0], 8)
    assert 3 <= slot <= 5
    return value, pages.get("3")


def audit(level, data, original):
    n, gate, turn = CHART["I"]["ANCHORS"][level]
    r = {int(u): row for u, row in data["roster"].items()}
    labels = CHART["mount"](n, r.__getitem__, gate, turn)
    assert set(r) == set(labels.values()) and len(r) == len(data["roster"])
    assert all(r[int(u)] == row for u, row in original["roster"].items())
    assert all(u in r[v] for u, row in r.items() for v in row if v in r)
    table = {(30, 11): (3, 1), (32, 9): (2, 3), (30, 9): (2, 1)}
    assert set(data["cases"]) == {key for key, _ in CHART["choices"]()}
    matched = {}
    for key, args in CHART["choices"]():
        delays, lo, hi, shield = args
        sites, hands, tags, donors, _ = CHART["apparatus"](n, labels, *args)
        t, w, v, z = (sites[x] for x in "TWVZ")
        first = table[lo, hi][int(delays != (1, 1))]
        unmarked = original["cases"][key[:-1] + "11"]
        assert len(data["cases"][key]) == 2
        for reverse, trial in enumerate(data["cases"][key]):
            assert set(trial) == {"capture", "W", "F"}
            parent = Match(r, hands, tags, {sites[x] for x in "TWZXY"}, bool(reverse))
            capture = trial["capture"]
            stripped = {u: bytes(c % 8 for c in bytes.fromhex(b)).hex()
                        for u, (b, _) in capture.items()}
            assert stripped == unmarked[reverse]
            parent.transfer(donors, capture)
            assert receipt(capture, t) == (first, [t, 1] if first == 3 else None)
            assert receipt(capture, w) == (3, [w, 1])
            for question in "WF":
                probe = deepcopy(parent)
                path = "WFDTVUZ" if question == "W" else "FDTVUZ"
                grants = (sites[question], z, z)
                for grant, step, route in zip(grants, trial[question],
                                              (path, "ZRSY", "ZPQX"), strict=True):
                    assert set(step) == {str(sites[c]) for c in route}
                    probe.transfer([grant], step)
                answer = 3 if question == "W" else first
                if answer != 3:
                    stamp = None
                elif shield == "U":
                    stamp = [v, 1]
                else:
                    stamp = [t, 1 if first == 3 else 2]
                for step, arm in zip(trial[question][1:], ("RSY", "PQX")):
                    for c in arm:
                        assert receipt(step, sites[c]) == (answer | 4, stamp)
                        assert probe.clock[sites[c]] == 1
                if question == "W":
                    words = [{u: b for u, (b, _) in step.items()} for step in trial["W"]]
                    assert matched.setdefault((lo, hi, shield, reverse), words) == words
    return sites


def check():
    data, original = load("pages.json.gz"), load("inlet.json.gz")
    assert set(data) == set(original) == set(map(str, CHART["I"]["ANCHORS"]))
    for label, block in data.items():
        level = int(label)
        INLET["audit"](level, original[label])
        sites = audit(level, block, original[label])
        print(level, "T, W, R, P", *(sites[c] for c in "TWRP"))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
