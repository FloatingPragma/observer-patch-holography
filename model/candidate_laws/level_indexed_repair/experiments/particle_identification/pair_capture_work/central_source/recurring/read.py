"""Forecast every free receipt from a separate first-door survey and the source bids."""

from collections import Counter, defaultdict
from copy import deepcopy
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
C, D = 389, 83
LAUNCH = (148, 153, 397, 148, 153, 397, 148, 153)


def load(path):
    with gzip.open(path, "rt") as stream:
        return json.load(stream)


def ticket(chart, sink, raw, u, door):
    v = chart[u][0][door]
    raw[u].append(door)
    if v != sink:
        raw[v].append(3 + chart[v][1].index(u))
    return v


def match(raw, record):
    assert {str(u): b.hex() for u, b in raw.items() if b} == record


class CounterBook:
    def __init__(self, chart, sink, doors):
        self.chart, self.sink = chart, sink
        self.doors = doors.copy()
        self.stock = dict.fromkeys(chart, 1)
        for u in (*chart[C][0], D):
            self.stock[u] = 0
        self.dates = Counter()

    def fund(self, u, receipt):
        assert receipt == [u, self.dates[u]]
        self.stock[u] += 1

    def pay(self, raw, u):
        assert self.stock[u] >= 2
        v = ticket(self.chart, self.sink, raw, u, self.doors[u])
        self.doors[u] = (self.doors[u] + 1) % 3
        self.stock[u] -= 1
        self.dates[u] += 1
        if v != self.sink:
            self.dates[v] += 1
            self.stock[v] += 1
        return v

    def walk(self, u, words, hold=False):
        raw, path = defaultdict(bytearray), [u]
        while u != self.sink and self.stock[u] >= 2 and not (hold and u == C):
            u = self.pay(raw, u)
            path.append(u)
        match(raw, words)
        return path

    def setup(self, q, sites, setup):
        raw = defaultdict(bytearray)
        for i, (v, f) in enumerate(zip(sites, setup["funded"], strict=True)):
            self.fund(C if i < q else v, f)
            if i < q:
                assert self.pay(raw, C) == v
        match(raw, setup["books"])
        assert self.stock[D] == 0 and all(
            n == 1 for u, n in self.stock.items() if u != D
        )

    def flight(self, u, row):
        self.fund(u, row["funded"])
        return self.walk(u, row["books"])


def silenced(b, cycle, science, redemption, reference, enabled):
    responses, n = [], 0
    for u, row, full in zip(LAUNCH, science, reference, strict=True):
        b.fund(u, row["funded"])
        p = b.walk(u, row["pieces"][0], hold=True)
        parts = [p]
        for receipt, refusal, book in zip(
            row["replacements"], row["refusals"], row["pieces"][1:], strict=True
        ):
            v = cycle[n % 3]
            assert enabled and p[-1] == C and b.stock[v] == 1
            assert receipt == refusal == [v, b.dates[v]]
            b.fund(v, receipt)
            p = b.walk(v, book, hold=True)
            parts.append(p)
            n += 1
        path = [x for part in parts for x in part]
        if enabled:
            assert path == full
            assert sum(u == C for u in full[:-1]) == len(parts) - 1
        else:
            assert len(parts) == 1
        responses.append(path)
    # Spending all retained admissions repeats the active source's earlier
    # jobs at its real three neighbours, with no external grant.
    raw, outlets = defaultdict(bytearray), []
    while b.stock[C] >= 2:
        outlets.append(b.pay(raw, C))
    match(raw, redemption["books"])
    assert redemption["refused"] == b.dates[C] and b.stock[C] == 1
    b.fund(C, redemption["rescue"])
    raw = defaultdict(bytearray)
    b.pay(raw, C)
    match(raw, redemption["final"])
    if enabled:
        assert outlets == [v for p in reference for u, v in zip(p, p[1:]) if u == C]
        assert n == len(outlets)
    return responses, len(outlets)


def late(book, branches):
    terminals, next_shots = [], {}
    v = book.chart[C][0][book.doors[C]]
    assert v == 390
    for label in ("bypass", "issue"):
        b, row = deepcopy(book), branches[label]
        b.fund(C if label == "issue" else v, row["funded"])
        raw = defaultdict(bytearray)
        if label == "issue":
            assert b.pay(raw, C) == v
        match(raw, row["local"])
        pre = b.walk(v, row["clearance"])
        assert len(pre) == 26 and C not in pre and pre[-1] == b.sink
        terminals.append((pre, b.stock, b.doors))
        next_shots[label] = {
            u: deepcopy(b).flight(u, row["science"][str(u)]) for u in (148, 153)
        }
    a, b = terminals
    assert a[:2] == b[:2] and [u for u in a[2] if a[2][u] != b[2][u]] == [C]
    evidence = {}
    for u in (148, 153):
        p, q = (next_shots[label][u] for label in ("bypass", "issue"))
        h = p.index(C)
        assert p[: h + 1] == q[: h + 1] and (p[h + 1], q[h + 1]) == (390, 412)
        evidence[u] = (
            h,
            len(p) - 1,
            len(q) - 1,
            p[1:].count(148),
            q[1:].count(148),
            p[1:].count(D),
            q[1:].count(D),
        )
    assert evidence == {
        148: (115, 504, 1016, 4, 6, 0, 0),
        153: (4, 277, 656, 3, 6, 2, 2),
    }
    return evidence


def audit():
    parent = load(HERE.parent / "books.json.gz")
    books = load(HERE / "books.json.gz")
    chart = {int(u): v for u, v in parent["chart"].items()}
    sink = parent["sink"]
    assert set(books) == {"1477", "1478"}
    audit_rows = {}
    for seed, panel in books.items():
        ballots = bytes.fromhex(panel["survey"]["ballots"])
        doors = dict(zip(sorted(chart), ballots, strict=True))
        raw = defaultdict(bytearray)
        for u, d in doors.items():
            assert d < 3
            ticket(chart, sink, raw, u, d)
        match(raw, panel["survey"]["books"])
        neighbors = chart[C][0]
        sites = neighbors[doors[C] :] + neighbors[: doors[C]]
        series = []
        for q in range(4):
            b = CounterBook(chart, sink, doors)
            b.setup(q, sites, panel[str(q)]["setup"])
            paths = []
            for j, (u, obs) in enumerate(
                zip(LAUNCH, panel[str(q)]["science"], strict=True)
            ):
                paths.append(b.flight(u, obs))
                if (seed, q, j) == ("1478", 1, 1):
                    switched = late(b, panel["late"])
            series.append(paths)
        assert series[0] == series[3]
        discounts = {}
        for name in ("matching", "stopped"):
            b = CounterBook(chart, sink, doors)
            b.setup(1, sites, panel["1"]["setup"])
            _, discounts[name] = silenced(
                b,
                sites[1:] + sites[:1],
                panel[name]["science"],
                panel[name]["redemption"],
                series[1],
                name == "matching",
            )
        counts = [p[:-1].count(C) for p in series[1]]
        assert sum(counts) == discounts["matching"]
        assert counts == (
            [1, 3, 0, 0, 3, 0, 2, 1] if seed == "1477" else [1, 3, 0, 1, 0, 4, 3, 1]
        )
        changed = [
            j + 1
            for j, (p, r) in enumerate(zip(series[0], series[1], strict=True))
            if p != r
        ]
        audit_rows[seed] = {
            "returns": counts,
            "changed": changed,
            "redeemed": discounts,
        }
    deck = json.loads((HERE / "replay.json").read_text())
    assert deck["id"] == "recurring-source-turn" and deck["rows"] == ["OW-31"]
    cells = [[v["value"] for v in f["values"]] for f in deck["frames"]]
    assert cells[0] == ["2", "25", str(len(chart) - 1)]
    _, nb, ns, hotb, hots, coldb, colds = switched[153]
    assert cells[1] == [f"{hotb} / {hots}", f"{coldb} / {colds}", f"{nb} / {ns}"]
    counts = " / ".join(str(sum(a["returns"])) for a in audit_rows.values())
    redeemed = " / ".join(str(a["redeemed"]["matching"]) for a in audit_rows.values())
    assert cells[2] == [str(len(LAUNCH)), counts, redeemed]
    return audit_rows, switched


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(audit())
