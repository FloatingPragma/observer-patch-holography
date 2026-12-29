"""Compare paid task probes and an independent conserved inventory at each capture."""

from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PAIR = runpy.run_path(str(HERE.parents[5] / "joint/pair_line/read.py"))
ORDER = runpy.run_path(str(HERE.parent / "read.py"))
signed, changes, read_books = (PAIR[k] for k in ("signed", "changes", "read_books"))


def load(path):
    with gzip.open(path) as f:
        return json.load(f)


class Comparison:
    def __init__(self, group, data):
        self.sites = data["sites"]
        self.reporters = data["reporters"]
        self.roster = group["roster"]
        self.weights, self.offsets = PAIR["meter"](
            self.roster, data["support"], self.reporters
        )
        self.stock, self.baseline = self.read(group["cold"])
        self.inventory = Counter()
        self.local = defaultdict(list)
        self.traffic = Counter()
        self.credits = Counter()

    def read(self, panel):
        return PAIR["readings"](
            panel, self.roster, self.reporters, self.weights, self.offsets
        )

    def grant(self, u, n=1):
        self.stock[u] += n
        self.inventory[u] += n * self.weights.get(u, 0)

    def payment(self, words):
        local, paid = read_books(words, self.roster)
        for u, events in local.items():
            self.local[u].extend(events)
        for (u, v, bit), n in paid.items():
            assert bit == 0 and u in self.sites and v in self.sites
            self.stock[u] -= n
            self.stock[v] += n
            flux = n * self.weights.get(v, 0)
            self.inventory[u] -= flux
            self.inventory[v] += flux
            self.traffic[u, v] += n
            self.credits[v] += n
        return paid

    def verify(self, panel):
        stock, inventory = self.read(panel)
        assert set(stock) == set(self.sites) and stock == self.stock
        measured = changes(inventory, self.baseline)
        assert measured == {
            u: signed(n) for u, n in self.inventory.items() if signed(n)
        }
        return measured

    def match_prices(self, panel, parent_panel, parent_roster):
        prior = ORDER["PRICES"](parent_panel, parent_roster, self.traffic, self.credits)
        for u, (holding, first) in prior.items():
            words = panel["prices"][str(u)]["words"]
            local, _ = read_books(words, self.roster)
            door = self.roster[str(u)][0].index(local[u][0][1])
            assert (self.stock[u], door) == (holding, first)


def ordinary(group, d, parent):
    ring, rim = d["ring"], d["rim"]
    A, B = ring[3:5]
    for order, stages in group["cases"].items():
        probe = Comparison(group, d)
        assert probe.stock == Counter(ring)
        assert [signed(probe.weights.get(u, 0)) for u in (A, B, *rim[1:5])] == [
            1,
            0,
            0,
            0,
            0,
            0,
        ]
        old = parent["cases"][order]
        probe.match_prices(group["cold"], old[0]["cold"], parent["roster"])
        for i, (letter, cuts, reference) in enumerate(
            zip(order, stages, old, strict=True)
        ):
            u = A if letter == "A" else B
            assert reference["grants"] == [u, u]
            probe.grant(u, 2)
            for cut, former in zip(cuts, reference["cuts"], strict=True):
                assert cut["words"] == former["entries"]
                probe.payment(cut["words"])
                measured = probe.verify(cut["panel"])
                probe.match_prices(cut["panel"], former["panel"], parent["roster"])
            assert signed(sum(measured.values())) == (
                -1 if "A" in order[: i + 1] else 0
            )
            if i == 0 and letter == "A":
                assert measured == {A: -1}
            if i == 0 and letter == "B":
                assert measured == {
                    ring[j]: n for j, n in [(5, -1), (0, 1), (4, 1), (1, -1)]
                }
        assert measured == dict(zip(ring, (1, 1, 1, -1, 1, -1), strict=True))
        assert all(probe.stock[u] == 1 for u in rim[1:5])


def fed_cases(group, d, parent):
    ring, rim = d["ring"], d["rim"]
    A, B = ring[3:5]
    reporter = 32674309
    local_sites = (A, rim[2], rim[3])
    routes = {int(k): route for k, route in d["leads"].items()}
    native = {32674328: 0, 32674332: 1, 33360898: -1}
    signatures = []
    for key, arm in group["cases"].items():
        label, enable = key.split("/")
        donor = None if label == "None" else int(label)
        enable = int(enable)
        probe = Comparison(group, d)
        assert probe.stock == Counter(
            set(ring).union(*(r[:-1] for r in routes.values()))
        )
        route = [] if donor is None else routes[donor]
        if route:
            assert route[0] == donor and route[-2:] == [B, A]
            assert signed(probe.weights.get(donor, 0)) == native[donor]
            probe.grant(donor)
        for (u, v), (status, words) in zip(
            zip(route, route[1:]), arm["feed"], strict=True
        ):
            assert status == 0 and probe.payment(words) == {(u, v, 0): 1}
        feeding = probe.verify(arm["fed"])
        assert signed(sum(feeding.values())) == native.get(donor, 0)
        assert probe.credits[A] == int(bool(route))
        probe.grant(A, enable)
        for cut in arm["cuts"]:
            probe.payment(cut["words"])
            probe.verify(cut["panel"])
        end = probe.verify(arm["end"])
        total = signed(native.get(donor, 0) + enable)
        assert signed(sum(end.values())) == total
        assert all(i not in end for i in (rim[2], rim[3]))
        products = [u for u in rim if probe.stock[u] > probe.read(arm["fed"])[0][u]]
        n = int(bool(route)) + enable
        assert products == ([], [rim[3]], [rim[2], rim[3]])[n]
        if n == 2:
            assert [c["words"] for c in arm["cuts"]] == [
                c["entries"] for c in parent["cases"]["A"][0]["cuts"]
            ]
            assert {u: v for u, v in end.items() if u != donor} == {B: -1, A: -1}
            assert end.get(donor, 0) == native[donor]
            signatures.append(
                (
                    [probe.local[u] for u in local_sites],
                    [
                        [panel["prices"][str(u)] for u in local_sites]
                        for panel in [
                            group["cold"],
                            arm["fed"],
                            *(c["panel"] for c in arm["cuts"]),
                            arm["end"],
                        ]
                    ],
                )
            )
        # The reporter actually receives its closing mark in every arm.
        before = list(probe.local[reporter])
        assert before == (
            []
            if donor not in (32674332, 33360898)
            else [("in", donor, 0), ("out", rim[4], 0)]
        )
        for i, (status, words) in enumerate(arm["close"]):
            assert status == 0
            read, _ = read_books(words, probe.roster)
            if reporter in read:
                assert i + 1 == len(arm["close"])
                assert read[reporter] == [("in", rim[4], 0)]
        assert str(reporter) in arm["close"][-1][1]
    assert len(signatures) == 3 and signatures[0] == signatures[1] == signatures[2]


def main():
    d = load(HERE / "books.json.gz")
    old = load(HERE.parent / "books.json.gz")
    assert len(d["support"]) == 36 and len(set(d["reporters"])) == 85
    assert {(g["priority"], g["routed"]) for g in d["groups"]} == {
        (p, r) for p in (0, 1) for r in (False, True)
    }
    for group in d["groups"]:
        parent = old["groups"][1 - group["priority"]]
        check = fed_cases if group["routed"] else ordinary
        check(group, d, parent)
    print(
        "Both original pair orders match every paid cut and all 12 original price readings."
    )
    print(
        "Three conserved increments (+1, -1, 0) give identical two-product books at A and both catchers."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
