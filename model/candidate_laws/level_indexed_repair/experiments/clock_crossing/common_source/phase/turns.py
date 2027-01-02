"""Recover six withheld counter changes using only settings and a trit at 21."""

from collections import Counter
from itertools import product, pairwise
from pathlib import Path
from runpy import run_path


T = run_path(str(Path(__file__).with_name("transfer.py")))
F = T["F"]
REPORTERS = T["REPORTERS"]


def changes(row):
    return [0] + [a-b for i, a in enumerate(row)
                  for j, b in enumerate(row) if i != j]


class Decoder:
    """One exact register for both directions of every closed interval."""

    def __init__(self, chart):
        assert set(chart[21]) == {8, 36, 38}
        self.meters = [F["Meter"](chart, u) for u in (None, 21, *REPORTERS)]
        self.unknown = [[changes(m.settings[u]) for u in REPORTERS] for m in self.meters]
        self.index = {}
        m, t = self.meters[:2]
        for choice in product(range(7), repeat=6):
            a = self.missing(0, choice)
            b = self.missing(1, choice)
            key = a % m.scale
            group = self.index.setdefault(key, [])
            for x, y, _ in group:
                assert abs(a-x) in (6*m.scale, 12*m.scale)
                assert (a-x)*t.scale == 2*(b-y)*m.scale
            group.append((a, b, choice))
        assert len(self.index) == 95697
        assert sorted((a//m.scale, b//t.scale) for a, b, _ in self.index[0]) == [
            (-6, -3), (0, 0), (6, 3)]

    def missing(self, j, choice):
        return sum(row[k] for row, k in zip(self.unknown[j], choice, strict=True))

    def snapshot(self, panel, turns):
        """Reports exclude all six workers. A turn is three issues since launch."""
        if set(panel) & set(REPORTERS) or turns not in (0, 1, 2):
            raise ValueError("Invalid panel or turn reading")
        residue = 0
        if 21 in panel:
            first, last = panel[21]
            residue = (last-first+1) % 3
        return [m.reading(panel) for m in self.meters], 3*turns + residue

    def read(self, before, after):
        # The endpoints are the same, so the negative change is the price.
        terms = [a-b for a, b in zip(before[0], after[0], strict=True)]
        u, t = self.meters[:2]
        options = self.index[terms[0] % u.scale]
        forecasts = []
        for length, center, choice in options:
            n, left = divmod(terms[1] - center, t.scale)
            if left or (n - after[1] + before[1]) % 9:
                continue
            values = []
            for j, m in enumerate(self.meters):
                x, rem = divmod(terms[j] - self.missing(j, choice), m.scale)
                assert rem == 0
                values.append(x)
            forecasts.append(tuple(values))
        if len(forecasts) != 1:
            raise ValueError("Inconsistent closed interval")
        return forecasts[0], len(options)


def trial(decoder, root, words, roster, reports, counts):
    path = [u for u, _ in F["snapshots"](root, words, roster, ())]
    panel = {}
    paid = 0
    values = {}
    for j, (u, v) in enumerate(pairwise(path), 1):
        if u not in REPORTERS:
            door = roster[u][0].index(v)
            panel[u] = panel.get(u, (door,))[0], door
            paid += int(u == 21)
        if v in F["READERS"]:
            values[j] = decoder.snapshot(panel, (paid//3) % 3)
    for u in F["READERS"]:
        ids = [j for j in values if path[j] == u]
        for marks in reports[u].values():
            assert len(ids) == len(marks)
        for i, (a, b) in enumerate(pairwise(ids)):
            out, fits = decoder.read(values[a], values[b])
            reverse, n = decoder.read(values[b], values[a])
            assert reverse == tuple(-v for v in out) and fits == n
            assert out == (b-a, *(path[a+1:b+1].count(w) for w in (21, *REPORTERS)))
            counts["gaps"] += 1
            counts["ties"] += int(fits > 1)
            counts["three"] += int(fits == 3)
            for w, marks in reports[u].items():
                assert out[2 + REPORTERS.index(w)] == marks[i+1] - marks[i]
                counts["registered"] += 1


def check():
    rotation = F["RACE"] / "rotation"
    archive = F["load"](rotation / "reporters.json.gz",
                        "fca7bac2528abac0a2cac8c47d8d0bce483dfb37506e8625ab8a62245fffe5a5")
    menu = F["load"](rotation / "launches.json.gz",
                     "8a170cc0169558e9b8ac793250f877b07ab849ce2d49ffbf9d254661a43c1534")
    graph = {u: menu[F["A"]][2][str(u)][0] for u in menu[F["A"]][1]}
    assert len(graph) == 161
    d = Decoder(graph)
    six, one = Counter(), Counter()
    for label, shots in archive.items():
        roster = {int(k): v for k, v in menu[label][2].items()}
        assert all(roster[u][0] == row for u, row in graph.items())
        for name, (base, words, marks) in shots.items():
            reports = {}
            for j, u in enumerate(T["C"]["ROLES"]):
                reports[u] = {w: [max(0, a-b) for a in m]
                              for w, b, m in zip(REPORTERS, base, marks[6*j:6*j+6], strict=True)}
            trial(d, int(name.split(",")[-1]), words, roster, reports, six)

    roster, setups = F["load"](rotation / "matched.json.gz",
                               "25e3bbf4d0e3856dc0286f52ac0a65e004cb60f5bf0bc05b84366276253e90ea")
    roster = {int(k): v for k, v in roster.items()}
    assert len(roster) == 125
    d = Decoder({u: row[0] for u, row in roster.items()})
    for key in T["SETUPS"]:
        for name, (words, marks) in setups[key][1].items():
            reports = {int(u): {8: [max(0, a-54) for a in m]} for u, (m, _) in marks.items()}
            trial(d, int(name), words, roster, reports, one)
    return dict(six), dict(one)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
