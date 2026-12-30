"""Recover the two optical answers from paid words and certify their distinguishability."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
GRID = run_path(str(HERE.parent / "incident_burst/levels.py"))
LATE = (
    GRID["REST"]["OPT"].parents[1]
    / "polarization/flight_analyser/complementary/passive/late_axes"
)
VOTE = run_path(str(LATE / "read.py"))
SOURCES, PAIRS = VOTE["MASKS"], VOTE["PAIRS"]
PALETTES = VOTE["PALETTES"]
X = 32676889


def load(p):
    return json.loads(gzip.decompress(p.read_bytes()))


def path_and_doors(sense):
    opt = GRID["REST"]["OPT"]
    archive = load(opt / "paired_star.json.gz")["trials"][f"{sense}/flight"]
    final = load(opt / "opened_x.json.gz")["flights"][f"{sense}/flight/{X}"]
    words = bytes.fromhex(archive["prefixes"]["at_D"]) + bytes(final["pay"][2:])
    path = [1940]
    for send, inc in zip(words[::2], words[1::2], strict=True):
        u = path[-1]
        v = GRID["peers"](u)[send]
        assert GRID["inbound"](v)[inc - 3] == u
        path.append(v)
    assert path[-1] == X and len(path) - 1 == 5168 - sense
    return path


def scatter(chart, records):
    sent, got = defaultdict(list), defaultdict(list)
    for key, raw in records.items():
        u = int(key)
        for w in bytes.fromhex(raw):
            ink, code = divmod(w, 8)
            if code < 3:
                sent[u, chart[key][0][code]].append(ink)
            else:
                assert code < 6
                got[chart[key][1][code - 3], u].append(ink)
    assert dict(sent) == dict(got)
    return dict(sent)


def projection(stages):
    return [
        {u: bytes(b % 8 for b in bytes.fromhex(raw)).hex() for u, raw in ws.items()}
        for ws in stages
    ]


def prove(path, sense, s, run, reference):
    trigger, first, plates = run["trigger"], run["first"], run["gates"]
    tail = path[path.index(trigger) :]
    target = [bs[0][-1] for bs in plates]
    assert list(map(path.index, target)) == sorted(map(path.index, target))
    assert first == path[path.index(target[1]) + 1] and path.index(first) < path.index(
        target[2]
    )
    setup = {
        u for paths in [run["src"], *plates] for branch in paths for u in branch[:-1]
    }
    assert len(setup) == 35 and not setup.intersection(path)
    chart = run["chart"]
    for name, (doors, incoming) in chart.items():
        u = int(name)
        expected = [
            v if not GRID["G"]["drains"](202, v) else None for v in GRID["peers"](u)
        ]
        assert list(doors) == expected
        assert [v for v in incoming if v is not None] == GRID["inbound"](u)
    # Price comparisons replay the actual earlier inlet and every restoration
    # port. Only the carried marks may differ.
    blank = reference[f"{sense}/flight"]["rows"]
    for key, stages in run["controls"].items():
        ap, xp, held = map(int, key.split("/"))
        for ws in stages:
            scatter(chart, ws)
        expect = blank["A" if held else "optical"][f"{ap}/{xp}"]
        assert projection(stages[: len(expect)]) == expect
        assert ("32674305" in stages[4]) == (held and xp == 2)
    assert all(
        run["meter_start"][u] == value
        for u, value in reference[f"{sense}/flight"]["first"].items()
    )
    dark = scatter(chart, run["dark"])
    assert len(dark) == 12 and not any(u in tail for u, _ in dark)
    assert not any(v == X for _, v in dark)
    results = {}
    for key, row in run["rows"].items():
        p, q = map(int, key.split("/"))
        incoming = scatter(chart, row["books"])
        expected = defaultdict(list)
        colours = [
            v
            for pair in (p, q)
            for v in ([b for b in (1, 2, 4, 8) if pair & b] if pair else [0, 0])
        ]
        for j, (branches, ink) in enumerate(zip(plates, colours, strict=True)):
            route = branches[PALETTES[j % 2].index(ink)]
            for u, v in zip(route, route[1:]):
                expected[u, v].append(ink)
        marks = s
        for u, v in zip(tail, tail[1:]):
            if u in target:
                marks |= colours[target.index(u)]
            expected[u, v].append(marks)
        assert incoming == dict(expected)

        def read_at(u):
            receipts = [w for w in bytes.fromhex(row["books"][str(u)]) if w % 8 >= 3]
            assert len(receipts) == 1
            return VOTE["local_answer"](receipts[0])

        r, t = read_at(first), read_at(X)
        results[p, q] = (r, t)
        if "work" in row:
            stages = row["work"]
            assert projection(stages) == blank["optical"]["1/1"]
            for ws in stages:
                scatter(chart, ws)
    assert len(results) == 49
    return results


def main():
    records = load(HERE / "books.json.gz")
    old = load(HERE.parent / "books.json.gz")
    assert set(records) == {f"{sense}/{s}" for sense in (-1, 1) for s in SOURCES}
    charge = run_path(str(HERE / "charge.py"))["check"]
    extra = set()
    for row in records.values():
        assert charge(row["meter_start"]) == -3
        for branches in [row["src"], *row["gates"]]:
            for branch in branches:
                extra.update(branch)
    roster = {u: GRID["peers"](u) for u in extra}
    for level in range(12, 203):
        assert not GRID["G"]["compare"](roster, level, GRID["image"])
    print(
        f"{len(roster)} source, selector and attachment charts transfer on every matched level 12–202."
    )
    previous = None
    for sense in (-1, 1):
        path = path_and_doors(sense)
        panels = {
            s: prove(path, sense, s, records[f"{sense}/{s}"], old) for s in SOURCES
        }
        if previous:
            assert previous == panels
        previous = panels
    # Commissioning only one analyzer gives the earlier raw transfer table
    # on both actual long flights, including every undetected vote.
    for s, tab in panels.items():
        for p in PAIRS:
            value = VOTE["local_answer"]((s | p) << 3)
            assert tab[p, 0][0] == tab[0, p][1] == value
    for pole in PAIRS:
        pool = [s for s in SOURCES if VOTE["majority"](s, pole)]
        assert len(pool) == 4
        for axis in PAIRS[::2]:
            signed = Counter(
                (1 if setting == axis else -1) * panels[s][0, setting][1]
                for setting in (axis, 15 ^ axis)
                for s in pool
            )
            assert signed[0] == 4 and signed[1] - signed[-1] == (
                4 if pole == axis else -4 if pole == (15 ^ axis) else 0
            )
    # This test uses the first relay's three-valued result without conditioning
    # on any individual source or terminal ink. The second setting is independent.
    signatures = defaultdict(set)
    full = defaultdict(set)
    for first in PAIRS:
        for s, tab in panels.items():
            vote = tab[first, 0][0]
            response = tuple(tab[first, q][1] for q in PAIRS)
            signatures[first if vote == 1 else 15 if vote == -1 else None].add(response)
            full[s | first].add(response)
            for q in PAIRS[::2]:
                assert all(tab[first, setting][0] == vote for setting in (q, 15 ^ q))
                rate = Fraction(
                    sum(tab[first, setting][1] != 0 for setting in (q, 15 ^ q)), 2
                )
                assert rate == (
                    1
                    if vote == -1
                    else int(first in (q, 15 ^ q))
                    if vote == 1
                    else Fraction(1, 2)
                )
    # Preselect named source and first setting for each of the seven classes.
    # Their first outcomes are certain for every second choice. No selection
    # on a rare upstream success is needed for the dimension witness.
    for first in PAIRS:
        source = first & -first
        assert all(panels[source][first, q][0] == 1 for q in PAIRS)
        assert tuple(panels[source][first, q][1] for q in PAIRS) in signatures[first]
    assert all(panels[14][3, q][0] == -1 for q in PAIRS)
    assert tuple(panels[14][3, q][1] for q in PAIRS) in signatures[15]
    assert [panels[s][p, 3][1] for s, p in ((1, 3), (4, 12), (1, 5))] == [1, -1, 0]
    signatures.pop(None)
    assert len(signatures) == 7 and all(len(x) == 1 for x in signatures.values())
    assert len(full) == 11 and all(len(x) == 1 for x in full.values())
    for table in (signatures, full):
        for a, b in combinations(table, 2):
            assert next(iter(table[a])) != next(iter(table[b]))
    for s, tab in panels.items():
        full[s].add(tuple(tab[0, q][1] for q in PAIRS))
    assert (
        len(full) == 15
        and len({next(iter(x)) for x in full.values() if len(x) == 1}) == 15
    )
    print(
        "Both analyzers on both flights pass their six-pole single-stage calibrations."
    )
    print(
        "After a first raw plus: aligned resolution 1, crossed resolution 0. After a raw minus: 1 on every axis."
    )
    print(
        "Seven perfectly distinguishable conditional preparations; eleven with enrollment labels, fifteen with the blank first stage."
    )


if __name__ == "__main__":
    assert __debug__
    main()
