"""Read recurrent probe phases, exact finite count bounds and held signed exits."""

from argparse import ArgumentParser
from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "read.py"))
LOAD = BASE["load"]
KEY = "1477/0"
HELD = "2026/1"
START = (0, 0, 0, 2)
PROBE = 7
OUTLETS = ((7, 0), (7, 1), (33, 0), (33, 1), (65, 1), (65, 2))
# Registered order and six outlet counts per 18 probe marks.
PLAN = {
    "probe": ((7,), (7, 7, 1, 1, 1, 1)),
    "centre": ((0, 7), (10, 4, 0, 0, 2, 2)),
    "reverse": ((7, 0), (4, 10, 2, 2, 0, 0)),
    "leaf33": ((33, 7), (8, 4, 4, 0, 2, 0)),
    "leaf65": ((65, 7), (8, 4, 0, 2, 4, 0)),
    "batch": ((0, 0, 7, 7), (7, 7, 1, 1, 1, 1)),
    "reverse_batch": ((7, 7, 0, 0), (7, 7, 1, 1, 1, 1)),
}


def counts(stream):
    totals = Counter(stream)
    assert totals.keys() <= set(OUTLETS)
    return tuple(totals[k] for k in OUTLETS)


def route_word(state, word, moves, paths):
    probe, source = [], []
    for u in word:
        terminal = paths[state, u][0][-1]
        (probe if u == PROBE else source).append(terminal)
        state = moves[state][u]
    return state, probe, source


def orbits(states, word, moves, paths):
    pending = set(states)
    profiles = {}
    while pending:
        state = min(pending)
        phases, probe, source = [], [], []
        while state in pending:
            phases.append(state)
            pending.remove(state)
            state, pp, ss = route_word(state, word, moves, paths)
            probe.extend(pp)
            source.extend(ss)
        assert state == phases[0]
        assert 18 % len(probe) == 0
        scale = 18 // len(probe)
        profiles[phases[0]] = (phases, counts(probe * scale), counts(source * scale))
    return profiles


def displaced(a, b):
    assert sum(a) == sum(b)
    return sum(max(0, x - y) for x, y in zip(a, b, strict=True))


def measured_permutations(panel, data):
    moves, paths = BASE["transitions"](panel, data)
    recurrent, _ = BASE["partition"](panel, moves)
    assert all({moves[s][u] for s in recurrent} == recurrent for u in panel["sites"])
    # Adjacent swaps preserve full directed-door counts, hence every outlet
    # subtotal. By induction this holds for any reordering of a funding word.
    for s in recurrent:
        for a, b in product(panel["sites"], repeat=2):
            t, v = moves[s][a], moves[s][b]
            assert moves[t][b] == moves[v][a]
            lhs = paths[s, a][0] + paths[t, b][0]
            rhs = paths[s, b][0] + paths[v, a][0]
            assert Counter(lhs) == Counter(rhs)
    return recurrent, moves, paths


def spent(states, moves, paths):
    assert all(route_word(s, (0,) * 6, moves, paths)[0] == s for s in states)
    assert all(route_word(s, (7,) * 18, moves, paths)[0] == s for s in states)
    maxima = []
    for q in range(1, 7):
        high = 0
        for s in states:
            before, _, early = route_word(s, (0,) * q, moves, paths)
            for n in range(19):
                finish, triggered, _ = route_word(before, (7,) * n, moves, paths)
                unspent, blank, _ = route_word(s, (7,) * n, moves, paths)
                after, _, late = route_word(unspent, (0,) * q, moves, paths)
                assert after == finish and Counter(early + triggered) == Counter(
                    blank + late
                )
                moved = displaced(counts(triggered), counts(blank))
                high = max(high, moved)
                assert moved <= q and (n % 18 != 0 or moved == 0)
        maxima.append(high)
    assert maxima == [1, 2, 3, 2, 1, 0]
    return maxima


def stations(panel, data, show):
    states, moves, paths = measured_permutations(panel, data)
    periods = {}
    for name, (word, _) in PLAN.items():
        table = orbits(states, word, moves, paths)
        period = 18 if name == "probe" else 9
        assert len(table) * period == len(states) == 54
        by_phase = {}
        for opening, (phases, probes, source) in sorted(table.items()):
            assert len(phases) == period
            if show:
                print(
                    name,
                    "".join(map(str, opening)),
                    len(phases),
                    "probe",
                    probes,
                    "source",
                    source,
                )
                for s in phases:
                    _, marks, _ = route_word(s, word, moves, paths)
                    print("  phase", "".join(map(str, s)), "next probe outlets", marks)
            for s in phases:
                by_phase[s] = probes, source
        periods[name] = by_phase
        for j, blank in enumerate(PLAN["probe"][1]):
            assert sum(by_phase[s][0][j] for s in states) == 54 * blank
        # At a known position in the repeated word, the preceding grants
        # permute the full enrollment. Check each individual probe slot.
        images = set(states)
        for u in word:
            if u == PROBE:
                assert counts(paths[s, u][0][-1] for s in images) == tuple(
                    3 * n for n in PLAN["probe"][1]
                )
            images = {moves[s][u] for s in images}
            assert images == states
    for name, (_, predicted) in PLAN.items():
        assert periods[name][START][0] == predicted
    for s in states:
        assert (
            periods["batch"][s][0] == periods["reverse_batch"][s][0] == PLAN["probe"][1]
        )
        for order in ("reverse", "batch", "reverse_batch"):
            for index in range(len(OUTLETS)):
                assert sum(column[index] for column in periods[order][s]) == sum(
                    column[index] for column in periods["centre"][s]
                )
    for name in ("probe", "reverse", "leaf33", "leaf65", "batch"):
        delta = Counter(
            displaced(periods["centre"][s][0], periods[name][s][0]) for s in states
        )
        print(
            "Probe-count distance per 18, centre vs", name, dict(sorted(delta.items()))
        )
    maximum = spent(states, moves, paths)
    print("Sharp spent-source count displacements for q=1,...,6:", maximum)
    return moves, paths


def verify(panel, data, transitions, paths):
    native = BASE["NATIVE_RECORDS"]
    sites = panel["sites"]
    zero = dict.fromkeys(sites, 0)
    start = native["State"](
        dict(zip(sites, START, strict=True)), dict.fromkeys(sites, 1), zero, zero
    )
    assert set(PLAN) == set(data)
    for name, (word, expected) in PLAN.items():
        forecast = START
        state = start
        trials = data[name]
        steps = trials["steps"]
        actual_funding = []
        probe, source = [], []
        admissions = word * (36 // word.count(7))
        half = len(admissions) // 2
        for index, (payer, step) in enumerate(zip(admissions, steps, strict=True), 1):
            actual_funding.append([payer, state.credit[payer] + state.debit[payer], 1])
            assert (step["payer"], step["loss"], step["units"]) == (payer, 1, 1)
            state, route = native["discharge"](panel, state, step)
            assert route == paths[forecast, payer][0]
            forecast = transitions[forecast][payer]
            assert tuple(state.hand[h] for h in sites) == forecast
            assert state.stock == start.stock
            terminal = route[-1]
            assert panel["doors"][str(terminal[0])][terminal[1]] == panel["sink"]
            (probe if payer == PROBE else source).append(terminal)
            if index % half == 0:
                assert forecast == START and counts(probe) == expected
                print(
                    name,
                    "window",
                    index // half,
                    "probe",
                    counts(probe),
                    "source",
                    counts(source),
                )
                probe.clear()
                source.clear()
        assert trials["funding"] == sorted(actual_funding)
        for payer, shot in zip(sites, trials["final_probes"], strict=True):
            end, route = native["discharge"](panel, state, shot)
            assert end.stock == state.stock and route == paths[START, payer][0]
            assert BASE["door"](shot, payer) == START[sites.index(payer)]
    print(
        sum(len(a["steps"]) for a in data.values()),
        "successive grants checked, plus 28 forked end surveys.",
    )


def main(show):
    panels = LOAD(HERE.parents[3] / "books.json.gz")
    training = LOAD(HERE.parent / "books.json.gz")
    moves, paths = stations(panels[KEY], training[KEY], show)
    verify(panels[HELD], LOAD(HERE / "books.json.gz"), moves, paths)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "--orbits",
        action="store_true",
        help="Print every orbit, phase, next probe exit and orbit count.",
    )
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    main(args.orbits)
