"""Verify each beam from two-ended payments and solve the five measured balance equations."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import gcd
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
CUT = HERE.parents[1] / "cut_variance"
AMP = CUT / "source_telemetry/held_work/source_amplitude"
sys.path.insert(0, str(AMP))
from disjoint_cuts import book, incidence, load  # noqa: E402
from cut_variance.source_telemetry.held_work.verify import after_source  # noqa: E402

CHAIN = (30, 15, 4, 1, 2)
GATES = (6, 9, 11, 13, 28, 47, 51)
N = 144


def model(sites):
    owner = {}
    for i, h in enumerate(CHAIN):
        peers = sites[h]["near"]
        assert set(peers) & set(CHAIN) == set(CHAIN[max(0, i - 1) : i]) | set(
            CHAIN[i + 1 : i + 2]
        )
        for g in peers:
            if g not in CHAIN:
                assert g not in owner
                owner[g] = h
    assert set(owner) == set(GATES)
    determinants = [1, 3]
    for _ in range(2, len(CHAIN) + 1):
        determinants.append(3 * determinants[-1] - determinants[-2])
    assert determinants[-1] == N

    def visits(h, k):
        i, j = sorted([CHAIN.index(h), CHAIN.index(k)])
        return determinants[i] * determinants[len(CHAIN) - j - 1]

    for start in CHAIN:
        assert all(
            3 * visits(start, h)
            - sum(visits(start, v) for v in sites[h]["near"] if v in CHAIN)
            == N * (h == start)
            for h in CHAIN
        )
    columns = {g: {v: visits(owner[g], owner[v]) for v in GATES} for g in GATES}
    bounds = {}
    for g in GATES:

        def potential(v):
            return Fraction(visits(v, owner[g]), N) if v in CHAIN else Fraction(v == g)

        bounds[g] = sum(
            max(abs(potential(v) - potential(h)) for v in sites[h]["near"])
            for h in CHAIN
        )
        assert all(
            sum(potential(v) for v in sites[h]["near"]) == 3 * potential(h)
            for h in CHAIN
        )
    return owner, columns, bounds


def follow_columns(initial, raw, callers, shut):
    records, _, _, sent, hit, _, _ = incidence(initial, book(raw))
    assert sent.keys() == hit.keys()
    result, used, inlets = {}, set(), set()
    for caller in callers:
        inlet = sorted(
            t for t, i in sent.items() if t[0] == caller and records[hit[t]][0] in CHAIN
        )
        assert len(inlet) == N and sum(t[0] == caller for t in sent) == 3 * N
        inlets.update(inlet)
        paths, at = [], []
        for first in inlet:
            t = first
            sites = [caller]
            while True:
                assert t not in used
                used.add(t)
                i = hit[t]
                h = records[i][0]
                sites.append(h)
                if h not in CHAIN or (shut and h == 4):
                    break
                nxt = records[i + 1]
                assert nxt[0] == h and nxt[1] == records[i][1] + 1 and nxt[3] < 3
                t = nxt[4]
                assert sent[t] == i + 1
            paths.append(tuple(sites))
            at.append((first, records[sent[first]][:3], t, records[hit[t]][:3]))
        result[caller] = (paths, at)
    assert used == inlets | {t for t in sent if t[0] in CHAIN}
    return result


def one_column(initial, raw, caller, shut):
    return follow_columns(initial, raw, (caller,), shut)[caller]


def audit():
    native = load(HERE / "books.json.gz")
    results = {}
    for seed in (1501, 1502):
        prefix = load(
            CUT / "nested_sources/books-202-1501.json.gz"
            if seed == 1501
            else AMP / "parity_report/recovery/held/books.json.gz"
        )
        cold = {int(k): v for k, v in prefix["sites"].items()}
        owner, columns, bounds = model(cold)
        placements = {}
        for m in range(16):
            state = after_source(
                cold, book(prefix["modes"]["location"]["runs"][str(m)]["words"])
            )
            windows = native[f"{seed}/{m}"]
            expected = {f"open/{g}" for g in GATES}
            if m == 0:
                expected |= {"shut/9", "shut/47"}
            assert set(windows) == expected
            data = {}
            for label, raw in windows.items():
                mode, gs = label.split("/")
                g = int(gs)
                paths, at = one_column(state, raw, g, mode == "shut")
                data[label] = (paths, at)
                if mode == "shut":
                    assert all(x[-1] != (47 if g == 9 else 9) for x in paths)
                    assert any(x[-1] == 4 for x in paths)
                    continue
                assert Counter(row[-1] for row in paths) == columns[g]
                paid = book(raw)
                assert all(
                    len({sum((w & 7) == j for w in paid.get(h, b"")) for j in range(3)})
                    == 1
                    for h in CHAIN
                )
                outgoing = Counter()
                internalIssues = Counter()
                resets = []
                for n, path in enumerate(paths, 1):
                    internalIssues.update(path[1:-1])
                    if all(internalIssues[h] % 3 == 0 for h in CHAIN):
                        resets.append(n)
                    outgoing[path[-1]] += 1
                    assert all(
                        abs(outgoing[v] - Fraction(n * columns[g][v], N)) <= bounds[v]
                        for v in GATES
                    )
                least = N // gcd(N, *columns[g].values())
                assert resets == list(range(least, N + 1, least))
            placements[m] = data
        results[str(seed)] = summary(placements, columns, bounds)
    return results


def stamp(record, shot):
    first, start, last, end = record
    return dict(
        shot=shot + 1, inputTicket=first, issue=start, outputTicket=last, receipt=end
    )


def summary(placements, columns, bounds):
    base = placements[0]
    through = {}
    for g, h in ((47, 9), (9, 47)):
        key = f"open/{g}"
        rows, at = base[key]
        (i,) = [i for i, r in enumerate(rows) if r[-1] == h]
        visited = Counter(r[-1] for r in base[f"shut/{g}"][0])
        through[f"{g}-{h}"] = {
            **stamp(at[i], i),
            "path": rows[i],
            "shutterCatchesAt4": visited[4],
        }

    # Both directions were independently emitted on identical source clearings.
    # A reciprocal scalar transmission matrix need not identify individual paths.
    reversals = {}
    single_placements = {}
    for m, data in placements.items():
        missing = {}
        for g, h in combinations(GATES, 2):
            forward = Counter(r for r in data[f"open/{g}"][0] if r[-1] == h)
            observed = Counter(r[::-1] for r in data[f"open/{h}"][0] if r[-1] == g)
            difference = forward - observed
            if difference:
                route = min(difference)
                missing[g, h] = dict(
                    path=route, forward=forward[route], reverse=observed[route]
                )
        reversals[m] = missing
        single_placements[m] = {
            g: Counter(paths) for g in GATES for paths, _ in [data[f"open/{g}"]]
        }
    # Transfer one shape chosen on the training opening. The endpoint totals
    # and the normalized straight-path fraction give independent checks.
    direct = (6, 1, 2, 9)
    opposite = (9, 2, 1, 6)
    for m in placements:
        assert (
            single_placements[m][6][direct] == 21
            and single_placements[m][9][opposite] == 13
        )
        assert sum(n for r, n in single_placements[m][9].items() if r[-1] == 6) == 21
        assert sum(n for r, n in single_placements[m][6].items() if r[-1] == 9) == 21
    met = Counter({r: n for r, n in single_placements[0][9].items() if r[-1] == 6})
    assert met == {opposite: 13, (9, 2, 1, 4, 1, 6): 5, (9, 2, 1, 4, 15, 4, 1, 6): 3}
    for m in placements:
        assert all(single_placements[m][9][r] == n for r, n in met.items())
    # Every complete route histogram is checked for the independently named
    # source comparison 0 versus 3. Other individual placements can differ.
    assert single_placements[0] == single_placements[3]
    candidates = []
    for g in GATES:
        arms = [single_placements[m][g] for m in range(16)]
        for r in set().union(*(a.keys() for a in arms)):
            counts = [a[r] for a in arms]
            candidates.append((min(counts) - max(counts), r))
    spread, route = min(candidates)
    result = dict(
        fluxMatrix=[[columns[g][h] for h in GATES] for g in GATES],
        gates=GATES,
        prefixBounds={g: str(v) for g, v in bounds.items()},
        oppositeEnd=through,
        nonreciprocalAperturePairsPerMask=[len(reversals[m]) for m in range(16)],
        equalFullItinerariesOn0And3=True,
        shortRouteReverseExamples=[
            dict(route=r, count=n) for r, n in sorted(met.items())
        ],
        minimumRestoringShots={g: N // gcd(N, *columns[g].values()) for g in GATES},
        strongestSpread=dict(route=route, amplitude=-spread),
        distinctRouteMultisets={
            g: len({tuple(sorted(single_placements[m][g].items())) for m in placements})
            for g in GATES
        },
        firstPulse={
            g: [placements[m][f"open/{g}"][0][0][-1] for m in placements] for g in GATES
        },
    )
    if reversals[0]:
        pair = min(reversals[0])
        result["asymmetricRouteControl"] = dict(pair=pair, **reversals[0][pair])
    return result, single_placements


def compare():
    audited = audit()
    result = {key: row[0] for key, row in audited.items()}
    route = result["1501"]["strongestSpread"]["route"]
    for key, (_, rows) in audited.items():
        result[key]["transferredFullRoute"] = {
            "route": route,
            "counts": [rows[m][route[0]][route] for m in range(16)],
        }
    return result


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    encoded = json.dumps(compare(), sort_keys=True, indent=2) + "\n"
    path = HERE / "readings.json"
    if args.record:
        path.write_text(encoded)
    assert encoded == path.read_text()
    print("32 source clearings and every shot in 228 beam and shutter trials checked.")
