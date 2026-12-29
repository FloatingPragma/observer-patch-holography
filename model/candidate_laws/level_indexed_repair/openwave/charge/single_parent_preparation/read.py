"""Read paid single and joint histories, then verify each auxiliary purchase."""

from collections import Counter
import gzip
from itertools import combinations
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
OLD = (
    HERE.parents[2]
    / "experiments/particle_identification/joint/exit_charge/return_clock/two_products/crossover"
)


def load(path):
    with gzip.open(path, "rt") as stream:
        return json.load(stream)


def decode(words):
    return {int(u): bytes.fromhex(t) for u, t in words.items()}


def follow(words, roster, source, hands):
    """Consume each side of each receipt, including the recorded local order."""
    positions = Counter()
    path = [source]
    while positions[path[-1]] < len(words[path[-1]]):
        u = path[-1]
        k = words[u][positions[u]]
        positions[u] += 1
        assert k == hands[u] and 0 <= k < 3
        hands[u] = (k + 1) % 3
        v = roster[u][0][k]
        side = words[v][positions[v]]
        positions[v] += 1
        assert 3 <= side < 6 and roster[v][1][side - 3] == u
        path.append(v)
    assert all(positions[u] == len(tape) for u, tape in words.items())
    return path


def check_job(job, price, target, roster):
    n, entries = job
    words = decode(entries)
    assert n == price and len(words) == 2
    # The catcher has one cold ready door, never pays during science, and
    # each price is separately acquired from the unsullied cut.
    payee = roster[target][0][0]
    assert follow(words, roster, target, {target: 0}) == [target, payee]


def check():
    primary = load(OLD / "books.json.gz")
    solos = load(HERE / "books.json.gz")
    probes = load(HERE / "setup.json.gz")
    joint_match = runpy.run_path(str(OLD / "read.py"))["match"]
    ring, rim = primary["ring"], primary["rim"]
    source = ring[2]
    answer = None
    for priority, group in enumerate(primary["groups"]):
        roster = {int(u): v for u, v in group["roster"].items()}
        counts = Counter()
        single_stops, pairs = {}, {}
        for opening, cuts in group["survey"].items():
            outcomes = joint_match(opening, cuts, ring + rim, group["roster"])[-1]
            joint = {
                u: b"".join(bytes.fromhex(c.get(str(u), "")) for c in cuts)
                for u in ring + rim
            }
            stops = {u for u in rim if joint[u]}
            assert len(stops) == 2 and all(set(p) == stops for p in outcomes)
            pairs[opening] = stops
            terminal, outside, same = [], [], []
            for branch, first, door in (
                ("A", ring[1], 2),
                ("B", ring[3], 0),
                ("C", rim[2], 1),
            ):
                hands = dict(zip(ring, map(int, opening), strict=True))
                hands[source] = door
                words = decode(solos[priority]["rows"][opening][branch])
                path = follow(words, roster, source, hands)
                assert path[1] == first and path[-1] in rim
                if branch == "C":
                    assert path == [source, rim[2]]
                region = set(path) - {source}
                terminal.append(path[-1])
                outside.append(region)
                same.append(all(words.get(u, b"") == joint[u] for u in region))
            single_stops[opening] = set(terminal)
            assert set(terminal[:2]) <= stops
            counts["first_two"] += int(set(terminal[:2]) == stops)
            counts["all_three"] += int(stops <= set(terminal))
            used = {u for u, t in joint.items() if u != source and t}
            factored = any(
                outside[i].isdisjoint(outside[j])
                and used == outside[i] | outside[j]
                and same[i]
                and same[j]
                and {terminal[i], terminal[j]} == stops
                for i, j in combinations(range(3), 2)
            )
            counts["disjoint_books"] += int(factored)

        missing = {}
        for opening, stops in pairs.items():
            for target in stops:
                cost = min(
                    sum(a != b for a, b in zip(opening, k, strict=True))
                    for k, reachable in single_stops.items()
                    if target in reachable
                )
                counts[f"retune_{cost}"] += 1
            absent = stops - single_stops[opening]
            if absent:
                [missing[opening]] = absent

        sample = "222012"
        target = missing[sample]
        assert target == 33360903
        for branch, job in solos[priority]["prices"].items():
            check_job(job, 1 if branch == "AB" else 2, target, roster)

        selected = probes[priority]
        assert set(missing) == {
            k.split("/")[0] for k in selected if k.endswith("/settled")
        }
        parked_example = None
        for label, row in selected.items():
            opening, mode = label.split("/")
            target = missing[opening]
            hands = dict(zip(ring, map(int, opening), strict=True))
            hands[source] = row["door"]
            donor = row["donor"]
            assert donor in ring and donor != source
            aux = follow(decode(row["prepare"]), roster, donor, hands)
            science = follow(decode(row["release"]), roster, source, hands)
            assert (
                science[-1] == target and target not in aux and aux[-1] not in science
            )
            check_job(row["prices"][0], 2, target, roster)
            check_job(row["prices"][1], 1, target, roster)
            if mode == "settled":
                assert aux[-1] in pairs[opening] - {target}
                counts["settled"] += 1
                counts["settled_original_source_hand"] += int(row["door"] == 2)
            else:
                assert mode == "parked" and len(aux) == 2 and aux[-1] in ring
                assert set(aux).isdisjoint(pairs[opening])
                counts["parked"] += 1
                if opening == sample:
                    parked_example = [aux, science]
        counts["openings"] = len(pairs)
        expect = dict(
            openings=243,
            first_two=117,
            all_three=198,
            disjoint_books=194,
            retune_0=441,
            retune_1=45,
            settled=45,
            settled_original_source_hand=4,
            parked=4,
        )
        assert dict(counts) == expect
        assert parked_example == [[33360896, 32674305], [33363969, 33360896, 33360903]]
        result = dict(counts=expect, parked=parked_example)
        if answer is not None:
            assert answer == result
        answer = result
    return answer


if __name__ == "__main__":
    assert __debug__
    print(json.dumps(check(), indent=2))
