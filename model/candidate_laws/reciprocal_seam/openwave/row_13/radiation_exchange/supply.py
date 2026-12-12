"""Exact positive split score bounds with radiation and a finite external supply."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction as F
from hashlib import sha256
import json
from math import comb

from . import spectrum
from ..coherent_exit.support import HASH
from ..work_record.energy_reference import check as old

HERE = spectrum.HERE
PREVIOUS = "58d7323b2cca04816366b9334ea43c7ac126035b3cf00a46c13517770e9d4b16"
GAP = F(109, 250)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def energy_pairs(prices, terminal):
    """Map absolute rational price differences to all (launch, arrival) labels."""
    pairs = defaultdict(list)
    for i, u in enumerate(prices):
        for j, v in enumerate(terminal):
            pairs[abs(u - v)].append((i, j))
    return pairs


def bound_extra(graph, base, extra):
    # Give a newly allowed vertex both translates of its first two weak slots
    # as neighbours, even if it actually sees fewer. Check the real edges.
    def weight(i):
        distance = int(i // 27 != extra // 27) + int((i // 9) % 3 != (extra // 9) % 3)
        return (2000, 1826, 1783)[distance]

    v = {i: weight(i) for i in base}
    v[extra] = 794
    ratios = [F(sum(v.get(j, 0) for j in graph[i]), a) for i, a in v.items()]
    assert max(ratios) <= F(5049, 1000)
    return max(ratios)


def compute(mounted=False):
    polynomial, archive = spectrum.polynomial(mounted)
    previous = json.loads(old.OUTPUT.read_bytes())
    assert digest(old.OUTPUT) == PREVIOUS
    certified = json.loads((HERE / "spectrum.json").read_bytes())
    assert certified["coefficients"] == list(map(str, polynomial.all_coeffs()))
    assert spectrum.certify(polynomial) == certified["degrees"]
    data, g = old.source(mounted)
    assert archive == data["sphere_sha256"] == certified["archive_sha256"]
    assert old.MANIFEST == previous["manifest"] == certified["manifest_sha256"]
    assert digest(old.DETECTOR) == previous["detector_sha256"] == old.DETECTOR_HASH
    detector = json.loads(old.DETECTOR.read_bytes())
    start = data["positive"]["sites"]
    end = detector["occupied"]
    m = old.Meter(g)
    den = 18 * m.den
    assert (den * GAP).denominator != 1
    words = list(old.sharp_words(1))
    assert len(set(words)) == 81
    before, after = [[old.floor(m, sites, q) for q in words] for sites in (start, end)]
    assert before == [F(t["gradient"]) for t in data["positive"]["rows"]]
    assert len(set(before)) == 81
    assert all((x * den).denominator == 1 for x in before + after)
    gaps = energy_pairs(before, after)
    assert max(gaps) < GAP
    base = {j for i, j in gaps[0]}
    vac = previous["vacuum"]
    assert len(base) == len(gaps[0]) == 18
    assert sorted(base) == vac["exact_ladder_resonant"]
    assert base <= {i for i, _ in detector["weights"]}
    assert base == {i for i in range(81) if i % 9 in (6, 7)}
    graph = old.adjacency(words)
    assert all(len(row) == 8 for row in graph)
    degree = [len(base.intersection(graph[j])) for j in base]
    assert set(degree) == {5} and vac["ladder_vacuum_ceiling"] == 5
    # One external energy gap has at most one absolute rational component
    # after subtracting an integer linear combination of the 26 work quanta.
    added = [{j for i, j in rows} - base for rows in gaps.values()]
    assert max(map(len, added)) == 1
    extras = set().union(*added)
    assert len(extras) == 63
    worst = max(bound_extra(graph, base, j) for j in extras)
    # Full graph is the Cartesian product of four 3-cliques. Above seven
    # requires more than 54 supported outputs. Count distinct positive gaps.
    needed = 55 - len(base)
    levels = next(k for k in range(2, 82) if comb(k, 2) >= needed)
    # Tuned alternative supply. Test only energy compatibility and the
    # relaxed unit-visibility graph, without claiming an implementation.
    alt = after[8] - before[8]
    assert alt > 0 and gaps[alt] == [(8, 8)]
    assert base.intersection(graph[8]) == {6, 7}
    v = dict.fromkeys(base, 5)
    v[8] = 2
    quotient = F(
        sum(a * v.get(j, 0) for i, a in v.items() for j in graph[i]),
        sum(a * a for a in v.values()),
    )
    assert 5 < quotient <= worst
    return dict(
        release=data["release"],
        manifest_sha256=old.MANIFEST,
        archive_sha256=archive,
        launch_sha256=HASH,
        detector_sha256=old.DETECTOR_HASH,
        previous_sha256=PREVIOUS,
        spectrum_sha256=digest(HERE / "spectrum.json"),
        start=start,
        end=end,
        gradient_denominator=str(den),
        external_gap=str(GAP),
        largest_absolute_gradient_change=str(max(gaps)),
        unchanged_ladder=[list(pair) for pair in gaps[0]],
        directed_score_terms=sum(degree),
        score_ceiling=max(degree),
        earlier_rate_bounds=previous["bounds"],
        any_single_gap=dict(
            absolute_price_differences_including_zero=len(gaps),
            extra_vertex_histogram={
                str(k): v for k, v in sorted(Counter(map(len, added)).items())
            },
            maximum_assignments=19,
            score_ceiling=str(worst),
        ),
        necessary_to_exceed_seven=dict(
            distinct_gaps=needed,
            distinct_levels=levels,
            equally_spaced_levels=needed + 1,
        ),
        changed_gap=dict(
            input=8,
            output=8,
            supply_decrease=str(alt),
            new_partners=[6, 7],
            ideal_graph_quotient=str(quotient),
        ),
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument(
        "--archive", action="store_true", help="Check the mounted release too"
    )
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    result = json.dumps(compute(args.archive), indent=2) + "\n"
    path = HERE / "supply.json"
    if args.write:
        path.write_text(result)
    assert path.read_text() == result
    print("Exact score ceiling verified for the two-level supply.")
