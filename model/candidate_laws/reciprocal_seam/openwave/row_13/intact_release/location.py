"""Bound the two-angle exchange signal on every changed set of nine."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import networkx as nx

from ..free_threshold import search

HERE = Path(__file__).resolve().parent
CENSUS = HERE.parent / "free_threshold" / "receipt.json"
READINGS = HERE.parent / "contrast_floor" / "readings.json"
SPECTRUM = HERE.parent / "radiation_exchange" / "spectrum.json"


def banks(patterns, positive):
    """Separate addresses of the charged companion. Pool the neutral one."""
    result = defaultdict(lambda: defaultdict(set))
    for colours, lower in patterns:
        for probe in lower if positive else (-1,):
            charged = frozenset(colours + lower) - {probe}
            result[probe][charged].add(frozenset(colours))
    return result


def covers(bank):
    """All nines in which every address is charged in at least one word."""
    done = set()
    for x, y in combinations(bank, 2):
        u = x | y
        if len(u) == 9:
            done.add(u)
        elif len(u) == 8:
            for w in bank:
                if len(u | w) == 9:
                    done.add(u | w)
    return sorted(done, key=sorted)


def degree(u, bank, positive):
    terms = {
        (z, frozenset(v) - z)
        for v in combinations(sorted(u), 8 - positive)
        for z in bank.get(frozenset(v), ())
    }
    best = 0
    for z, lower in terms:
        upper = u - z - lower
        assert len(lower) == 2 - positive and len(upper) == 1 + positive
        # At most the two colours in that weak site's triple can exchange.
        count = 0
        for weak in u - z:
            options = 0
            for a in z:
                c = (z - {a}) | {weak}
                low = (lower - {weak}) | {a} if weak in lower else lower
                options += (c, low) in terms
            count += min(2, options)
        # Any of the two opposite-upper/lower exchanges may also be read.
        count += sum((z, (lower - {a}) | {b}) in terms for a in lower for b in upper)
        best = max(best, count)
    return best, len(terms)


def leakage(m, deficit):
    """Round the geometric lower bound down to a millionth, using rationals."""
    a, b = (81 - m) * (3 - deficit), m * deficit
    assert a > b >= 0

    def passes(ppm):
        x = a + b - F(243 * ppm, 10**6)
        return x >= 0 and x * x >= 4 * a * b

    lo, hi = 0, 10**6
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if passes(mid):
            lo = mid
        else:
            hi = mid
    assert passes(lo) and not passes(hi)
    return lo


def analyse(g, hits, p, sites, deficit):
    patterns = {z for row in hits for z in row}
    all_banks = banks(patterns, p)
    degrees, split, sizes = Counter(), Counter(), Counter()
    witness = None
    original = None
    for probe, bank in sorted(all_banks.items()):
        for u in covers(bank):
            assert probe not in u
            bound, count = degree(u, bank, p)
            if u == set(sites[:9]) and (not p or probe == sites[9]):
                assert original is None
                original = (bound, count)
                continue
            degrees[bound] += 1
            sizes[count] += 1
            if not nx.is_connected(g.subgraph(u)):
                split[bound] += 1
                if bound == 5 and witness is None:
                    witness = dict(probe=probe, sites=sorted(u), terms=count)
    # Otherwise some holder is always upper. This fixes one coordinate,
    # and leaves either one or two choices of the minority weak group.
    incomplete = dict(max_degree=4 + p, max_terms=9 * (1 + p))
    m = max(max(sizes), incomplete["max_terms"])
    assert original == (8, 81) and max(degrees) == max(split) == 5
    assert deficit < F(1, 10**6)
    return dict(
        sites=sites[:9],
        companion=sites[9],
        patterns=len(patterns),
        original_degree=original[0],
        original_terms=original[1],
        changed_covers=sum(degrees.values()),
        split_covers=sum(split.values()),
        changed_degree_histogram=degrees,
        split_degree_histogram=split,
        example_cover=witness,
        incomplete=incomplete,
        max_terms=m,
        changed_score_upper=5,
        launch_deficit=str(deficit),
        moved_probability_per_billion_upper=-((-deficit * 10**9) // 3),
        outside_per_million_at_seven=leakage(m, F(1)),
        outside_per_million_at_launch=leakage(m, deficit),
    )


def compute(archive=False):
    data, g = search.work.source(archive)
    meter = search.work.Meter(g)
    assert len(g) == 80 and g.number_of_edges() == 105
    shots = list(search.shots(data))
    tags, candidates, hits = search.compare(meter, shots)
    census = json.loads(CENSUS.read_bytes())
    launch = json.loads(READINGS.read_bytes())
    assert (
        launch["level1_manifest_sha256"]
        == census["manifest_sha256"]
        == search.work.MANIFEST
    )
    assert (tags, candidates) == (census["tags"], census["modular_hits"])
    out = dict(
        release=data["release"],
        manifest_sha256=search.work.MANIFEST,
        input_sha256={
            k.parent.name: sha256(k.read_bytes()).hexdigest()
            for k in (CENSUS, READINGS, SPECTRUM)
        },
        tags=tags,
        candidates=candidates,
    )
    for p, name in enumerate(("neutral", "positive")):
        rows = hits[81 * p : 81 * (p + 1)]
        deficit = F(launch[name]["deficit_upper"]["value"])
        out[name] = analyse(g, rows, p, data[name]["sites"], deficit)
        assert out[name]["patterns"] == census[name]["charge_patterns"]
    return out


def main():
    from .permission import trial

    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", action="store_true")
    cli.add_argument("--write", action="store_true")
    opt = cli.parse_args()
    result = compute(opt.archive)
    result["permission"] = trial(opt.archive)
    text = json.dumps(result, indent=2, sort_keys=True) + "\n"
    path = HERE / "result.json"
    if opt.write:
        path.write_text(text)
    assert path.read_text() == text
    print("Checked every changed placement, the six permissions and reading controls.")


if __name__ == "__main__":
    main()
