"""Retain three connected opening registers on one six-owner booked record."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json
from math import log
from pathlib import Path

from ....reciprocal_seam import candidate as parent
from ....reciprocal_seam.electric import repair_terms
from ... import candidate

OUT = Path(__file__).with_suffix(".json")
SOURCE = OUT.parents[3] / "reciprocal_seam/openwave/row_26"
PINS = {
    "rim_capacity/full-cut.json": "f6a32f1da5905ef1cd7eabdc5f819c24910c89a7342fbfaffbc534d0563f8e7d",
    "rim_capacity/crossings.json": "840585d27b09959e3e2f6fff8ec87fb7278e5304284e7f9c44825a343d91f8a4",
    "instrumented_survey/ordinary-stress.json": "b6a4c674ea53ec30b7393fc8242d8e1ff1f4dec9b0a4151fef96cac0239c4107",
}
OWNERS = [1597173349, 1597173351, 1597173354, 1597173357, 1597173365, 1597173370]
CONTACTS = [(0, 5), (0, 3), (0, 1), (2, 3), (2, 4)]
CUTS = [(0, 1, 3), (0, 1, 2, 3, 4), tuple(range(6))]
OPTIONS = [(0,), (1, 2, 3, 4, 5), (6,)]
REFERENCE, HELD = Q(6, 11), Q(25, 44)


def read(path):
    data = (SOURCE / path).read_bytes()
    if sha256(data).hexdigest() != PINS[path]:
        raise ValueError("Changed parent receipt")
    return json.loads(data)


def admitted():
    """Use the two observed strict flags as a herald, retaining both orientations."""
    for word in product(range(3), repeat=6):
        loads = list(word)
        births = []
        for k, (i, j) in enumerate(CONTACTS):
            if {loads[i], loads[j]} == {0, 2}:
                loads[i] = loads[j] = 1
                births.append(k)
        if 2 in births and 4 in births:
            assert births == [2, 4]
            yield word


def exits(word, exposed):
    """Compare sharp terminal labels. Sum collar probabilities before counting."""
    out = Counter()
    for fine in product(*(OPTIONS[i] for i in word)):
        wave = {fine: Q(1)}
        for i, j in CONTACTS:
            following = Counter()
            for x, w in wave.items():
                for t in repair_terms(x[i], x[j]):
                    y = list(x)
                    y[i], y[j] = t.left, t.right
                    following[tuple(y)] += w * Q(t.amplitude**2)
            wave = following
        for x, w in wave.items():
            out[tuple(x[i] for i in exposed)] += w
    assert set(out.values()) == {Q(1, 4)}
    return out


def marginal(p, cut):
    out = Counter()
    for w, weight in p.items():
        out[tuple(w[i] for i in cut)] += weight
    return out


def trial(counts, x):
    """Keep the ordinary conditional laws given agreement or disagreement."""
    return {
        w: n * (x / 288 if w[0] == w[2] else (1 - x) / 240) for w, n in counts.items()
    }


def response(n, p, q):
    # Sum over the measured opening alphabet, without postselecting a guard.
    den = sum(n.values())

    def h(law):
        return -sum(float(v) * log(v) for v in law.values())

    assert all(p[w] == Q(k, den) for w, k in n.items())
    k = sum(float(q[w] - p[w]) * -log(p[w]) for w in n)
    return dict(
        multiplicities={"".join(map(str, w)): n[w] for w in sorted(n)},
        modular_change=round(k, 12),
        entropy_change=round(h(q) - h(p), 12),
        relative_entropy=round(k - h(q) + h(p), 12),
    )


def partitions(items):
    """Deterministic labels up to renaming, with no additional randomness."""
    if not items:
        yield []
        return
    x = items[0]
    for blocks in partitions(items[1:]):
        yield [[x], *blocks]
        for i, block in enumerate(blocks):
            yield [*blocks[:i], [x, *block], *blocks[i + 1 :]]


def refinement(counts):
    # A version-one origin from 354 to 357 provides the second sign on this
    # herald. The additional 370 to 349 message distinguishes both private loads.
    x, xy, all_words = CUTS
    first = defaultdict(list)
    for w in counts:
        assert w[2] + w[4] == 2 and w[2] in (0, 2)
        first[tuple(w[i] for i in x)].append(w)
    total = matches5 = matches6 = 0
    target = marginal(counts, xy)
    for parts in product(*(partitions(items) for items in first.values())):
        sizes = {
            w: sum(counts[u] for u in block)
            for part in parts
            for block in part
            for w in block
        }
        total += 1
        # Equality on the normalized tangent iff all 12 ratios are constant.
        matches5 += len({Q(sizes[w], target[w[:5]]) for w in counts}) == 1
        matches6 += len({Q(sizes[w], counts[w]) for w in counts}) == 1
    assert len(marginal(counts, (*x, 2))) == len(target)
    assert len(marginal(counts, (*x, 2, 5))) == len(marginal(counts, all_words))
    y = marginal(counts, (2,))
    assert y[(0,)] == y[(2,)] == 264
    return dict(
        reference_y=[264, 264],
        partitions=total,
        match_five=matches5,
        match_six=matches6,
        biased_y_bulk_loss=round(log(2) + 0.75 * log(0.75) + 0.25 * log(0.25), 12),
    )


def run():
    assert candidate.BOOKED_PROTOCOL
    assert all(candidate.PARAMETERS[k] == x for k, x in parent.PARAMETERS.items())
    full, crossing, material = map(read, PINS)
    assert crossing["observed"]["owners"] == OWNERS
    assert crossing["observed"]["aperture_word_count"] == 12
    assert crossing["observed"]["paths"]["1"]["endpoint_pairs"] == 17
    assert {tuple(e) for e in material["incident_and_crossing_bonds"]} >= {
        (OWNERS[0], OWNERS[5]),
        (OWNERS[2], OWNERS[3]),
    }
    assert full["owners"] == material["source"] == OWNERS
    assert full["manifests"] == material["manifests"]
    exposed = [OWNERS.index(a) for a, _ in full["joint_placement"]]
    assert set(exposed) == {1, 2, 3, 4, 5}
    counts, erased = {}, defaultdict(set)
    for w, row in zip(admitted(), full["openings"], strict=True):
        assert list(w) == row["opening"]
        out = exits(w, exposed)
        counts[w] = len(out)
        assert len(out) == row["exposed_words"] == 4 * row["guard_words"]
        erased[tuple(w[i] for i in CUTS[0])].update(out)
    assert sum(counts.values()) == full["joint_records_read_in_both_orders"] == 528
    start, stop = trial(counts, REFERENCE), trial(counts, HELD)
    assert sum(start.values()) == sum(stop.values()) == 1
    result = {}
    for cut in CUTS:
        n, p, q = (marginal(m, cut) for m in (counts, start, stop))
        result[str(len(cut))] = response(n, p, q)
    shifts = [sum((stop[w] - start[w]) * (w[i] != 1) for w in counts) for i in (3, 5)]
    prices = {}
    for edge, rates in zip(
        material["incident_and_crossing_bonds"],
        material["per_unit_agreement"],
        strict=True,
    ):
        load, odd, electric = (Q(val) * (HELD - REFERENCE) for val in rates)
        assert min(load, odd) >= 0 and not electric
        if odd or load:
            assert OWNERS[3] in edge and (load, odd) == (shifts[0], shifts[0] / 10)
            prices[str(sum(edge) - OWNERS[3])] = str(8 * load + odd)
    assert len(prices) == 3
    return dict(
        release=full["release"],
        manifests=full["manifests"],
        sha256=PINS,
        holders=OWNERS,
        cuts=[[OWNERS[i] for i in cut] for cut in CUTS],
        reference=str(REFERENCE),
        held=str(HELD),
        records=result,
        retained_centres=refinement(counts),
        three_erase_second_opening={
            "".join(map(str, w)): len(v) for w, v in sorted(erased.items())
        },
        changes_extreme_guard=list(map(str, shifts)),
        positive_bond_changes_from_1597173357=prices,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
