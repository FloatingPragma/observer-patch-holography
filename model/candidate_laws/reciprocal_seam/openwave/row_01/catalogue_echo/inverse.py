"""Recover the anonymous seven reference responses by cancelling translated copies."""

from collections import Counter
import json

from .evaluate import HERE, compare, prepare, require


def alternatives(steps):
    require(compare(steps)["certifies_whole"], "no whole-share certificate")
    # Both signs of the product gap occur. It is the only nonzero such magnitude.
    remaining = Counter(steps)
    (gap,) = [x for x in remaining if x > 0 and -x in remaining]
    low = []
    while remaining:
        a = min(remaining)
        low.append(a)
        for s in (a, a + gap):
            require(remaining[s] > 0, "missing translate")
            remaining[s] -= 1
            if not remaining[s]:
                del remaining[s]
    for d in (-gap, gap):
        refs = Counter(x + max(0, d) for x in low)
        # V and the neutral product, parent and its charged product.
        for x in (0, d):
            require(refs[x] >= 2, "missing vacancy, product or parent")
            refs[x] -= 2
        yield (d, tuple(sorted(refs.elements())))


def infer(steps, lower_to_vacancy):
    require(lower_to_vacancy != 0, "orientation unresolved")
    fits = list(alternatives(steps))
    selected = [c for d, c in fits if d == -lower_to_vacancy]
    require(len(selected) == 1, "labelled entry contradicts histogram")
    require(len(set(selected[0])) == 1, "unlabelled colour permutation")
    return [0, *selected[0], 0, -lower_to_vacancy, -lower_to_vacancy]


def parent_only(steps, parent):
    """Without assuming d=u+v, impose only V, D and the two product exchanges."""
    require(compare(steps)["odd"], "products could coincide")
    support = set(steps)
    possible = sorted(-s for s in support if parent + s in support)
    return [
        (a, b)
        for a in possible
        for b in possible
        if a < b and a - b in support and b - a in support
    ]


def replay(data):
    first = data["panel"]
    steps = prepare(first)
    (anchor,) = [x for x in first if (x["product"], x["receiver"]) == (5, 0)]
    calibration = json.loads(
        (HERE.parent / "primitive_character/returns.json").read_text()
    )["parent"]
    parent = -calibration["away"]["changeThirds"]
    require(parent == calibration["back"]["changeThirds"] != 0, "bad parent")
    (pair,) = parent_only(steps, parent)
    require(pair == tuple(sorted((0, parent))), "non-complementary pair")
    q = infer(steps, anchor["step"])
    result = dict(
        parent_only=pair,
        alternatives=list(alternatives(steps)),
        anchor=anchor["id"],
        calibrated=q,
    )
    for name in ["panel", "held"]:
        bookings = births = 0
        for row in data[name]:
            p, r = row["product"], row["receiver"]
            if row != anchor:
                require(row["step"] == q[r] - q[p], "incorrect signed transfer")
                bookings += 1
            birth = q[p] - q[3 * row["source_load"]]
            require(row["birth"] == [birth, -birth], "incorrect formation")
            births += 1
        result[name] = dict(bookings=bookings, births=births)
    return result


if __name__ == "__main__":
    print(json.dumps(replay(json.loads((HERE / "panel.json").read_text()))))
