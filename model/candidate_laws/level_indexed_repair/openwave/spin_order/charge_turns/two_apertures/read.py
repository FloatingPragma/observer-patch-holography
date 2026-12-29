"""Read the two paid filters and test one-qubit descriptions of the observed turns."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
OLD = HERE.parents[3] / "experiments/particle_identification/matter/spin/turn_aperture"
PRIOR = runpy.run_path(str(OLD / "read.py"))


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def compare():
    old = load(OLD / "books.json.gz")
    records = load(HERE / "books.json.gz")
    _, rotations, stars = PRIOR["group_and_stars"]()
    layout = old["design"]
    roster = old["rosters"]
    w, clock, last = [layout[k] for k in ("detector", "clock", "last")]
    turn = tuple(layout["turn"])
    assert turn in rotations and turn[0] == 0
    opposite = [
        next(i for i, star in enumerate(stars) if star.isdisjoint(a)) for a in stars
    ]
    b = 0
    first_settings = ("all", str(b), str(opposite[b]))
    second_settings = ("all", *(str(i) for i in range(12)))
    expected = {
        f"{k}/{f}/{c}/{v}"
        for k in (0, 1)
        for f in first_settings
        for c in second_settings
        for v in range(-1, 12)
    }
    assert records.keys() == expected
    readouts = {}
    for k in (0, 1):
        image = (tuple(range(12)), turn)[k]
        for f in first_settings:
            for c in second_settings:
                for v in range(-1, 12):
                    pages = records[f"{k}/{f}/{c}/{v}"]
                    route, hit = PRIOR["flight"](
                        pages,
                        roster,
                        None if v < 0 else layout["sources"][v],
                        w,
                        clock,
                        last,
                    )
                    if v < 0:
                        assert (
                            not route
                            and not hit
                            and pages == old["books"][f"{k}/-1/all"]
                        )
                        continue
                    ref = old["books"][f"{k}/{v}/{c}"]
                    old_path, old_hit = PRIOR["flight"](
                        ref, roster, layout["sources"][v], w, clock, last
                    )
                    inlet = layout["inlets"][image[v]]
                    gate = layout["gates"][image[v]]
                    split = old_path.index(inlet) + 1
                    assert old_path[split] == gate
                    forwarded = len(route) > split
                    assert route[:split] == old_path[:split]
                    assert forwarded == (f == "all" or image[v] in stars[int(f)])
                    if forwarded:
                        assert route == old_path and hit == old_hit and pages == ref
                    else:
                        assert not hit and route[-1] == inlet
                    readouts[k, f, c, v] = (int(forwarded), int(hit))

    def panel(k, a, first, second):
        readings = [readouts[k, str(first), str(second), v] for v in stars[a]]
        return tuple(map(sum, zip(*readings, strict=True)))

    def contrast(a, c):
        return 2 * F(panel(0, a, "all", c)[1], 6) - 1

    held = 0
    for k in (0, 1):
        for a in range(12):
            u = a if k == 0 else turn[a]
            for f in (b, opposite[b]):
                for c in range(12):
                    # Only single-aperture calibration and the mounted rotation
                    # enter this forecast. Its target is the two-filter reading.
                    expected_p = (
                        1 + contrast(u, f) + contrast(u, c) + contrast(f, c)
                    ) / 4
                    seen, arrived = panel(k, a, f, c)
                    assert seen == panel(k, a, f, "all")[1]
                    assert expected_p == F(arrived, 6)
                    held += 1
    assert held == 576

    # In each stable qubit frame, the perfect direct antipodal standards
    # define pure states and complementary rank-one analyzing effects.
    reps = [0, *sorted(stars[0] - {0})]
    assert len(set(reps + [opposite[a] for a in reps])) == 12
    for a in reps:
        assert panel(0, a, "all", a)[1] == 6
        assert panel(0, opposite[a], "all", a)[1] == 0
        assert panel(0, a, "all", opposite[a])[1] == 0
        assert panel(0, opposite[a], "all", opposite[a])[1] == 6
    assert panel(0, b, b, b) == (6, 6)
    assert panel(0, opposite[b], b, "all") == (0, 0)
    for a in reps[1:]:
        seen, arrived = panel(0, a, b, opposite[a])
        assert 0 < seen < 6 and arrived == 0
    assert panel(0, 1, 0, 10) == (4, 0) and panel(0, 1, 0, 3) == (4, 3)
    assert panel(0, 0, 0, 10) == (6, 2)
    # The two previously calibrated nonparallel icosahedral frames each have
    # (r_A . r_B)^2 = 1/5 on these five tests. x(1-x) is then 1/5.
    assert (1 - F(1, 5)) / 4 == F(1, 5)

    G = [[contrast(a, c) for c in reps] for a in reps]
    S = [[3 * (g - int(i == j)) for j, g in enumerate(row)] for i, row in enumerate(G)]
    assert all(
        sum(S[i][k] * S[k][j] for k in range(6)) == 5 * int(i == j)
        for i in range(6)
        for j in range(6)
    )
    assert sum(S[i][i] for i in range(6)) == 0
    # (I+S/3)(I-S/3)=(4/9) I hence rank G=6.
    signatures = []
    for v in reps:
        signature = tuple(1 if v in stars[a] else -1 for a in reps)
        signatures.append(signature)
    assert all(
        G[i][j] == F(sum(s[i] * s[j] for s in signatures), 6)
        for i in range(6)
        for j in range(6)
    )

    # Infer the support from the pooled contrasts alone. Fix the irrelevant
    # global sign by choosing the first entry positive.
    score = {}
    for tail in product((-1, 1), repeat=5):
        pattern = (1, *tail)
        score[pattern] = sum(
            pattern[i] * S[i][j] * pattern[j] for i in range(6) for j in range(6)
        )
    assert Counter(score.values()) == {10: 6, 6: 10, -6: 10, -10: 6}
    assert sum(S[i][j] * G[i][j] for i in range(6) for j in range(6)) == 10
    inferred = {pattern for pattern, value in score.items() if value == 10}
    assert inferred == set(signatures)
    # Columns of the square factor span all six dimensions because G has
    # full rank. Multiplication by its inverse therefore makes the known
    # uniform weight solution unique.
    vector = {
        v: tuple(1 if v in stars[a] else -1 for a in range(12)) for v in range(12)
    }
    assert len(set(vector.values())) == 12
    image = []
    for a in range(12):
        certain = [c for c in range(12) if panel(1, a, "all", c)[1] == 6]
        assert len(certain) == 1
        image.append(certain[0])
    assert tuple(image) == turn
    action = {}
    for v in range(12):
        positive = {a for a in range(12) if vector[v][a] > 0}
        forced = {image[a] for a in positive}
        candidates = [
            z for z in range(12) if {a for a in range(12) if vector[z][a] > 0} == forced
        ]
        assert len(candidates) == 1
        (action[v],) = candidates
    assert tuple(action.values()) == turn

    # Test composition on three separately mounted, previously acquired
    # powers. The model gets only the inferred one-turn action.
    composed = list(range(12))
    composed_counts = 0
    for k in range(1, 5):
        composed = [action[v] for v in composed]
        if k == 1:
            continue
        for c in range(12):
            hits = []
            for v in range(12):
                _, hit = PRIOR["flight"](
                    old["books"][f"{k}/{v}/{c}"],
                    roster,
                    layout["sources"][v],
                    w,
                    clock,
                    last,
                )
                hits.append(hit)
            for a in range(12):
                assert sum(hits[v] for v in stars[a]) == sum(
                    vector[composed[v]][c] > 0 for v in stars[a]
                )
                composed_counts += 1
    assert composed_counts == 432

    for a in range(12):
        assert panel(1, a, "all", turn[a])[1] == 6
        assert panel(1, a, "all", opposite[turn[a]])[1] == 0
        assert panel(1, opposite[a], "all", turn[a])[1] == 0
    assert set(turn[v] for v in reps[1:]) == set(reps[1:])
    orbit = [reps[1]]
    for _ in range(4):
        orbit.append(turn[orbit[-1]])
    assert set(orbit) == set(reps[1:]) and turn[orbit[-1]] == orbit[0]
    # Any unchanged frame must give the same sign to all five neighbours.
    # Their sign sum Y is an odd integer. Its second moment divides the
    # admissible weight between |Y|=5 and |Y|>=1.
    moment = sum(G[i][j] for i in range(1, 6) for j in range(1, 6))
    assert moment == 5
    fixed_ceiling = (moment - 1) / (25 - 1)
    assert fixed_ceiling == F(1, 6)
    assert sorted(abs(sum(s[1:])) for s in signatures) == [1, 1, 1, 1, 1, 5]
    assert sum(turn[v] in (v, opposite[v]) for v in reps) == 1

    return {
        "detector": w,
        "sciencePayer": last,
        "closingPayer": clock,
        "nativeTrials": len(records),
        "blanks": len(first_settings) * len(second_settings) * 2,
        "pooledPredictions": held,
        "composedPredictions": composed_counts,
        "fiveApertures": reps[1:],
        "forwardedOfSix": [panel(0, a, b, opposite[a])[0] for a in reps[1:]],
        "throughOpposite": [panel(0, a, b, opposite[a])[1] for a in reps[1:]],
        "nonparallelFramePrediction": "1/5",
        "unchangedFrameCeiling": str(fixed_ceiling),
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(json.dumps(compare(), indent=2))
