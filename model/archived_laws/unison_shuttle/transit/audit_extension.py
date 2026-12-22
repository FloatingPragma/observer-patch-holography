"""Check the extension certificates with Python integers, without fitting.

Uses the bracket digest from the independent audit_rays run at home 1279.
No optimiser, collapsed range arrays or fitted code are used here.
"""

from hashlib import sha256
from itertools import combinations, pairwise
import json
from math import isqrt
from pathlib import Path
from struct import pack

HERE = Path(__file__).parent
STATIONS = (0, 654, 572, 1204, 1019)
UNIT = 200000
DIGEST = "d0134415613cfad9ca21a8bd310f4ed4525c49ae0213a58ce49d4e8e971bf488"


def read():
    rays = json.loads((HERE / "rays.json").read_bytes())
    waiting = json.loads((HERE / "waiting.json").read_bytes())
    trail = json.loads((HERE / "trail.json").read_bytes())
    assert rays["plan"] == sha256((HERE / "RAYS_PLAN.md").read_bytes()).hexdigest()
    assert rays["stations"] == waiting["homes"] == list(STATIONS)
    assert waiting["scale"] == UNIT
    source = waiting["histories"]["1020040"]
    assert source["manifest"] == rays["manifest"]
    homes = rays["homes"]
    assert len(homes) == 190 and len(set(homes)) == 93
    assert homes == trail["histories"]["1020040"][1]["homes"]
    assert homes[0] == 0 and homes[-1] == 1019
    assert len(rays["brackets"]) == len(homes)
    encoded = bytearray()
    events = {}
    for t, (home, (past, future)) in enumerate(
        zip(homes, rays["brackets"], strict=True), 561
    ):
        assert len(past) == len(future) == 5
        encoded.extend(pack("<10h", *past, *future))
        brackets = {}
        for station, latest, f in zip(STATIONS, past, future, strict=True):
            assert 1 <= latest <= t <= f <= 900
            assert (latest == t) == (home == station) == (f == t)
            brackets[station] = (latest, f)
        events[t] = (home, brackets)
    assert sha256(encoded).hexdigest() == rays["digest"] == DIGEST
    _, plane, space = source["fit"]["models"]
    assert plane["dimension"] == 2 and space["dimension"] == 3
    assert plane["wait"] == space["wait"] == 5
    return events, {"plane": plane, "space": space}


def squared(a, b):
    return sum((x - y) ** 2 for x, y in zip(a, b, strict=True))


def contradiction(anchors, home, weights, r, s, minimum):
    # A sum_i w_i |x-p_i|² = |Ax-sum_i w_i p_i|²
    #                       + sum_{i<j} w_i w_j |p_i-p_j|².
    a, b, c = weights
    w = {0: a, 572: b, 654: -c}
    A = sum(w.values())
    lower = sum(
        w[i] * w[j] * squared(anchors[i], anchors[j]) for i, j in combinations(w, 2)
    )
    upper = A * (a * r * r + b * s * s - c * minimum**2)
    assert A > 0 and lower > upper
    return dict(
        home=home,
        weights=weights,
        radii=[r, s],
        strict_lower=minimum,
        upper_numerator=A * (a * r * r + b * s * s) - lower,
        upper_denominator=A * c,
        gap=lower - upper,
    )


def exclusions(events, anchors, chart, growing=False):
    def optical(t):
        return t * (UNIT - t) if growing else t * UNIT

    # At 195@591 the 15-step return requires d654 > T(606-s-1)-T(591).
    h, r = events[591]
    assert h == 195 and r[0][0] == 590 and r[572][1] == 596 and r[654][1] == 606
    x = optical(591) - optical(590)
    y = optical(596) - optical(591)
    z = optical(600) - optical(591)
    w = [16, 1, 2] if growing else [7, 1, 1]
    one = contradiction(anchors, 195, w, x, y, z)

    # At 197 use three visits giving the bounds at stations 0, 572, 654.
    for t, station, arrival in ((608, 0, 610), (607, 572, 610), (596, 654, 610)):
        h, r = events[t]
        assert h == 197 and r[station][1] == arrival
    u = optical(610) - optical(608)
    v = optical(610) - optical(607)
    target = optical(604) - optical(596)
    two = contradiction(anchors, 197, [8, 5, 1], u, v, target)
    assert chart["five"] == [one, two]

    if growing:
        # Even the single event 197@607 suffices, without fixed revisits.
        assert events[607][1][0][1] == 609
        single = optical(609) - optical(607)
        fixed = squared(anchors[0], anchors[572])
        assert (single, u, v) == (397568, 397564, 596349)
        assert fixed > (single + v) ** 2 > (u + v) ** 2
        assert chart["any_wait"] == dict(
            home=197, reach=u + v, gap=fixed - (u + v) ** 2
        )
        print("growing chart excluded by the two upper ranges at 197, close 607")
    else:
        # With six writes and motion, d572 <= 3 at home 197. Reusing
        # fixed positions and taking the 589→590 step gives d572 < 4 at 195.
        assert events[589][0] == 197 and events[590][0] == 195
        six = contradiction(
            anchors, 195, [31, 8, 1], x, v + UNIT, optical(599) - optical(591)
        )
        assert chart["six"] == six
        print("  squared-distance contradictions at five and six writes verified")


def certificate(events, anchors, row):
    homes = row["homes"]
    assert homes == sorted({h for h, _ in events.values()})
    n = len(anchors[0])
    places = dict(anchors)
    for h, p in zip(homes, row["positions"], strict=True):
        assert len(p) == n and all(type(v) is int for v in p)
        if h in anchors:
            assert p == anchors[h]
        places[h] = p
    assert len({tuple(p) for p in places.values()}) == len(places)
    # In static label units a direct return needs ceil(distance) ticks.
    # Check both directions at every visit before testing continuity.
    delay = row["wait"]
    for t, (home, brackets) in events.items():
        for station, (latest, f) in brackets.items():
            d2 = squared(places[home], anchors[station])
            flight = 1 + isqrt(d2 - 1) // UNIT if d2 else 0
            assert flight <= t - latest <= flight + delay
            assert flight <= f - t <= flight + delay
    steps = [
        squared(places[h], places[k]) for (h, _), (k, _) in pairwise(events.values())
    ]
    assert len(steps) == 189
    largest = max(steps)
    assert largest == row["max_squared_step"]
    assert sum(s >= UNIT**2 for s in steps) == row["non_timelike"]
    assert (largest < UNIT**2) == row["motion"]
    print(
        f"  {delay} writes, 1900 directed bounds, maximum squared step {largest}/{UNIT**2}"
    )


def run():
    events, models = read()
    report = json.loads((HERE / "extension.json").read_bytes())
    for key, path in (
        ("plan", "EXTRA_PLAN.md"),
        ("rays", "rays.json"),
        ("stations", "waiting.json"),
    ):
        assert report[key] == sha256((HERE / path).read_bytes()).hexdigest()
    assert report["scale"] == UNIT
    charts = report["charts"]
    assert set(charts) == {"plane", "space", "growing"}
    for name, model in models.items():
        anchors = dict(zip(STATIONS, model["coordinates"], strict=True))
        assert all(
            len(p) == model["dimension"] and all(type(v) is int for v in p)
            for p in anchors.values()
        )
        print(name)
        exclusions(events, anchors, charts[name])
        placements = charts[name]["placements"]
        assert sorted((r["wait"], r["motion"]) for r in placements) == [
            (6, False),
            (7, True),
        ]
        for row in placements:
            certificate(events, anchors, row)
        if name == "space":
            assert not charts["growing"].get("placements")
            exclusions(events, anchors, charts["growing"], growing=True)


if __name__ == "__main__":
    run()
