"""Three local comparisons and a distant falsifier of two volume fits.

All distances and emission times are supplied witnesses in a stationary
comparison. Only home identities, first receipts and dependencies are read.
"""

import json
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
from math import isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE.parents[1] / "openwave"
ROOT = "slice202/receipts/level202-r13952/"
PINS = {
    ROOT
    + "manifest.json": "da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07",
    "slice202/ranges.json": "a5e86b452c1ed78188ec8dc4837a34b5af91ecea6ae314af08c95a1dd912fe18",
    "slice202/ranges_limit.json": "fc8b50df3496c37825cf97ff4a01af1910b3ab40ef833b09786662d24ebcffc1",
    "row_26/dimension_volume.json": "ea1ba82cbb37444683c33f31ee4f9749fbf5a2a3a0f2b3712c36635d124c087c",
}
NAMES = ["C", "N1", "N2", "N3", "B", "B1", "B2"]
D = F("1.492")
V = F("3727.27") * F(".645") / 3
LOW, HIGH = F(".510"), F(".550")


def archive():
    data = []
    for key, pin in PINS.items():
        raw = (ARCHIVE / key).read_bytes()
        assert sha256(raw).hexdigest() == pin
        data.append(json.loads(raw))
    source, panel, report, family = data
    assert source["run"] == "level202-r13952"
    assert family["manifest_sha256"] == PINS[ROOT + "manifest.json"]
    assert (
        panel["central"]["journal_file_sha256"]
        == source["files"][source["run"] + "/level202-central-journal.npz"]["sha256"]
    )
    assert (
        report["panel_sha256"] == family["panel_sha256"] == PINS["slice202/ranges.json"]
    )
    assert family["receivers"] == panel["offsets"]
    assert panel["extra_home"]["arrivals"] == family["first_receipts"]
    assert panel["extra_home"]["origin"] == family["extra_origin"]
    assert panel["central"]["seed"] == source["seed"]
    y = report["receipts"][0]
    assert panel["thirds"][1]["witnesses"]["lower"] == y
    assert y["origin"] == 1444937728 and y["arrivals"] == [
        5475,
        5474,
        5476,
        5474,
        9201,
        9200,
        9202,
    ]
    return source, panel, y, family


def square(u, v):
    return sum((a - b) ** 2 for a, b in zip(u, v, strict=True))


def bin_at(y, t, p):
    """Time t of an external home, squared-distance tests at integer counts."""
    r = square(y, p)
    assert t * t < r
    whole = isqrt(r.numerator // r.denominator)
    base = int(t + whole)
    for n in range(base, base + 3):
        if n - t >= 0 and (n - t) ** 2 >= r:
            assert n - 1 - t < 0 or (n - 1 - t) ** 2 < r
            return n
    raise ArithmeticError("arrival bin")


def baseline(z, panel, family):
    """Check every pair of receivers, then the first origin X."""
    pts = [[F(x, 1000) for x in p] for p in family["cases"][0]["positions_milli"]]
    pts[2][2], pts[3][2] = z, -z
    if z in (LOW, HIGH):
        case = family["cases"][int(z == HIGH)]
        assert [[1000 * x for x in p] for p in pts] == case["positions_milli"]
        assert F(case["volume"]) == V * z
    for i, j in combinations(range(7), 2):
        delay = panel["direct_records"][i][j]
        assert delay == panel["direct_records"][j][i]
        assert (delay - 1) ** 2 < square(pts[i], pts[j]) < delay**2
    x = [F(c, 1000) for c in family["extra_position_milli"]]
    tx = family["extra_time"]
    assert [bin_at(x, tx, p) for p in pts] == family["first_receipts"]
    assert square(pts[0], pts[6]) < F("3728.00207") ** 2
    assert square(pts[5], pts[6]) > F("1.99946") ** 2
    assert square(pts[0], pts[1]) > F(".99915") ** 2
    assert min(square(pts[i], pts[5]) for i in [2, 3]) > F("3725.99826") ** 2
    return pts, x, tx


def links(panel):
    # Left and right chains bracket one comparison at C.
    rows = []
    for i, a, j, b, ordered in [
        (6, 1747, 0, 5475, False),
        (6, 1747, 5, 1749, True),
        (5, 1749, 2, 5475, True),
        (3, 5474, 5, 9200, True),
        (5, 9200, 6, 9202, True),
        (0, 5474, 6, 9202, False),
        (1, 5474, 0, 5475, True),
        (0, 5472, 4, 9200, True),
        (0, 5472, 6, 9200, False),
        (6, 9200, 0, 12928, False),
    ]:
        cap = panel["productive_ticks"]
        assert 0 <= a <= cap[i] and 0 <= b <= cap[j]
        d = panel["direct_records"][i][j]
        assert b - a == d - (not ordered)
        rows.append([NAMES[i], a, "before" if ordered else "incomparable", NAMES[j], b])
    assert min(cap[0], cap[1]) >= 12928
    assert panel["direct_records"][1][0] == panel["direct_records"][0][1] == 1
    return rows


def bounds():
    eps = F("3728.00207") - F("1.99946") - F("3725.99826")
    a = F(".224")
    floor = a * (F(".99915") - eps) + (1 - a) * (1 - 2 * eps)
    assert floor == F(".992084")
    low = F(".5259")
    assert (a * D) ** 2 + ((2 - a) * low) ** 2 < floor**2
    threshold2 = D**2 / (4 * D**2 - 1)
    assert F(".530686847632") ** 2 < threshold2 < F(".530686847633") ** 2
    # The far direction f=(0,z,-d)/sqrt(d^2+z^2) keeps X incomparable.
    assert F("4314.548") * HIGH / D < 5474 - 3000
    elapsed = 5474 * F(".99915")
    slack = 2 * F("3728.00207") - 7454 * F(".99915")
    assert elapsed > 5468 and slack < 9
    return {
        "C_0_to_5474_lower_bound": str(elapsed),
        "C_5472_to_5474_strict_upper_bound": str(slack),
        "endpoint_error": str(eps),
        "weighted_gap_floor": str(floor),
        "one_reference_interval_z_strictly_above": str(low),
        "one_reference_interval_volume_strictly_above": str(V * low),
        "common_unit_common_epoch_infimum_z_squared": str(threshold2),
        "common_unit_common_epoch_infimum_volume_squared": str(V**2 * threshold2),
        "volume_per_z": str(V),
    }


def run():
    source, panel, y, family = archive()
    assert panel["thirds"][0]["witnesses"]["lower"]["arrivals"] == [
        v - 2050 for v in y["arrivals"]
    ]
    simulated = []
    # Mathematical witnesses. Y is never fitted to the distant times.
    for z, pos, t, omit, shifts in [
        (HIGH, (".530", "1100.101", "-2984.275"), "2293.692", None, [0] * 7),
        (
            F(".530687"),
            (".530", "530687.101", "-1492000.2653435"),
            "-1578095.604396918",
            None,
            [0] * 7,
        ),
        (LOW, (0, 0, -3000), "2474.5", 1, [0] * 7),
        (LOW, (0, 1500, -3000), "2119.98", 2, [0] * 7),
        (LOW, (0, 1500, -3000), "2120.21", 3, [0] * 7),
        (
            F(".5287"),
            (".530", "5287.101", "-14920.26435"),
            "-10355.047516",
            None,
            [0, 8, -26, 8, -9, -9, -9],
        ),
    ]:
        pts, x, tx = baseline(z, panel, family)
        t = F(t)
        pos = list(map(F, pos))
        assert square(pos, x) > (tx - t) ** 2
        offsets = [F(i, 10000) for i in shifts]
        for i, j in combinations(range(7), 2):
            skew = abs(offsets[i] - offsets[j])
            delay = panel["direct_records"][i][j]
            assert (
                (delay - 1 + skew) ** 2 < square(pts[i], pts[j]) < (delay - skew) ** 2
            )
        assert [bin_at(x, tx - offsets[i], p) for i, p in enumerate(pts)] == family[
            "first_receipts"
        ]
        predicted = [bin_at(pos, t - offsets[i], p) for i, p in enumerate(pts)]
        expected = y["arrivals"][:4]
        if omit is not None:
            expected[omit] += -1 if omit == 2 else 1
        assert predicted[:4] == expected
        assert predicted[4] <= 9200 < y["arrivals"][4]
        simulated.append(
            {
                "z": str(z),
                "volume": str(z * V),
                "event": list(map(str, [t, *pos])),
                "home_offsets": list(map(str, offsets)),
                "omitted": None if omit is None else NAMES[omit],
                "predicted": predicted,
            }
        )
    return {
        "question": "2b, stationary flat fits to a selected order only",
        "archive": {
            "release": source["release"],
            "run": source["run"],
            "seed": source["seed"],
            "pins": PINS,
            "histories_sha256": panel["histories_sha256"],
            "receivers": dict(zip(NAMES, panel["offsets"], strict=True)),
            "X": panel["extra_home"],
            "Y": y,
            "repeat_pattern_separate_home": panel["thirds"][0]["witnesses"]["lower"],
        },
        "dependencies": links(panel),
        "bounds": bounds(),
        "supplied_witnesses": simulated,
        "supplied_unit": "C(5475) minus C(5474) in the flat comparison",
        "measured_light_time": None,
        "measured_volume": None,
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
