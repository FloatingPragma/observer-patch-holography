"""Two pulse shapes, two apertures, and one independently observed light triangle."""

from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json
from math import acos, acosh, cosh, degrees
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
OW = HERE.parents[1]
DISK = OW / "row_26/vacuum_release/retarded/cold/region/disk/readings.json"
LIGHT = OW / "row_27/phase_source/stationary/direct/triangle/readings.json"
DISK_SHA = "b386e7d75553e53714e2acbb78f6bd4976b07fdb6a024e5fb389e18edc22c9dd"
LIGHT_SHA = "6b87b84b14afd9464cd93e78fce14f2e72488fdb38dc6dec3cde36eb3918a73c"
OUT = HERE / "record.json"
ERR = Q(1, 10**7)


def load(path, digest):
    raw = path.read_bytes()
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw, parse_float=Q)


def infer(pairs):
    """Order is two profiles at the small cut, then those at the large cut."""
    x, y, u, v = [a / (a - b) for a, b in pairs]
    assert y > x and u * y > v * x
    return (v - u - y + x) / (u * y - v * x)


def bounds(pairs, error=ERR):
    # Each ratio is monotone in both inputs when a>b>0. The determinant
    # and numerator are separately multiaffine in the four ratios.
    box = []
    for a, b in pairs:
        assert a - b > 2 * error and b > error
        box.append(((a + error, b - error), (a - error, b + error)))
    values = [infer(vertex) for vertex in product(*box)]
    return min(values), max(values)


def comparison(data, period, width, inner):
    tab = data[str(period)]["data"]
    trials = [
        tab[str(r)]["readings"][f"disk/{width}/{i}"]
        for r in (inner, 20)
        for i in (3, 4)
    ]
    pairs = [(t["slope"], t["later"]) for t in trials]
    q = infer(pairs)
    lo, hi = bounds(pairs)
    assert lo <= q <= hi
    row = dict(period=period, width=width, cuts=[inner, 20], q=q, interval=[lo, hi])
    if lo > 0:
        row["rate"] = round(acosh(1 + float(q)), 11)
    return row


def angle(h, d):
    c = cosh(h * d)
    return degrees(acos(c / (1 + c)))


def run():
    disk = load(DISK, DISK_SHA)
    light = load(LIGHT, LIGHT_SHA)
    assert light["period"] == 384
    frames = light["trials"]
    src = disk["384"]["data"]
    for name, trial in frames.items():
        assert len(trial["blank"]) == 6 and len(trial["angles"]) == 3
        assert all(abs(a - 60) < Q(1, 10**12) for a in trial["angles"])
        assert {(a["s"], a["m"]) for a in trial["arms"]} == set(
            product((9, 15), (3, 4))
        )
        for arm in trial["arms"]:
            key = f"disk/{arm['s']}/{arm['m']}"
            for r in (16, 20):
                work = src[str(r)]["readings"][key]["energy"]
                assert abs(work - arm["work"]) < Q(2, 10**14)
            assert arm["max_angle_change"] < Q(1, 10**11)
            if name == "crossing":
                assert arm["overlap"] > Q(2, 1000)
    delays = [leg["count"] for leg in frames["exterior"]["blank"].values()]
    assert all(Q(59828, 1000) < d < Q(59829, 1000) for d in delays)
    panels = [
        comparison(disk, p, w, a)
        for p in (384, 192)
        for w, a in ((9, 16), (15, 16), (9, 10))
    ]
    for panel in panels[:2]:
        lo, hi = panel["interval"]
        assert lo > 0
        panel["rate_bounds_approx"] = [round(acosh(1 + float(q)), 11) for q in (lo, hi)]
        # Additional hypothesis: the common centroid is central optical time.
        panel["angle_bounds_approx"] = [
            round(angle(acosh(1 + float(q)), d), 8)
            for q, d in ((hi, 59.829), (lo, 59.828))
        ]
        assert max(panel["angle_bounds_approx"]) < 55
    assert panels[0]["interval"][1] < panels[1]["interval"][0]
    assert panels[2]["interval"][1] < panels[0]["interval"][0]
    assert panels[2]["interval"][0] > 0 > panels[5]["interval"][1]
    return dict(
        disk_sha256=DISK_SHA,
        light_sha256=LIGHT_SHA,
        per_slope_error=ERR,
        centroid=delays[0],
        measured_degrees=60,
        probes=panels,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions")
    payload = json.dumps(run(), default=str, indent=2) + "\n"
    if sys.argv[1:] == ["--write"]:
        OUT.write_text(payload)
    else:
        assert OUT.read_text() == payload
