"""Common radial recalibration of six entropy readings, with an order witness."""

import json
from hashlib import sha256
from itertools import combinations, pairwise
from math import prod
from pathlib import Path

from flint import arb, arb_mat, ctx

from ...join import bridge
from ...join import placement as p
from ..forecast import issue

HERE = Path(__file__).resolve().parent
PIN = "e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a"
DATA = "7d9d86bb03e5bf3a7e1a22339926f51b6f3c8f217e1400182eb6ce6e50d4cc30"
NAMES = "ABCDEFGHI"
EXAMPLES = {
    "BCG": (772, 1126, 1299, 1802, 2114, 2274),
    "BGH": (652, 1025, 1206, 1879, 2131, 2274),
    "E": (831, 1126, 1267, 1869, 1923, 2274),
}
STRICT = (79354000, 116528888, 135307375, 191149779, 193038971, 193260550)
# A feasible point found by numerical window optimization. Verification below
# uses only integer coordinates in the original denominator and saved reports.
POINTS = (
    (-3299513, 11107828, -9071401, -8517102),
    (526089943, 704839712, -175877624, 102994003),
    (414896070, -656985368, 606301607, -8517102),
    (414881772, -515912202, -748864821, -8517102),
    (3727206848012, 176821246, 30723178, -8517102),
    (3726414532116, 786864537, 32368115, -8517102),
    (3727996713422, -436393496, 30162026, -8517102),
    (4227895246783, 3700778911860, 7531391796, 3660162269946),
    (82092328, 1179151361, 80913816, 404350126),
    (-105302501, 1344746428, -702311641, 1059008743),
    (364504906, -641831597, -1217301130, 422839323),
    (-171383812, 387840546, -1201054765, 823131249),
    (-194258040, 3614347387, 19092624, -1161630045),
    (1931000000, 3097000000, 21000000, -784000000),
    (549315591, 2677707498, 1442890902, -1449134999),
    (393163925, -1546555909, -3010484689, -515560865),
    (-194324536, -5331489342, -1225967238, -3066159921),
    (978234751, -1120263225, -1898065030, -445842770),
    (-163683327, -1314196278, 3511339233, -2149969490),
)


def records():
    base = issue.HERE
    manifest = HERE.parents[4] / "cloud/receipts/level202-r13952/manifest.json"
    files = [
        manifest,
        base / "measured.json",
        base / "issued.json",
        base.parent / "propagation/records.json",
    ]
    hashes = {x.name: sha256(x.read_bytes()).hexdigest() for x in files}
    data, issued, source = [json.loads(q.read_text()) for q in files[1:]]
    assert hashes["manifest.json"] == data["manifest"] == PIN
    assert hashes["measured.json"] == DATA
    assert (
        hashes["issued.json"] == data["pin"]
        and hashes["records.json"] == issued["source_sha256"]
    )
    active = []
    full = []
    rejected = []
    for z, past in zip(data["readings"], source["passing"], strict=True):
        assert z["case"] == past["case"]
        s = [arb(x, "1e-14") for x in z["s"]]
        full.append(s[2:])
        assert s[0] > 0
        if all(a < b for a, b in pairwise(s)):
            assert min(past["segment_weights"]) <= 0
            active.append((z["case"], s))
        else:
            d = max(a - b for a, b in pairwise(s))
            assert d > arb(".000167")
            rejected.append(d)
    assert (len(active), len(rejected)) == (9, 104)
    return hashes, dict(zip(NAMES, active, strict=True)), full


def distances(rows):
    return [arb(p.d2(v, rows[3])).sqrt() / p.UNIT for v in rows]


def cut_boxes(R):
    d = distances(p.ROWS)
    return [max(y for y in d if y < x) for x in R], [
        min(y for y in d if y > x) for x in R
    ]


def jumps(s, r, curvature=0):
    grid = [arb(0)] + [
        x if not curvature else 2 * (curvature * x / 2).tan() / curvature for x in r
    ]
    sec = [
        (v * b - u * a) / (v * v - u * u)
        for (u, v), (a, b) in zip(pairwise(grid), pairwise([0, *s]), strict=True)
    ]
    return [sec[0], *(b - a for a, b in pairwise(sec))]


def cap(s, i, ratio):
    z = 1 / ratio if i else 0
    a = (s[i] - z * s[i - 1]) / (1 - z * z)
    return (s[i + 1] + (s[i + 1] ** 2 + 4 * a * (a - s[i])).sqrt()) / (2 * a)


def envelope(bank, low=None, high=None):
    ratios = []
    active = ""
    for i in range(5):
        caps = {k: cap(s, i, ratios[-1] if i else None) for k, s in bank.items()}
        k = min(caps, key=caps.get)
        assert all(caps[k] < v for l, v in caps.items() if k != l)
        c = caps[k]
        if low is not None:
            c = min(c, high[i + 1] / low[i])
        if i == 2 and set(bank) == {"C", "H"}:
            # Split on R3/R2 at a rational value. Both branches bound R4/R3.
            t = arb(123) / 100
            assert all(s[2] / s[1] > t for s in bank.values())
            c = min(
                c, max(high[3] / low[1] / t, min(cap(s, 2, t) for s in bank.values()))
            )
        ratios.append(c)
        active += k
    return ratios, active


def boxes(bank, R):
    low, high = cut_boxes(R)
    accepted = {}
    for names, co in EXAMPLES.items():
        cuts = [arb(t) / 1000 for t in co]
        assert all(a < c < b for a, b, c in zip(low, high, cuts, strict=True))
        margins = []
        for k in [0, arb(1) / 10]:
            m = min(min(jumps(bank[z], cuts, k)) for z in names)
            assert m > arb(".0008")
            margins.append(float(m))
        accepted[names] = {
            "cuts": list(map(float, cuts)),
            "min_jumps_flat_and_k01": margins,
        }
    excluded = {}
    for n in (1, 2):
        for keys in combinations(bank, n):
            if any(set(keys) <= set(s) for s in accepted) or any(
                set(s) <= set(keys) for s in excluded
            ):
                continue
            g, _ = envelope({z: bank[z] for z in keys}, low, high)
            bound = g[-2] * g[-1] * high[3] / low[5]
            assert bound < 1
            excluded["".join(keys)] = float(bound)
    assert len(excluded) == 9
    return {
        "witness": accepted,
        "excluded_R6_over_minimum": excluded,
        "intervals": [[float(a), float(b)] for a, b in zip(low, high, strict=True)],
    }


def common(bank, R):
    ratios, bind = envelope(bank)
    assert bind == "DFCDF"
    q = prod(ratios[3:])
    e = (R[5] - R[3] * q) / (R[5] + R[3] * q)
    optimum = [R[3] * (1 + e) * prod(ratios[:i]) / prod(ratios[:3]) for i in range(6)]
    assert all(abs(optimum[i] / R[i] - 1) < e for i in (0, 1, 2, 4))
    _, _, _, arrival, stops, _ = bridge.inputs()
    home = tuple(
        tuple(x - y for x, y in zip(row, POINTS[0], strict=True)) for row in POINTS
    )
    proof = p.verify(arrival, stops, home)
    d = distances(home)
    assert max(d) < 6000
    old = distances(p.ROWS)
    assert all(
        abs(a / b - 1) < arb(".15") for a, b in zip(d, old, strict=True) if b != 0
    )
    strict = [arb(q) / 10**8 for q in STRICT]
    for new in (optimum, strict):
        for j, site in enumerate(d):
            for i, r in enumerate(new):
                assert (r - site if old[j] < R[i] else site - r) > arb(".00001")
    k = arb("1e-9")
    assert (12000 + 28000) * (1 / (k * 6000).cos() - 1) < arb(p.MARGIN) / p.UNIT
    m = min(min(jumps(s, strict, g)) for g in (0, k) for s in bank.values())
    assert m > arb("9e-6")
    return {
        "ratio_max": list(map(float, ratios)),
        "bind": bind,
        "infimum": float(e),
        "optimum_cuts": list(map(float, optimum)),
        "strict_cuts": list(map(float, strict)),
        "strict_max_distortion": float(
            max(abs(a / b - 1) for a, b in zip(strict, R, strict=True))
        ),
        "strict_minimum_jump": float(m),
        "clock_check": {
            k: proof[k]
            for k in ("oriented_windows", "events", "comparable", "incomparable")
        },
        "fixed_input_home_radii": list(map(float, old)),
        "new_home_radii": list(map(float, d)),
    }


def conic_margin(x, y, e):
    """Mean-value bound on the determinant throughout the full slope box."""

    def mat(a, b):
        return [[v * v, u * v, u * u, 1] for v, u in zip(a, b, strict=True)]

    d = abs(arb_mat(mat(x, y)).det())
    a = [v + arb(0, e) for v in x]
    b = [v + arb(0, e) for v in y]
    z = mat(a, b)
    grad = 0
    for i in range(4):
        m = z[:i] + z[i + 1 :]
        c, f, g = [arb_mat([r[:j] + r[j + 1 :] for r in m]).det() for j in range(3)]
        grad += abs(2 * a[i] * c - b[i] * f) + abs(2 * b[i] * g - a[i] * f)
    return (d - e * grad).lower()


def compact(pool, e):
    margins = [conic_margin(a, b, e) for a, b in combinations(pool, 2)]
    assert min(margins) > 0
    return {
        "pairs": len(margins),
        "per_entry_error": float(e),
        "min_det_margin": float(min(margins)),
    }


def evaluate():
    with ctx.workprec(192):
        files, rows, full = records()
        R = [arb(r.numerator) / r.denominator for r in issue.RADII]
        bank = {k: s for k, (_, s) in rows.items()}
        return {
            "files": files,
            "cases": {k: case for k, (case, _) in rows.items()},
            "free": common(bank, R),
            "fixed": boxes(bank, R),
            "compact_all": compact(full, arb("6e-7")),
            "compact_increasing": compact([s[2:] for s in bank.values()], arb(".0001")),
        }


if __name__ == "__main__":
    result = evaluate()
    (HERE / "result.json").write_text(json.dumps(result, indent=2) + "\n")
    print(result)
