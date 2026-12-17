"""Reciprocal Seam v5 OW-30. Offline finite-guide replay, Python 3.10+."""

import json
from cmath import exp, phase
from hashlib import sha256
from itertools import pairwise
from math import acos, asin, cos, hypot, pi, sin, sqrt
from pathlib import Path

DATA = Path(__file__).resolve().parent / "data"
PIN = "e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a"
JOIN = "3a599b0734dccb36c7b883f4596f3f28225eeebbaa343ae7e8cdcb4375cf5387"
PATH = [
    1597150000 + j
    for j in (1118, 1119, 1117, 1114, 1115, 1113, 790, 796, 785, 1106, 1107, 1105)
]
PITCH = [0, 0.025, -0.025, 0.05, -0.05, 0.1, -0.1, 0.4, -0.4]
STOPS = [1, 2, 4, 5, 7, 8]
G, SENSOR = pi / 4, 6
EPS = 1e-9  # hypothetical absolute rate error, separate from replay tolerance


def require(ok, label):
    if not ok:
        raise ValueError(label)


def close(x, y, label, tol=1e-12):
    if isinstance(x, (list, tuple)):
        require(len(x) == len(y), label)
        for a, b in zip(x, y, strict=True):
            close(a, b, label, tol)
    else:
        require(abs(x - y) <= tol, label)


def register(saved):
    raw = (DATA / "manifest.json").read_bytes()
    require(sha256(raw).hexdigest() == PIN, "manifest")
    run = json.loads(raw)
    raw = (DATA / "central.json").read_bytes()
    sha = sha256(raw).hexdigest()
    require(
        sha == run["files"][run["run"] + "/catalogue/central.json"]["sha256"],
        "central catalogue",
    )
    visits = {
        tuple(sorted(x["owners"])): x["depth"]
        for x in json.loads(raw)
        if x["kind"] != "abstain"
    }
    chain = [tuple(sorted(e)) for e in pairwise(PATH)]
    extra = {e for e in visits if set(e) <= set(PATH)} - set(chain)
    require(
        extra == {tuple(sorted((PATH[0], PATH[i]))) for i in (5, 9)}, "parked contacts"
    )
    depths = [visits[e] for e in chain]
    reports = json.loads((DATA / "receivers.json").read_bytes())
    require(
        reports["manifest_sha256"] == PIN
        and reports["central_sha256"] == sha
        and reports["joined_sha256"] == JOIN,
        "receiver source",
    )
    points = {r["key"]: (r["versions"], x) for r, x in reports["report"]}
    origins = [(0, 0, 0, 0), (1, -1, 1, 1), (1, 1, -1, 1), (1, 1, 1, -1)]
    origins += [(3728 + h, 3725 + h, 3724 - abs(h), 3724 - h) for h in (0, -1, 1)]
    counts, positions = [], []
    for key in PATH:
        v, x = points[key]
        require(
            v == [max(abs(a - b) for a, b in zip(o, x, strict=True)) for o in origins],
            "seven opening counts",
        )
        counts.append(v)
        positions.append([y - x[0] for y in x[1:]])
    require(positions[9] == positions[10] == positions[11], "projection control")
    require(
        saved
        == {
            "manifest_sha256": PIN,
            "central_sha256": sha,
            "homes": PATH,
            "depths": depths,
            "opening_counts": counts,
            "positions": positions,
        },
        "path registration",
    )
    # Each home can participate only after its own previous incident contacts.
    ready, layers = [0] * 12, [[], [], []]
    for i in sorted(range(11), key=depths.__getitem__):
        slot = max(ready[i : i + 2])
        layers[slot].append(i)
        ready[i] = ready[i + 1] = slot + 1
    return [sorted(row) for row in layers]


def energy(f):
    """A single lower on charged trials, a single colour 2 on neutral trials."""
    levels = []
    exterior = None
    for x in range(12):
        if f is None:
            links = list(range(1, 12))
            charge = [1] * 12
        else:
            links = [3 + 4 * f] + [f if j % 2 == 0 else -3 - f for j in range(1, 11)]
            links = [e + 3 * (j < x) for j, e in enumerate(links)]
            charge = [0] * 12
            charge[x] = -3
        outside = [
            q + a - b for q, a, b in zip(charge, [0] + links, links + [0], strict=True)
        ]
        if exterior is None:
            exterior = outside
        require(
            outside == exterior and outside[0] + outside[5] + outside[9] == 0,
            "exterior conservation",
        )
        levels.append(sum(e * e for e in links) / 108)
    return levels, exterior


def step(z, levels, active, sign=1):
    """Exponentiate each disjoint two-position block. Idle positions still accrue phase."""
    out = [v * exp(-sign * 1j * h) for v, h in zip(z, levels, strict=True)]
    for i in active:
        d = (levels[i + 1] - levels[i]) / 2
        w = hypot(d, G)
        c, s = cos(w), sign * 1j * sin(w) / w
        a, b = z[i : i + 2]
        t = exp(-sign * 1j * (G + levels[i] + d))
        out[i] = t * (c * a + s * (d * a + G * b))
        out[i + 1] = t * (c * b + s * (G * a - d * b))
    return out


def launch(i):
    return [int(x == i) for x in range(12)]


def sharp(levels, calendar):
    z = launch(SENSOR)
    rates = []
    for n in range(7):
        z = step(z, levels, calendar[n % 3])
        if n + 1 in (4, 7):
            rates.append(abs(z[SENSOR]) ** 2)
    return rates


def echoes(levels, calendar, stored):
    # Select the first outbound hit only, leave the surviving column unnormalised.
    require(len(stored) == 11, "mirror coverage")
    for j, (out, back, rate) in enumerate(stored, 1):
        z = launch(0)
        first = None
        for t in range(1, 35):
            z = step(z, levels, calendar[(t - 1) % 3])
            if first is None and z[j] != 0:
                first = t
                z = [v if k == j else 0 for k, v in enumerate(z)]
            elif first is not None and z[0] != 0:
                require((out, back) == (first, t) and t == 3 * j + 1, "return dates")
                close(abs(z[0]) ** 2, rate, "joint echo", 1e-11 * rate)
                require(rate > 2.3e-7, "echo floor")
                break
        else:
            raise ValueError("missing echo")


def moving(levels, calendar, f, k, control=None):
    rays = [(1 / sqrt(2), 1 / sqrt(2)), (1 / sqrt(2), 1j / sqrt(2)), (1, 0)]
    rows = [[] for _ in STOPS]
    d = (2 * f + 3) / 72
    for ray in rays:
        after = [
            ray[x % 2]
            * exp(1j * ((pi + k) * (x // 2) + d * (x % 4 in (1, 2))))
            / sqrt(6)
            for x in range(12)
        ]
        # The inverse is supplied once at preparation, even in the field-only control.
        source = step(after, levels, calendar[0], -1)
        states = [source]
        if control == "marked":
            states = [
                [v if x // 2 == j else 0 for x, v in enumerate(source)]
                for j in range(6)
            ]
        for t in range(1, 9):
            active = [] if control == "field_only" else calendar[(t - 1) % 3]
            if t == 2 and control == "skip_link":
                active = [i for i in active if i != 1]
            states = [step(z, levels, active) for z in states]
            close(sum(abs(v) ** 2 for z in states for v in z), 1, "launch norm")
            if t in STOPS:
                rows[STOPS.index(t)].append(sum(abs(z[SENSOR]) ** 2 for z in states))
    return rows


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def cross(x, y):
    return [x[i - 2] * y[i - 1] - x[i - 1] * y[i - 2] for i in range(3)]


def frame(x, y):
    return [x, y, cross(x, y)]


def det(t):
    return dot(t[0], cross(t[1], t[2]))


def axes(rows):
    return [[12 * p - 1 for p in row] for row in rows]


def signed(rows):
    x, y, _ = axes(rows)[1]
    return complex(y, -x)


def timing(rows):
    # The last four readings alone determine R = U^-1 V.
    a, b, c, d = axes(rows[2:])
    u, v = frame(a, b), frame(c, d)
    close([dot(a, a), dot(b, b)], [1, 1], "axis calibration")
    require(1 - abs(dot(a, b)) > 0.999**2, "conditioning")
    cof = [cross(u[i - 2], u[i - 1]) for i in range(3)]
    cols = list(zip(*v))
    rot = [[dot(x, y) / det(u) for y in cols] for x in zip(*cof)]
    ident = [[int(i == j) for j in range(3)] for i in range(3)]
    close([[dot(x, y) for y in rot] for x in rot], ident, "orthogonal clock")
    close(det(rot), 1, "orientation")
    # Earlier dates now check the rotation on unused input.
    close(
        [[dot(x, y) for y in zip(*rot)] for x in frame(*axes(rows[:2]))],
        u,
        "earlier frame",
    )
    dist = sqrt(sum((rot[i][j] - ident[i][j]) ** 2 for i in range(3) for j in range(3)))
    return asin(dist / sqrt(8))


def invert(r, t):
    p = 1 - sqrt(r)
    h = sqrt(((1 - p * p) ** 2 - t) / (8 * p * (1 - p)))
    return p, acos(p + h)


def bounds(r, t, gap):
    # Separate perturbations of numerator and denominator, increasing p(1-p).
    e = EPS
    lo, hi = 1 - sqrt(r + e), 1 - sqrt(r - e)
    require(0.49969 < lo < hi < 0.5, "sharp bracket")
    low = acos(hi + sqrt(((1 - lo * lo) ** 2 - t + e) / (8 * lo * (1 - lo))))
    high = acos(lo + sqrt(((1 - hi * hi) ** 2 - t - e) / (8 * hi * (1 - hi))))
    require(max(gap - low, high - gap) < 8e-8, "gap precision")
    axis = 12 * sqrt(3) * e
    shift = hypot(sqrt(2) * axis, 2 * axis + axis**2)
    change = 2 * shift / (0.999 - shift) / sqrt(8)
    require(
        sin(0.31) + change < sin(0.32) and change / cos(0.32) < 40 * e,
        "frequency precision",
    )
    require(2 * asin(12 * sqrt(2) * e / 0.999) < 40 * e, "pitch precision")
    return low, high


def ideal_band(p, gap):
    """Quadratic enclosures for the repeated interior only. t=k^2, H(t)=omega^2."""
    require(cos(gap) - p * (1 - cos(0.1)) > cos(0.14), "ideal frequency range")
    # H'=p sinc(k)/sinc(omega), 2H''=H'(L(H)H'-L(t)); see DATA.md.
    s = 1 - 0.14**2 / 6
    a, b = p * (1 - 0.1**2 / 6), p / s
    lo, hi = s / 3, 1 / (3 * s)
    require(
        -0.044 < b * (lo * a - hi) / 2 and a * (hi * b - lo) / 2 < -0.040,
        "ideal curvature",
    )
    slope = p * gap / sin(gap) - 0.5
    tol = 0.00026
    # Concave lower envelope: endpoints suffice. Upper: clipped vertex.
    for t in (0, 0.01):
        require(slope * t - 0.022 * t * t > -tol * (gap * gap + 0.5 * t), "ideal lower")
    t = max(0, min(0.01, (slope - 0.5 * tol) / 0.04))
    require(slope * t - 0.020 * t * t < tol * (gap * gap + 0.5 * t), "ideal upper")


def study(a, calendar, speed):
    f = a["field"]
    levels, ext = energy(f)
    require(ext == a["exterior"] and calendar == a["calendar"], "prepared guide")
    echoes(levels, calendar, a["echoes"])
    close(sharp(levels, calendar), a["sharp"], "sharp calibrations")
    p, gap = invert(*a["sharp"])
    close([p, gap], [a["hop"], a["gap"]], "gap inversion")
    low, high = bounds(*a["sharp"], gap)
    ideal_band(p, gap)
    d = (2 * f + 3) / 72
    w = hypot(d, G)
    z = cos(w) + 1j * d * sin(w) / w
    skip = acos(p + (z * z).real)
    close(skip, a["skip_wait_gap"], "no-wait comparison")
    require(skip < 0.73 * gap, "idle phase")
    scans = a["measurements"]
    require([r["launch"] for r in scans] == PITCH, "pitch coverage")
    ref = signed(scans[0]["rates"])
    band, outer = [], []
    for trial in scans:
        rows = trial["rates"]
        close(
            moving(levels, calendar, f, trial["launch"]), rows, "moving probabilities"
        )
        require(abs(signed(rows)) > 0.999, "fringe visibility")
        k = phase(signed(rows) / ref)
        omega = timing(rows)
        exact = acos(cos(gap) - p * (1 - cos(k)))
        residual = omega**2 / (gap**2 + speed * k * k) - 1
        close(
            [k, omega, exact, residual],
            [trial[key] for key in ("k", "omega", "discrete", "squared_relative")],
            "detector inversion",
            1e-11,
        )
        close(k, trial["launch"], "signed phase")
        close(omega, exact, "held frequency")
        require(omega < 0.31, "angle branch")
        # Worst independent rate errors for both charged and neutral measurements.
        e = 40 * EPS
        lo = (omega - e) ** 2 / (high**2 + (speed + 2 * EPS) * (abs(k) + e) ** 2) - 1
        hi = (omega + e) ** 2 / (
            low**2 + (speed - 2 * EPS) * max(0, abs(k) - e) ** 2
        ) - 1
        if abs(k) < 0.2:
            require(-0.00026 < lo <= hi < 0.00026, "small-band prediction")
            if trial["launch"] != 0:
                band.append(abs(residual))
        else:
            require(hi < -0.0048, "outside-band failure")
            outer.append(residual)
    for control in ("marked", "field_only"):
        stored = a[control]
        close(
            moving(levels, calendar, f, 0.1, control), stored, "control probabilities"
        )
        require(
            abs(signed(stored)) < 1e-12 and abs(det(frame(*axes(stored)[2:4]))) < 0.063,
            "control fringe",
        )
    if f == -1:
        skipped = moving(levels, calendar, f, 0.1, "skip_link")
        nominal = scans[PITCH.index(0.1)]["rates"]
        close(skipped[:5], nominal[:5], "early agreement")
        require(abs(skipped[5][1] - nominal[5][1]) > 0.03, "late contact sensitivity")
    return {
        "field": f,
        "gap": round(gap, 9),
        "speed_squared_at_zero": round(p * gap / sin(gap), 9),
        "small_pitches": len(band),
        "max_relative_squared_error": round(max(band), 9),
        "signed_error_at_point_four": round(max(outer), 9),
        "min_echo": round(min(r[2] for r in a["echoes"]), 14),
    }


def replay():
    record = json.loads((DATA / "wave.json").read_bytes())
    calendar = register(record["registration"])
    close(sharp(energy(None)[0], calendar), record["neutral"], "neutral calibration")
    speed = 1 - sqrt(record["neutral"][0])
    close(speed, 0.5, "neutral speed")
    close(speed, record["speed_squared"], "stored speed")
    require([a["field"] for a in record["arms"]] == [-1, 0], "background coverage")
    return {
        "receiver": PATH[SENSOR],
        "layers": calendar,
        "neutral_speed_squared": round(speed, 9),
        "rates_error_budget": EPS,
        "arms": [study(a, calendar, speed) for a in record["arms"]],
    }


if __name__ == "__main__":
    print(json.dumps(replay(), indent=2, sort_keys=True))
