"""A free oblique reflector just below each registered exclusion boundary."""

from hashlib import sha256
import json
from pathlib import Path

from mpmath import iv

from ..read_beacon_evidence import unwrap_clicks

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "comoving_echo/results.json"
SHA = "657dda9a378dc350ea17123a28323dc144eb6e47ff68b8bba32cce6d9fad0cd6"
GRID = 10**6
iv.dps = 45


def check(condition, message):
    if not condition:
        raise ValueError(message)


def rounded(x):
    # Only the displayed approximations use a binary64 conversion.
    y = round(float(x.mid), 10)
    check(abs(x - iv.mpf(str(y))).b < iv.mpf("0.000000000051"), "Display precision")
    return y


def phases(clicks, copies, duty):
    # Work independently with integer-centred clicks. Also check the
    # exact floating-centred boxes used in the exclusion calculation.
    dates = []
    reference = unwrap_clicks(clicks, copies)
    for (c, s), reference_angle in zip(clicks, reference, strict=True):
        angle = iv.atan2(6 * s - copies, 6 * c - copies)
        if dates:
            prev = dates[-1] * duty
            while angle.b < prev.a:
                angle += 2 * iv.pi
            check(0 < (angle - prev).a and (angle - prev).b < iv.pi.a, "Winding")
        check(
            abs(angle - iv.mpf(str(reference_angle))).b < iv.mpf("1e-11"),
            "Different phase centre",
        )
        dates.append(angle / duty)
    return dates, [iv.mpf(str(a)) / duty for a in reference]


def hyper(t):
    u, v = iv.exp(t), iv.exp(-t)
    return (u - v) / 2, (u + v) / 2


def trajectory(points, pad, h):
    # Place both outside returns near their largest allowed duration.
    # Use a strictly nonzero angle in a common two-dimensional sky plane.
    u, x = points[0]
    w, z = points[-1]
    extension = pad * 99999 / 100000
    a, _ = hyper(h * (x + extension))
    end, _ = hyper(h * (z + extension))
    sh, ch = hyper(h * (w - u))
    b = (end * 15999999 / 16000001 - a * ch) / sh
    c = end * 8000 / 16000001 / sh
    check(15999999**2 + 8000**2 == 16000001**2, "Direction norm")
    check(a.a > 0 and c.a > iv.mpf("0.0000094"), "Radial degeneration")
    speed = iv.sqrt(b * b + c * c)
    check(speed.b < iv.mpf("0.00175"), "Timelike sufficient condition")
    predicted = []
    for m, _ in points:
        s, t = hyper(h * (m - u))
        length = iv.sqrt((a * t + b * s) ** 2 + (c * s) ** 2)
        half = iv.log(length + iv.sqrt(1 + length**2)) / h
        check(half.a > 0, "Zero duration")
        predicted.append(half)
    return (a, b, c), predicted


def verify(run, meta, duty):
    marks = meta["challenges"]
    (route,) = (r for r in run["routes"] if r["slot"] == 0)
    check(
        route["challenges"] == marks and route["beacon"] == meta["beacon"],
        "Different beacon",
    )
    check(
        len(marks) == 7 and len({i for s, _, t in marks for i in (s, t)}) == 14,
        "Stamp reuse",
    )
    panel = meta["panels"][duty - 1]
    check(
        panel["pulses"] == duty and panel["strongest"]["indices"] == [1, 4, 7],
        "Changed triplet",
    )
    edge = round(GRID * panel["strongest"]["excludes_from"])
    check(edge / GRID == panel["strongest"]["excludes_from"], "Changed rate grid")
    dates, boxes = phases(run["hand_clicks"][duty - 1], 8388608, duty)
    pad = iv.mpf("0.008273") / duty
    points = [
        ((dates[s] + dates[r]) / 2, (dates[r] - dates[s]) / 2) for s, _, r in marks
    ]
    (a, b, c), half = trajectory(points, pad, iv.mpf(edge - 1) / GRID)
    offsets = []
    for (s, _, r), (m, x), y in zip(marks, points, half, strict=True):
        offsets.append((y - x) / pad)
        for reconstructed, reference in ((m - y, boxes[s]), (m + y, boxes[r])):
            check(
                abs(reconstructed - reference).b < pad * 999991 / 1000000,
                "Outside phase box",
            )
    # A trajectory following the same endpoint prescription one grid
    # step higher misses the fourth return. The main proof handles all others.
    _, missed = trajectory(points, pad, iv.mpf(edge) / GRID)
    m4, x4 = points[3]
    s4, _, r4 = marks[3]
    check(
        (m4 + missed[3]).b < (boxes[r4] - pad).a
        and (m4 - missed[3]).a > (boxes[s4] + pad).b,
        "Control fits",
    )
    return dict(
        duty=duty,
        feasible_grid_numerator=edge - 1,
        excluded_grid_numerator=edge,
        spatial_coefficients_a_b_c=[rounded(v) for v in (a, b, c)],
        predicted_half_times=[rounded(x) for x in half],
        half_time_offsets_in_pad_units=[rounded(x) for x in offsets],
        next_grid_fourth_offset=rounded((missed[3] - x4) / pad),
    )


def result():
    raw = SOURCE.read_bytes()
    check(sha256(raw).hexdigest() == SHA, "Unexpected source")
    data = json.loads(raw)
    report = json.loads((HERE / "receipt.json").read_text())
    check(
        report["input_sha256"] == SHA and report["grid_denominator"] == GRID,
        "Different comparison",
    )
    check(data["clock_trials_per_quadrature"] == 8388608, "Hand contrast")
    observations = {}
    for level, run in data["runs"].items():
        meta = report["observations"][level]
        check(
            meta["manifest_sha256"] == run["manifest_sha256"]
            and meta["receiver"] == run["receiver"],
            "Different aperture",
        )
        observations[level] = [verify(run, meta, i) for i in (1, 2)]
    return dict(
        input_sha256=SHA,
        grid_denominator=GRID,
        phase_half_width="0.008273 / duty",
        endpoint_fraction="99999/100000",
        end_direction="(15999999,8000)/16000001",
        observations=observations,
    )


if __name__ == "__main__":
    print(json.dumps(result(), indent=2))
