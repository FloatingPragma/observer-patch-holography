"""Finite controls for spatial mass, pressure and separately timed releases."""

from fractions import Fraction as Q
from hashlib import sha256
from itertools import pairwise
import json
from pathlib import Path

from ...gravity_submissions.radar_release.experiment import (
    DIGEST,
    INPUT,
    bounds,
    iv,
    station,
)

HERE = Path(__file__).resolve().parent
RELEASES = HERE.parent / "shared_source_closure" / "gravity-chain.json"
STRIPS = (0, 2, 4, 6, 8, 10, 12, 14, 32)


def require(test, reason):
    if not test:
        raise ValueError(reason)


def mass_window(stations):
    """Infer spatial mass only. Reuse the surveyed strips, no release appointments."""
    points = {row["station"]: station(row) for row in stations}
    points[0] = iv.mpf(0), iv.mpf(1), iv.mpf(8)
    intervals = []
    for first, last in pairwise(STRIPS):
        x, k, r = points[first]
        y, h, s = points[last]
        require(y.a > x.b and s.a > r.b and min(k.a, h.a) > 0, "Unresolved strip")
        # The lapse on a strip is bounded by its endpoint values in this control.
        thickness = (y - x) * iv.mpf([min(k.a, h.a), max(k.b, h.b)])
        intervals.append(iv.mpf([r.a, s.b]) * (1 - ((s - r) / thickness) ** 2) / 2)
    lo, hi = max(m.a for m in intervals), min(m.b for m in intervals)
    require(lo <= hi, "No constant exterior mass length on the measured strips")
    return tuple(Q(str(z)) for z in bounds(iv.mpf([lo, hi])))


def excursion(mass, radius, age):
    """Enclose the end position by bounding |r''| up to the first strip exit."""
    lo, hi = mass
    require(lo <= hi and radius > 0 and age > 0, "Invalid release")
    top = max(abs(lo), abs(hi))
    margin = 2 * top * age**2 / radius**2
    require(margin < radius / 2, "A first exit at r/2 could not be excluded")
    # Once the half-radius strip applies the same bound keeps all paths
    # inside the narrower strip r0 ± margin. This also handles the blank.
    displacements = [
        -m * age**2 / (2 * r**2)
        for m in (lo, hi)
        for r in (radius - margin, radius + margin)
    ]
    return radius + min(displacements), radius + max(displacements)


def dust():
    """Spatial observations and released-clock observations have separate receipts."""
    raw = INPUT.read_bytes()
    require(sha256(raw).hexdigest() == DIGEST, "Changed spherical survey")
    survey = json.loads(raw)
    require(
        survey["inner_areal_radius_standard"] == 8 and survey["clock_bin"] == 2**-20,
        "Different surveyed units",
    )
    forecasts = {
        name: mass_window(panel["records"]) for name, panel in survey["arms"].items()
    }
    require(
        forecasts["blank"][0]
        <= 0
        <= forecasts["blank"][1]
        < forecasts["ordinary"][0]
        < forecasts["ordinary"][1]
        < forecasts["held"][0],
        "The calibration cannot resolve the three sources",
    )

    raw_releases = RELEASES.read_bytes()
    held = json.loads(raw_releases)["spherical_dust_control"]
    tick = Q(held["radius_tick"])
    tests = []
    for name, appointments in held["panels"].items():
        for item in appointments:
            radius = Q(item["radius"])
            for v in item["records"]:
                age = Q(v["proper_time"])
                expected = {}
                for calibration, mass in forecasts.items():
                    low, high = excursion(mass, radius, age)
                    # Include half a readout tick on each end.
                    expected[calibration] = (
                        int(-((-low / tick + Q(1, 2)) // 1)),
                        int((high / tick + Q(1, 2)) // 1),
                    )
                actual = v["radius_ticks"]
                fits = [k for k, (a, b) in expected.items() if a <= actual <= b]
                require(
                    fits == [name],
                    "Endpoint ambiguous or inconsistent with its own calibration",
                )
                tests.append(
                    dict(
                        arm=name,
                        radius=int(radius),
                        age=str(age),
                        ticks=actual,
                        forecast_ticks=expected[name],
                    )
                )
    require(len(tests) == 18, "Missing exterior trials")
    # A changed boundary moment can give an ultrastatic lapse on the
    # same spatial metric. That predicts the start radius at every age.
    excludes_static = sum(
        not lo <= Q(t["radius"]) / tick <= hi
        for t in tests
        for lo, hi in [t["forecast_ticks"]]
    )
    require(excludes_static == 12, "Lost sensitivity to the boundary stress")
    return dict(
        survey_sha256=DIGEST,
        releases_sha256=sha256(raw_releases).hexdigest(),
        mass_lengths={k: list(map(str, v)) for k, v in forecasts.items()},
        excluded_wrong_arms=2 * len(tests),
        excludes_zero_release=excludes_static,
        radius_tick=str(tick),
        endpoints=tests,
    )


def signal(r, atoms):
    """Use s/(4πη) so atom weights are mass lengths and π cancels."""
    return sum((m * max(r * r - d * d, 0) / r for d, m in atoms), Q(0))


def ring(a, b, first, last):
    require(0 < a < b, "Distinct positive radii required")
    return (b * last - a * first) / (b * b - a * a)


def profiles():
    compact = [(Q(1, 2), Q(1, 6)), (Q(1), Q(1, 12))]
    extended = compact + [(Q(3), Q(1, 4)), (Q(5), Q(1, 3))]
    # Equal increments of alternating sign are insufficient. Cancel
    # both radial moments with three distinct shells instead.
    compensated = [(Q(1), Q(5)), (Q(2), Q(-8)), (Q(3), Q(3))]
    arms = {
        "compact": compact,
        "extended": extended,
        "compensated": compensated,
        "reversed": [(d, -m) for d, m in compact],
    }
    radii = list(map(Q, (2, 4, 6, 8)))
    summaries = {}
    for name, atoms in arms.items():
        s = [signal(r, atoms) for r in radii]
        inferred = [
            ring(a, b, sa, sb)
            for (a, b), (sa, sb) in zip(pairwise(radii), pairwise(s), strict=True)
        ]
        for (a, b), measured in zip(pairwise(radii), inferred, strict=True):
            independent = sum(
                m if d <= a else m * (b * b - d * d) / (b * b - a * a) if d < b else 0
                for d, m in atoms
            )
            require(independent == measured, "Shell transfer changed")
        summaries[name] = dict(
            signal_over_4pi_eta=list(map(str, s)),
            inferred_lengths=list(map(str, inferred)),
        )
    require(
        summaries["compact"]["inferred_lengths"] == ["1/4"] * 3
        and summaries["reversed"]["inferred_lengths"] == ["-1/4"] * 3
        and summaries["compensated"]["inferred_lengths"][-2:] == ["0", "0"]
        and summaries["extended"]["inferred_lengths"][-1] == "5/6",
        "Wrong controls",
    )
    return dict(radii=list(map(int, radii)), profiles=summaries)
