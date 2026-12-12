"""Survey all optical menus and enclose both volume-control masses in rationals."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from math import comb
from pathlib import Path

from ..star_source.chart import manifest, require

HERE = Path(__file__).resolve().parent
OWL = HERE.parents[1]
SOURCE = OWL / "row_26/operational_coarea/consensus_code/measurements.json"
SURVEY = OWL / "row_26/shell_mass/readings.json"
CONTROLS = "6afddd21bfa500452a63ad0fcee331a1dcaf0b09593bd41bb823db52482b4b35"


def area(panel, menu):
    # Assign each named angular sector the face first observed when
    # that sector is a singleton. Two sectors can report the same face.
    masks = panel["optical"]["masks"]
    peers = panel["priority"]
    require([m["closed"] for m in masks] == peers, "Changed mask order")
    indexes = [
        m["native_corners"].index(m["face"])
        if k == 0
        else next(
            j
            for j, f in enumerate(m["native_corners"])
            if m["native_corners"].count(f) == 1
        )
        for k, m in enumerate(masks)
    ]
    require(len(set(indexes)) == 3, "Sector labels")
    out = []
    for m in masks:
        seen = {m["native_corners"][indexes[j]] for j in range(3) if menu & 2**j}
        # Two independent signed readings give 1/9 or 1/18 in absolute value.
        a, b = [F(2, abs(v)) for v in m["receipts"]]
        require(a == b == m["area_in_pilot_units"], "Probe disagreement")
        # The distinct incident areas total three, also by the six-corner rule.
        value = sum(a if f == m["face"] else m["total_incident_area"] - a for f in seen)
        require(
            value == sum(m["native_corners"].count(f) for f in seen), "Corner control"
        )
        out.append(F(value))
    return out


def stock(panel):
    pilot = panel["stock_transfer"]
    result = {}
    for sign in [-1, 0, 1]:
        n = pilot["baseline_per_letter"]
        u = [n + sign * j for j in pilot["B"]]
        v = [n + sign * j for j in pilot["C"]]
        counts = [u[0] * sum(v), sum(u) * sum(v), sum(u) * sum(v)]
        source = pilot["runs"][sign + 1]
        require(counts == source["accepted"], "Herald mismatch")
        rates = [F(a, sum(counts)) for a in counts]
        require(rates[0] == F(source["conditional_fraction"]), "Fraction mismatch")
        result[sign] = (rates, F(source["regional_energy"]))
    return result


def menus(panel):
    bank = stock(panel)
    xm, em = bank[-1]
    xp, ep = bank[1]
    dx = xp[0] - xm[0]
    require((ep - em) / dx == F(965, 84), "Independent calibration")
    slopes = {}
    rows = []
    for menu in range(8):
        areas = area(panel, menu)
        span = [
            sum(a * p for a, p in zip(areas, bank[j][0], strict=True))
            for j in [-1, 0, 1]
        ]
        slopes[menu] = (span[0] - span[2]) / dx
        require(slopes[menu] == (areas[1] + areas[2]) / 2 - areas[0], "Held reading")
        rows.append(
            dict(
                sectors="".join(c for i, c in enumerate("YBC") if menu & 2**i),
                values=list(map(int, areas)),
                observed_means=list(map(str, span)),
                deficit_slope=str(slopes[menu]),
            )
        )
    nested = [(a, b) for a in slopes for b in slopes if a & b == a]
    require(
        len(nested) == 27
        and slopes[1] == slopes[6] == max(slopes.values()) == 1
        and slopes[7] == 0,
        "Aperture bound",
    )
    # Upper bound for every outer menu, including mixtures independent of the mask.
    gap = min(2 * slopes[a] - slopes[b] for a, b in nested if slopes[a] > 0)
    require(gap == 1, "Dilation gap")
    return dict(
        center=panel["center"],
        priority=panel["priority"],
        delta_probability=str(dx),
        regional_energy_change=str(ep - em),
        menus=rows,
        nested_including_repeats=len(nested),
        positive_inner_pairs=sum(slopes[a] > 0 for a, b in nested),
        minimum_twice_inner_minus_outer=str(gap),
        isotropic=sum(slopes[2**i] for i in range(3)) / 3,
    )


def atan(q):
    terms = [F((-1) ** j, (2 * j + 1) * q ** (2 * j + 1)) for j in range(23)]
    return sum(terms[:-1]), sum(terms)


def constants():
    # Machin's identity and log(5/4) = 2 atanh(1/9).
    a, b = atan(5)
    c, d = atan(239)
    log_lo = sum(F(2, (2 * j + 1) * 9 ** (2 * j + 1)) for j in range(14))
    return (16 * a - 4 * d, 16 * b - 4 * c), (log_lo, log_lo + F(2, 9**29) * F(81, 80))


PI, LN = constants()


def volume(m, terms=8):
    """4 pi times the integral of r² / sqrt(1 - 2m/r), 12 through 15."""
    require(0 <= m <= 1, "Uncontrolled compactness")
    v = [F(0), F(0)]
    for i in range(terms):
        power = 3 - i
        factor = F(comb(2 * i, i), 4**i) * (2 * m) ** i
        for j in range(2):
            integral = (F(15) ** power - F(12) ** power) / power if power else LN[j]
            v[j] += factor * integral
    x = m / 6
    v[1] += F(15**3 - 12**3, 3) * x**terms / (1 - x)
    return [4 * pi * z for pi, z in zip(PI, v, strict=True)]


def invert(target, allowance, iterations=35):
    # The upper envelope bounds what a small mass could produce and
    # the lower envelope bounds what a large mass must produce.
    result = []
    for side, threshold in [(1, target - allowance), (0, target + allowance)]:
        a, b = F(0), F(1)
        require(volume(a)[side] < threshold < volume(b)[side], "Unbracketed volume")
        for _ in range(iterations):
            mid = (a + b) / 2
            if volume(mid)[side] < threshold:
                a = mid
            else:
                b = mid
        result.append(a if side else b)
    return result


def controlled_shell():
    raw = SURVEY.read_bytes()
    require(sha256(raw).hexdigest() == CONTROLS, "Control changed")
    s = json.loads(raw, parse_float=F)["geometric_control"]
    require(s["independent_shell_radii"] == [12, 15], "Radial cut")
    allowance = F(1, 100000)
    forecasts = [invert(row["exterior_shell_volume"], allowance) for row in s["cases"]]
    require(forecasts[0][1] < forecasts[1][0], "Unresolved volume")
    r = s["held_radius_for_release"]
    out = []
    for row, (a, b) in zip(s["cases"], forecasts, strict=True):
        acc = [-(m - s["reference_mass"]) / r**2 for m in [b, a]]
        require(
            a <= row["mass_length"] <= b
            and acc[0] <= row["held_acceleration_change"] <= acc[1],
            "Independent control missed",
        )
        out.append(
            dict(
                source=row["construction"],
                volume=str(row["exterior_shell_volume"]),
                mass_bracket=[str(a), str(b)],
                mass_decimal=[float(a), float(b)],
                acceleration_change_at_20=list(map(float, acc)),
            )
        )
    return dict(volume_allowance=str(allowance), binomial_terms=8, cases=out)


def run():
    observed = json.loads(SOURCE.read_bytes())
    require(observed["release"] == manifest()["release"], "Different source")
    panels = [menus(p) for p in observed["panels"]]
    require(
        len(panels) == 4 and all(p["menus"] == panels[0]["menus"] for p in panels),
        "Rotations or transfer failed",
    )
    for p in panels:
        p["isotropic"] = str(p["isotropic"])
    return dict(
        release=observed["release"],
        manifests=observed["manifests"],
        journals=observed["journals"],
        shell_sha256=CONTROLS,
        panels=panels,
        shell=controlled_shell(),
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    data = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    if cli.parse_args().verify:
        require(data == (HERE / "survey.json").read_text(), "Survey differs")
        print(
            "Verified 32 sector menus, 108 nested comparisons and two shell brackets."
        )
    else:
        print(data, end="")
