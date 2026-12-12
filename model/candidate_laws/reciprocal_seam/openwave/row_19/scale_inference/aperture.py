"""Test the proper-aperture response required by galaxy motion, in natural units."""

import argparse
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import accumulate
import json
from math import log, pi
from pathlib import Path
from runpy import run_path

from ...experiments.modular_shell_response import rings

HERE = Path(__file__).resolve().parent
GUARD = HERE.parent / "active_profile" / "receipt.json"
GUARD_DIGEST = "98368ed2f9f9e41cf82eec3cad06ba6a564eaaf8be56a97847e987ad3ffabc54"
TABLES = {
    "table1.dat": "86771a7f9f7af768ba7932dc57c6a9d81de16a287d98f4cd49bd2b4fb2a42c5c",
    "table2.dat": "7d027e515441c6b4ebbf6aadee0327e6ad81156c4e8b151af2f6d62cb44c3962",
}
C = Q("299792.458")  # km/s
KPC = Q("3.085677581491367e19")  # m
LP = Q("1.616255e-35")  # m, level202_screen/discrete_spherical_refinement.py
DEEP = Q("1.2e-11")


def guard():
    raw = GUARD.read_bytes()
    if sha256(raw).hexdigest() != GUARD_DIGEST:
        raise ValueError("The reference guard acquisition changed")
    source = json.loads(raw)
    panels = [source["level202_both_cuts"], *source["level2_prepared"]]
    for panel in panels:
        law = {Q(k): Q(n, 132) for k, n in panel["sector_residual"].items()}
        if law != {Q(-1, 4): Q(1, 33), 0: Q(31, 33), Q(1, 4): Q(1, 33)}:
            raise ValueError("Different sector contrast")
    # E[u S] maximized by the sign of S, with zero conditional mean on ties.
    dist = {0: Q(1)}
    settings = []
    for row in source["composition"]:
        updated = Counter()
        for prior, p in dist.items():
            for price, q in law.items():
                updated[prior + price] += p*q
        dist = updated
        v = sum(z*z*p for z, p in dist.items())
        j = sum(abs(z)*p for z, p in dist.items())
        f = 1 - dist.get(0, 0)
        n = row["independent_panels"]
        if (j != Q(row["one_bit_slope_bits"]) or v != Q(n, 264)
                or 16*v != Q(2*n, 33) or j*j > f*v):
            raise ArithmeticError("Independent panel composition disagrees")
        settings.append(dict(panels=n, single_verdict_information=str(f),
                             signed_slope_bits=str(j), variance_bits2=str(v)))
    return dict(release=source["release"], manifest_sha256=source["manifest_sha256"],
                receiver=[p["home"] for p in panels], receipt_sha256=GUARD_DIGEST,
                product_checks=settings)


def bands(rows, errors):
    """Return ordered (radius, lower mass length, upper mass length) in kpc."""
    grouped = {}
    for r, v, err, baryons in rows:
        if r <= 0 or err < 0 or not 0 < 10**6*baryons/(KPC*r) < DEEP:
            continue
        lo = r * max(0, max(0, v-errors*err)**2 - baryons) / C**2
        hi = r * ((v+errors*err)**2 - baryons) / C**2
        previous = grouped.get(r, (lo, hi))
        grouped[r] = max(lo, previous[0]), min(hi, previous[1])
    return [(r, *grouped[r]) for r in sorted(grouped)]


def fraction_boxes(series):
    """Infima and suprema of f_R from monotone masses at arbitrary radii."""
    radius, lower, upper = zip(*series, strict=True)
    prefix = list(accumulate(lower, max))
    suffix = list(accumulate(reversed(upper), min))[::-1]
    if any(a > b for a, b in zip(prefix, suffix, strict=True)):
        return None
    low = high = previous_r = previous_m = Q(0)
    out = []
    for r, m, cap in zip(radius, prefix, suffix, strict=True):
        step = r*r - previous_r**2
        low += previous_m * step
        high += cap * step
        out.append((r, low/r**3, high/r**3))
        previous_m, previous_r = m, r
    return out


def needed(mu_kpc):
    """At twice the observed radius, necessary information for the signed guard."""
    return 9*pi/log(2) * float(mu_kpc * KPC / LP)**2


def pretty(q):
    return float(format(float(q), ".11g"))


def survey():
    folder, sample = rings.catalogue()
    for file, digest in TABLES.items():
        if sha256((folder / file).read_bytes()).hexdigest() != digest:
            raise ValueError("Different SPARC catalogue")
    tests = []
    for errors in (1, 3, 5):
        counts = Counter()
        thresholds, inconsistent = [], []
        for name, rows in sorted(sample.items()):
            selected = bands(rows, errors)
            if not selected:
                counts["without_deep_rings"] += 1
                continue
            counts["deep_rings"] += len(selected)
            boxes = fraction_boxes(selected)
            if boxes is None:
                inconsistent.append(name)
                continue
            counts["consistent"] += 1
            mu = max(m for _, m, _ in selected)
            if mu > 0:
                thresholds.append(needed(mu))
                counts["positive_required"] += 1
        tests.append(dict(quoted_errors=errors, **counts, inconsistent=inconsistent,
                          least_information_among_positive_cases=pretty(min(thresholds))))
    selected = bands(sample["NGC3198"], 1)
    boxes = fraction_boxes(selected)
    if not boxes or len(boxes) != 14:
        raise ValueError("NGC3198 selection changed")
    # An independent single-ring evaluation of the two-radius inequality.
    r, mu, _ = next(row for row in selected if row[0] == Q("22.12"))
    if mu != r * (151**2 - Q("5866.0632")) / C**2:
        raise ArithmeticError("NGC3198 velocity convention changed")
    outer, lower, _ = boxes[-1]
    info_floor = 16*pi/log(2) * float(outer*lower*KPC/LP)**2
    # Liberal budget control. Allow this one comparison the whole screen.
    screen = folder.parents[1] / "level202_screen/discrete_spherical_refinement.py"
    screen_hash = sha256(screen.read_bytes()).hexdigest()
    if screen_hash != "0d2647c7614ffd88dc4b6eb29e287cfa3f5db2e6362e10c72704a5ad317eca78":
        raise ValueError("Different screen calibration")
    capacity = run_path(str(screen))["report"]()["level202"]
    budget = float(capacity["area_lP2"])/4
    local = pi*float(outer*KPC/LP)**2
    return dict(sparc_sha256=TABLES, planck_length_m=pretty(LP),
                screen_sha256=screen_hash, whole_screen_entropy_nats=pretty(budget),
                quality_and_inclination_galaxies=len(sample), sample_checks=tests,
                ngc3198=dict(single_ring_kpc=pretty(r), minimum_mass_length_m=pretty(mu*KPC),
                             minimum_fraction_at_twice_radius=pretty(3*mu/(8*r)),
                             minimum_information_at_twice_radius=pretty(needed(mu)),
                             minimum_information_at_last_ring=pretty(info_floor),
                             with_whole_screen_budget=pretty(info_floor*local/budget),
                             allowed_fractions_one_error=[dict(kpc=pretty(a), low=pretty(b),
                                                             high=pretty(c)) for a, b, c in boxes]))


def report():
    return dict(guard=guard(), **survey())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    text = json.dumps(report(), indent=2, allow_nan=False) + "\n"
    if parser.parse_args().verify:
        if text != (HERE / "readings.json").read_text():
            raise ValueError("The aperture calculation differs from its receipt")
        print("Verified the guard scores and the SPARC aperture bounds.")
    else:
        print(text, end="")
