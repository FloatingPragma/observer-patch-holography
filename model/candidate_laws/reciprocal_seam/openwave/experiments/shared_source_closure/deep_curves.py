"""Test a constant deep-profile normalization at every eligible SPARC radius."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations

from ..modular_shell_response import rings

# One (km/s)^2 per kpc, expressed in m/s^2 at the catalogue distance convention.
ACCELERATION = Q(10**6) / Q("3.085677581491367e19")
DEEP = Q("1.2e-11")


def a0_bounds(row, sigma):
    """Invert V²=b+sqrt(a0*r*b) with nonnegative source and speed."""
    r, v, error, b = row
    v_min, v_max = max(0, v-sigma*error), v+sigma*error
    low, high = max(0, v_min**2-b), v_max**2-b
    if high < 0:
        return None
    return low**2 / (r*b), high**2 / (r*b)


def shape_witness(rows, sigma):
    """Find two speed intervals outside every nonnegative mixture of b and sqrt(r*b)."""
    intervals = []
    for radius, speed, error, baryons in rows:
        low = max(0, speed - sigma*error)**2
        high = (speed + sigma*error)**2
        intervals.append((radius, baryons, low, high))
    for (r1, b1, low1, high1), (r2, b2, low2, high2) in combinations(intervals, 2):
        # Compare to both endpoints of the allowed squared-speed ratio.
        # All factors are nonnegative, so squaring the second comparison is exact.
        if high2*b1 < low1*b2 and high2**2*r1*b1 < low1**2*r2*b2:
            return dict(radii_kpc=[str(r1), str(r2)], outer_speed="below_both_profiles")
        if low2*b1 > high1*b2 and low2**2*r1*b1 > high1**2*r2*b2:
            return dict(radii_kpc=[str(r1), str(r2)], outer_speed="above_both_profiles")
    return None


def all_curves():
    _, data = rings.catalogue(all_galaxies=True)
    _, quality = rings.catalogue()
    categories = Counter()
    tests = {k: Counter() for k in (1, 3, 5)}
    shape_exclusions = {k: {} for k in tests}
    most_separated = {k: (Q(0), None) for k in tests}
    common = {k: [None, None, 0] for k in tests}
    galaxies = []
    for name, rows in sorted(data.items()):
        eligible = [x for x in sorted(rows) if x[0] > 0 and x[2] >= 0 and 0 < ACCELERATION*x[3]/x[0] < DEEP]
        if name not in quality:
            category = "quality_or_inclination"
        elif not eligible:
            category = "no_deep_rings"
        elif len(eligible) == 1:
            category = "one_deep_ring"
        else:
            category = "multiple_deep_rings"
        categories[category] += 1
        panel = dict(name=name, catalogue_rings=len(rows), deep_rings=len(eligible), selection=category)
        galaxies.append(panel)
        if category not in ("one_deep_ring", "multiple_deep_rings"):
            continue
        verdicts = {}
        for k, tally in tests.items():
            within = [(row[0], a0_bounds(row, k)) for row in eligible]
            failed = [r for r, bounds in within if bounds is None]
            valid = [(r, bounds) for r, bounds in within if bounds is not None]
            # Each radius supplies a closed allowed interval. Their intersection
            # exists precisely when the largest lower end is below the smallest upper end.
            lo = max(valid, key=lambda pair: pair[1][0]) if valid else None
            hi = min(valid, key=lambda pair: pair[1][1]) if valid else None
            verdict = "baryons_above_speed" if failed else (
                "disjoint_intervals" if lo[1][0] > hi[1][1] else "compatible")
            common[k][2] += len(failed)
            if valid:
                common[k][0] = max(lo[1][0], common[k][0] or 0)
                old_high = common[k][1]
                common[k][1] = hi[1][1] if old_high is None else min(old_high, hi[1][1])
            if category == "multiple_deep_rings":
                tally[verdict] += 1
                witness = shape_witness(eligible, k)
                if witness is not None:
                    shape_exclusions[k][name] = witness
            verdicts[str(k)] = verdict
            if verdict == "disjoint_intervals":
                gap = lo[1][0]-hi[1][1]
                if gap > most_separated[k][0]:
                    most_separated[k] = gap, dict(
                        galaxy=name, lower_radius_kpc=str(lo[0]), upper_radius_kpc=str(hi[0]),
                        high_required_minimum_scaled=str(lo[1][0]), low_allowed_maximum_scaled=str(hi[1][1]),
                        high_required_minimum_m_s2=float(lo[1][0]*ACCELERATION),
                        low_allowed_maximum_m_s2=float(hi[1][1]*ACCELERATION))
        panel["one_normalization_for_all_deep_rings"] = verdicts
    survey = {}
    for k, tally in tests.items():
        low, high, empty = common[k]
        survey[str(k)] = dict(multiring_galaxies=dict(sorted(tally.items())),
                              strongest_disjoint_pair=most_separated[k][1],
                              pairs_excluding_all_common_scales=shape_exclusions[k],
                              rings_with_baryons_above_upper_speed=empty,
                              common_a0_possible=empty == 0 and low <= high,
                              catalogue_maximum_lower_m_s2=float(low*ACCELERATION),
                              catalogue_minimum_upper_m_s2=float(high*ACCELERATION))
    return dict(
        catalogue_galaxies=len(data), catalogue_rings=sum(map(len, data.values())),
        eligible_rings=sum(row["deep_rings"] for row in galaxies if row["name"] in quality),
        baryonic_acceleration_max_m_s2=float(DEEP), selection_counts=dict(sorted(categories.items())),
        sigma_checks=survey, galaxies=galaxies)
