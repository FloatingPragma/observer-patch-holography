"""Adaptive signed-transfer tests at every archived v5 level."""

import argparse
import json
from collections import Counter, defaultdict
from itertools import product
from math import log, sqrt

from model.candidate_laws.reciprocal_seam_v5.cloud import archive

from .scan import HERE, LOAD, PIN, Q

ALPHA = 0.01
CAP = 32


def enabled(a, b):
    gap = abs(LOAD[a] - LOAD[b])
    return gap == 2 or (gap == 1 and Q[a] != Q[b])


def ratio(a, b):
    return round(log(a / b), 12) if min(a, b) > 0 else None


def boundary(n, rho, alpha):
    """Normal mixture of the signed, centered Hoeffding processes."""
    return sqrt((rho + n) * (2 * log(1 / alpha) + log(1 + n / rho)))


def test(no, yes, rho):
    n = no + yes
    w = boundary(n, rho, ALPHA / (len(archive.ORDER) * CAP))
    return {
        "zeros": no,
        "ones": yes,
        "imbalance": yes - no,
        "signed_bound": round(w, 8),
        "compatible": abs(yes - no) <= w,
        "log_odds": ratio(no, yes),
        "fair_log_tolerance": ratio(n + w, n - w),
        "rate_interval": [
            round(max(0, (yes - w / 2) / n), 12),
            round(min(1, (yes + w / 2) / n), 12),
        ]
        if n
        else [0, 1],
    }


def slopes(tested, total):
    no, yes = tested["zeros"], tested["ones"]
    n = no + yes
    a = ratio(total - yes, no)
    slope = ratio(total - yes, yes)
    if n and no and yes:
        assert abs(slope - a - tested["log_odds"]) < 2e-12
    expected = ratio(2 * total - n, n)
    return {
        "active": total,
        "H_slope": slope,
        "a_zero": a,
        "from_precomparison_only": expected,
        "forecast_minus_observed": round(expected - slope, 12)
        if expected is not None and slope is not None
        else None,
    }


def analyse(level):
    """Selections depend on rank and incoming labels. Outcomes enter only the final counts."""
    cohorts = defaultdict(lambda: [0, 0])
    strata = Counter()
    panels = Counter()
    strict, ties = 0, 0
    for kind, a, b, x, y, e, lo, hi in level["receipts"]:
        assert 0 <= a < 7 and 0 <= b < 7 and 0 <= x < 7 and 0 <= y < 7
        assert (
            e == Q[x] - Q[a] == Q[b] - Q[y] and LOAD[x] + LOAD[y] == LOAD[a] + LOAD[b]
        )
        assert e == 0 or enabled(a, b)
        gap = abs(LOAD[a] - LOAD[b])
        strict += int(gap == 2) * (lo + hi)
        ties += int(gap == 1) * (lo + hi)
        for phase, num in (("depth_1to4", lo), ("depth_5plus", hi)):
            strata[phase] += num
            panels[(LOAD[a], LOAD[b], Q[a], Q[b], e)] += num
            if gap:
                cohorts["control_all_unequal_loads"][int(e != 0)] += num
            if enabled(a, b):
                for tag in (
                    "enabled",
                    phase,
                    "strict" if gap == 2 else "eligible_tie",
                    "first_charge_higher" if Q[a] > Q[b] else "first_charge_lower",
                    f"labels_{a}_{b}",
                ):
                    cohorts[tag][int(e != 0)] += num
            elif gap:
                assert e == 0 and kind in ("tie_stay", "tie_exchange")
                cohorts["equal_charge_motion"][int(x != a)] += num
    for a, b in product(range(7), repeat=2):
        if enabled(a, b):
            cohorts[f"labels_{a}_{b}"]
    assert sum(strata.values()) == level["active"]
    assert (
        len(cohorts) <= CAP
        and sum(cohorts["enabled"]) + sum(cohorts["equal_charge_motion"])
        == strict + ties
    )
    rho = max(1, level["owners"] / 64)
    checked = {tag: test(*counts, rho) for tag, counts in sorted(cohorts.items())}
    main = checked["enabled"]
    result = {
        "name": level["name"],
        "manifest_sha256": level["manifest_sha256"],
        "seed": level["seed"],
        "shot": level["shot"],
        "abstained": level["abstain"],
        "rho": rho,
        "enabled": main,
        "derivatives": slopes(main, level["active"]),
        "by_depth": {tag: slopes(checked[tag], n) for tag, n in sorted(strata.items())},
        "controls": {
            tag: checked[tag]
            for tag in ("control_all_unequal_loads", "equal_charge_motion")
        },
        "predictable_tests": {
            tag: row
            for tag, row in checked.items()
            if tag
            not in ("enabled", "control_all_unequal_loads", "equal_charge_motion")
        },
        "by_load_charge_and_field": [[*k, n] for k, n in sorted(panels.items()) if n],
    }
    return result


def study():
    raw = json.loads((HERE / "scan.json").read_text())
    plan = archive.read_verified("inputs.json", archive.INPUTS)
    campaign = archive.read_verified("campaign.json", PIN)
    assert raw["campaign_sha256"] == PIN and raw["plan_sha256"] == archive.INPUTS
    assert [x["name"] for x in raw["levels"]] == archive.ORDER
    results = []
    for row in raw["levels"]:
        name = row["name"]
        digest = campaign["runs"][name]["sha256"]
        assert row["manifest_sha256"] == digest
        manifest = archive.read_verified(name + "/manifest.json", digest)
        archive.check(name, manifest, plan)
        summary = manifest["summary"]
        assert (
            row["owners"] == manifest["reporting_owners"]
            and row["active"] + row["abstain"] == summary["offers"]
        )
        hist = Counter()
        for tag, *_, lo, hi in row["receipts"]:
            hist[tag] += lo + hi
        hist["abstain"] = row["abstain"]
        assert hist == Counter(summary["group_counts"])
        assert (
            row["sum_squared_flux"]
            == summary["price_times_18"]
            == sum(e * e * (lo + hi) for *_, e, lo, hi in row["receipts"])
        )
        results.append(analyse(row))
    return {
        "job": archive.JOB,
        "campaign_sha256": PIN,
        "family_alpha": ALPHA,
        "maximum_tests": len(archive.ORDER) * CAP,
        "levels": results,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = study()
    dest = HERE / "balance.json"
    if args.write:
        dest.write_text(json.dumps(data, indent=2) + "\n")
    else:
        assert json.loads(dest.read_text()) == data
    for level in data["levels"]:
        print(
            level["name"],
            level["enabled"],
            level["derivatives"],
            level["controls"]["control_all_unequal_loads"]["compatible"],
        )
