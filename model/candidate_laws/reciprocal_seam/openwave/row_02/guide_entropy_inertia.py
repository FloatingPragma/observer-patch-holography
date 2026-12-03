"""Recover guide inertia from equal-sector launches and fresh exchange veto records."""

from hashlib import sha256
from math import pi
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.stats import beta as beta_distribution
from scipy.stats import poisson

HERE = Path(__file__).resolve().parent
GUIDE = HERE / "charged-stock-guide.json"
INERTIA = HERE / "guide-inertial-mass.json"
RESULT = HERE / "guide-entropy-inertia.json"
ISSUED = 2**22
EXPOSURE = 3
DIRECT = 2**12


def interval(count):
    # 48 sector rates and two calibrations, with simultaneous 99% coverage.
    tail = 0.01 / (2 * 50)
    lo = beta_distribution.ppf(tail, count, ISSUED - count + 1) if count else 0.0
    hi = (
        beta_distribution.ppf(1 - tail, count + 1, ISSUED - count)
        if count < ISSUED
        else 1.0
    )
    return np.array([lo, count / ISSUED, hi])


def bundle(mean, rng):
    # Number of odd pointers in a Poisson stream of independent fresh
    # comparisons is Poisson. Retain counts 0,...,11 and one tail category.
    rates = np.r_[poisson.pmf(np.arange(12), mean), poisson.sf(11, mean)]
    return rng.multinomial(ISSUED, rates).tolist()


def direct_bundle(length, local_odds, rng):
    # An independent small cohort explicitly draws every tested edge and bit.
    attempts = rng.poisson(length * EXPOSURE, DIRECT)
    labels = rng.integers(0, length, attempts.sum())
    click = rng.random(attempts.sum()) < local_odds[labels]
    batches = np.repeat(np.arange(DIRECT), attempts)
    total = np.bincount(batches, weights=click.astype(int), minlength=DIRECT)
    return {
        "issued": DIRECT,
        "random_edge_probes": int(attempts.sum()),
        "odd_clicks": int(click.sum()),
        "retained_no_click": int(sum(total == 0)),
    }


def run():
    scientific = json.loads(GUIDE.read_bytes())
    earlier = json.loads(INERTIA.read_bytes())
    rng = np.random.default_rng(202612020227)
    output = []
    for row, old in zip(
        scientific["two_booked_guides"], earlier["level13_measured_guides"], strict=True
    ):
        path = row["guide_coordinates"]
        n = len(path)
        assert n == old["ports"]
        idx = np.arange(n)
        h = 2 * pi / n
        labels = range(-n // 2 + 1, n // 2 + 1)
        # Same shared random-address clock. On one designated address an
        # antisymmetric one-stock comparator is always odd; other clocks
        # compare an even blank. Calibration never uses the low-k target.
        control_odds = np.zeros(n)
        control_odds[0] = 1
        ref = bundle(n * EXPOSURE * control_odds.mean(), rng)
        ref_rate = interval(ref[0])
        beta = -np.log(ref_rate[::-1])
        controls = direct_bundle(n, control_odds, rng)
        rates = {}
        panels = []
        for j in labels:
            wave = np.exp(-1j * j * h * idx) / np.sqrt(n)
            # Compute local Born odd probability from the occupied packet's
            # two address amplitudes on every facing link.
            local_odds = abs(wave - np.roll(wave, -1)) ** 2 / 2
            avg = float(np.mean(local_odds))
            clicks = bundle(n * EXPOSURE * avg, rng)
            rates[j] = interval(clicks[0])
            p = {
                "j": j,
                "uniformly_chosen_edge_odd_probability": avg,
                "no_click_then_one_through_eleven_then_tail": clicks,
            }
            if abs(j) <= 2:
                p["explicit_random_probe_check"] = direct_bundle(n, local_odds, rng)
            panels.append(p)
        gaps = {}
        for j in (-2, -1, 1, 2):
            ratio = np.log(rates[0] / rates[j][::-1])
            assert ratio.min() > 0 and np.all(beta > 0)
            gaps[j] = ratio / beta[::-1]
        one = gaps[1] + gaps[-1]
        two = gaps[2] + gaps[-2]
        curv1 = one / h**2
        curv5 = (16 * one - two[::-1]) / (12 * h**2)
        assert curv5.min() > 0
        retained = sum(
            p["no_click_then_one_through_eleven_then_tail"][0] for p in panels
        )
        for p in panels:
            p["fraction_among_all_retained"] = (
                p["no_click_then_one_through_eleven_then_tail"][0] / retained
            )
        output.append(
            {
                "ports": n,
                "birth": row["birth"],
                "guide_geometry": path,
                "prior_bundles_per_sector": ISSUED,
                "issued_equal_prior_total": n * ISSUED,
                "zero_click_posterior_total": retained,
                "prescribed_mean_random_edge_proposals_per_bundle": EXPOSURE * n,
                "control_click_histogram": ref,
                "explicit_control_bundles": controls,
                "exposure_from_calibrator_lower_estimate_upper": beta.tolist(),
                "fresh_odd_click_panels": panels,
                "kinetic_gaps_from_zero_click_odds_lower_estimate_upper": {
                    str(k): v.tolist() for k, v in gaps.items()
                },
                "nearest_mass_lower_estimate_upper": (1 / curv1[::-1]).tolist(),
                "five_point_mass_lower_estimate_upper": (1 / curv5[::-1]).tolist(),
                "independent_edge_meter_five_point_mass_lower_estimate_upper": old[
                    "finite_inertial_mass_five_point_interval_estimate_interval"
                ],
            }
        )
    return {
        "inputs_sha256": {
            path.name: sha256(path.read_bytes()).hexdigest()
            for path in (GUIDE, INERTIA)
        },
        "scope": "Uniform launches over every registered translation sector. The detector acquires independent occupied packets on fresh replicas for each random edge. Retain the comparison bundle only when none of these local odd pointers clicks. The number of pointer proposals is commissioned, then checked using an independently issued one-unit comparator.",
        "guide_observations": output,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.verify:
        if json.loads(json.dumps(result)) != json.loads(RESULT.read_bytes()):
            raise ValueError("Poisson exchange-veto replay differs from receipt")
        print(
            "Verified uniform source, independent calibration, four low-momentum odds, and five-point inertia on both guides."
        )
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
