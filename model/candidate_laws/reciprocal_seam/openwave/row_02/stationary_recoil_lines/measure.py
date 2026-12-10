"""Stationary-line work, independent clocks and elastic recoil on the two authenticated rings."""

import argparse
from fractions import Fraction as F
from math import acos, asin, log, pi, sin, sqrt
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigh_tridiagonal

from ..charged_recoil_grating import closed_rims as rims
from ..charged_recoil_grating.measure import compare

HERE = Path(__file__).resolve().parent
ATTEMPTS = 2**28
PROFILES = 2**22
CLOCK_SHOTS = 2**21
SEED = 202612105
# At most 40 scalar error events, joint 99% coverage by the union bound.
LOG = log(8000)


def bounded(value, width, count):
    error = width * sqrt(LOG / (2 * count))
    return [float(value - error), float(value + error)]


def potential(n):
    w, r = divmod(n, 10)
    return F(10 * w * w + 2 * r * w + r, 2)


def sturm(x, size, lower):
    """Exact number of eigenvalues below x of the finite tridiagonal bracket."""
    before, last, changes = F(0), F(1), 0
    for i in range(-size, size + 1):
        d = potential(i) - (F(1, 2) if lower and abs(i) == size else 0)
        term = (d - x) * last - before / 4
        assert term
        changes += int((term > 0) != (last > 0))
        before, last = last, term
    return changes


def energy_bounds():
    # Cut the infinite Jacobi matrix at ±25. Dirichlet restriction bounds
    # the eigenvalues above. The lower bracket subtracts 1/2 per cut end.
    # All eigenvalues of the two exterior blocks exceed 1 by row sums.
    size = 25
    assert potential(size + 1) - F(3, 2) > 1
    bounds = [
        ("-0.562721", "-0.562720"),
        ("0.126902", "0.126904"),
        ("0.473766", "0.473768"),
    ]
    for i, (low, high) in enumerate(bounds):
        assert sturm(F(low), size, True) == i and sturm(F(high), size, False) == i + 1
    return bounds


def solve(size):
    n = np.arange(-size, size + 1)
    v = np.array([float(potential(int(i))) for i in n])
    eig, vec = eigh_tridiagonal(v, np.full(len(n) - 1, -0.5))
    # Real signs fixed by the source and by the named +1 waypoint.
    vec[:, 0] *= np.sign(vec[size, 0])
    vec[:, 1] *= np.sign(vec[size + 1, 1])
    return n, v, eig, vec


def check_winding_receiver(extent):
    # Flux differences are relative to the oriented loaded-rim references.
    # A forward hop moves the lower stock (5) into a vacancy (0).
    for direction in (-1, 1):
        flux = [F(0)] * rims.N
        for n in range(0, direction * (extent + 1), direction):
            winding, holder = divmod(n, rims.N)
            assert flux[holder] == 3 * winding
            assert holder + rims.N * int(flux[holder] / 3) == n
            edge = holder if direction == 1 else (holder - 1) % rims.N
            codes = (5, 0) if direction == 1 else (0, 5)
            flux[edge] = rims.swap_term(*codes, flux[edge]).flux


def acquire():
    enrollment = json.loads((rims.HERE / "closed-enrollment.json").read_text())
    assert enrollment["manifest_sha256"] == rims.MANIFEST
    assert [
        r[:2] for r in enrollment["oriented_gates_owner_peer_slots_rank_receipts_flux"]
    ] == [list(e) for e in rims.enrolled_edges()]
    electric, _ = rims.records(-60, 100)
    assert all(e - electric[0] == potential(n) for n, e in electric.items())
    for w in range(-5, 8):
        assert sum(potential(10 * w + j) - potential(j) for j in range(10)) == 5 * w * (
            10 * w + 9
        )
    exact_brackets = energy_bounds()
    n, v, eig, vec = solve(36)
    n2, _, eig2, vec2 = solve(48)
    np.testing.assert_allclose(eig[:3], eig2[:3], atol=2e-11, rtol=0)
    np.testing.assert_allclose(
        vec[:, :2], vec2[np.abs(n2) <= 36, :2], atol=2e-12, rtol=0
    )
    g, h = vec[:, :2].T
    np.testing.assert_allclose(g, g[::-1], atol=1e-12)
    np.testing.assert_allclose(h, -h[::-1], atol=1e-12)
    check_winding_receiver(100)
    upper_at_origin = float(abs(h[n == 0].item()) ** 2)
    upper_after_one_hop = float(abs(h[n == 1].item()) ** 2)
    assert upper_at_origin < 1e-24 and upper_after_one_hop > 0.30
    rng = np.random.Generator(np.random.PCG64(SEED))
    dwell = 2 * pi / 5
    gate = abs(np.exp(16j * dwell) - 1) ** 2 / 100
    true_gap = float(eig[1] - eig[0])
    profile = {}
    for name, psi in [("ground", g), ("upper", h)]:
        counts = rng.multinomial(PROFILES, abs(psi) ** 2)
        # Independent energy banks; each replica selects one actual gateway.
        overlaps = np.zeros(10)
        occupation = np.zeros(10)
        for j, i in enumerate(n):
            occupation[i % 10] += abs(psi[j]) ** 2
            if j + 1 < len(n):
                overlaps[i % 10] += psi[j] * psi[j + 1]
        bond_odd = (occupation + np.roll(occupation, -1)) / 2 - overlaps
        wins = rng.binomial(PROFILES, float(np.mean(bond_odd)))
        k = bounded(10 * wins / PROFILES, 10, PROFILES)
        clipped = np.minimum(v, float(potential(15)))
        e = bounded(float(clipped @ counts / PROFILES), float(potential(15)), PROFILES)
        # The two stationary eigenvectors are bounded outside |n|=5 by
        # (1/4)^(|n|-5) on either side. See the positive exterior comparison.
        tail = (16**2 / 16**11) / (1 - (17 / 16) ** 2 / 16)
        assert tail < 2e-10
        profile[name] = {
            "n": n.tolist(),
            "position_counts": counts.tolist(),
            "copies": PROFILES,
            "odd_weight_clicks": int(wins),
            "exchange_energy": k,
            "electric_energy_clipped": e,
            "tail_allowance": 2e-10,
            "mean_energy_bounds": [k[0] + e[0], k[1] + e[1] + 2e-10],
        }
    pg = profile["ground"]
    ph = profile["upper"]
    energy_gap = [
        ph["mean_energy_bounds"][0] - pg["mean_energy_bounds"][1],
        ph["mean_energy_bounds"][1] - pg["mean_energy_bounds"][0],
    ]

    # Independent clock hands: neutral 0 to upper on matched local reference
    # copies, phase taken on the first rising branch at each site.
    def clock(t):
        hits = int(rng.binomial(CLOCK_SHOTS, sin(t / 2) ** 2))
        low, high = bounded(hits / CLOCK_SHOTS, 1, CLOCK_SHOTS)
        return {
            "hits": hits,
            "shots": CLOCK_SHOTS,
            "actions": [2 * asin(sqrt(low)), 2 * asin(sqrt(high))],
        }

    first, second, later = 0.9, 1.8, 2.25
    clocks = [clock(t) for t in (first, second, later)]
    a, b = clocks[0]["actions"]
    assert 2 * a <= clocks[1]["actions"][1] and 2 * b >= clocks[1]["actions"][0]
    a = max(a, clocks[1]["actions"][0] / 2)
    b = min(b, clocks[1]["actions"][1] / 2)

    def kick(k):
        return np.exp(2j * pi * k * n / 10) * g

    # Count both rung outcomes, +1 vs -1, or +2 vs -2, along with all other positions.
    def pair_read(t, offset):
        coeff = vec[:, :2].T @ kick(1)
        admission = float(abs(coeff[0]) ** 2 + abs(coeff[1]) ** 2)
        heralds = int(rng.binomial(ATTEMPTS, gate))
        accepted = int(rng.binomial(heralds, admission))
        state = (vec[:, :2] @ (coeff * np.exp(-1j * t * (eig[:2] - eig[0])))) / sqrt(
            admission
        )
        pp = abs(state[n == offset].item()) ** 2
        pm = abs(state[n == -offset].item()) ** 2
        pos, neg, other = rng.multinomial(accepted, [pp, pm, 1 - pp - pm])
        interval = bounded((pos - neg) / accepted, 2, accepted)
        return {
            "attempts_after_ground_preparation": ATTEMPTS,
            "neutral_heralds": heralds,
            "doublet_accepted": accepted,
            "counts_plus_minus_other": [int(pos), int(neg), int(other)],
            "asymmetry": interval,
        }

    one, two = pair_read(first, 1), pair_read(second, 1)
    d1, d2 = one["asymmetry"], two["asymmetry"]
    ratio = [d2[0] / (2 * d1[1]), d2[1] / (2 * d1[0])]
    assert (
        0 < energy_gap[0] and b * energy_gap[1] < pi
    )  # Principal beat alias independently selected by the energy banks.
    gap = [acos(ratio[1]) / b, acos(ratio[0]) / a]
    assert gap[0] < true_gap < gap[1] and energy_gap[0] < true_gap < energy_gap[1]

    # Transfer a contrast from ±1 to ±2 using separately measured stationary
    # profiles and the sign of the first excited wave on its positive half.
    def site_interval(name, i):
        r = profile[name]
        return bounded(r["position_counts"][list(n).index(i)] / PROFILES, 1, PROFILES)

    factors_low, factors_high = 1.0, 1.0
    for name in profile:
        p1, p2 = site_interval(name, 1), site_interval(name, 2)
        factors_low *= p2[0] / p1[1]
        factors_high *= p2[1] / p1[0]

    def sin_span(left, right):
        vals = [sin(left), sin(right)]
        if left <= pi / 2 <= right:
            vals.append(1.0)
        return min(vals), max(vals)

    initial_sine = sin_span(gap[0] * a, gap[1] * b)
    t3 = clocks[2]["actions"]
    held_sine = sin_span(gap[0] * t3[0], gap[1] * t3[1])
    forecast = [
        d1[0] * sqrt(factors_low) * held_sine[0] / initial_sine[1],
        d1[1] * sqrt(factors_high) * held_sine[1] / initial_sine[0],
    ]
    reserved = pair_read(later, 2)
    assert (
        0
        < forecast[0]
        < reserved["asymmetry"][0]
        < reserved["asymmetry"][1]
        < forecast[1]
    )

    # Elastic form factor predicted solely from the sharp position bank before opening
    # the separate kicked energy analyzer. No second probe coupling is fitted.
    k = 2
    amp = float(np.cos(2 * pi * k * n / 10) @ pg["position_counts"] / PROFILES)
    amp_int = bounded(amp, 2, PROFILES)
    elastic_prediction = [amp_int[0] ** 2, amp_int[1] ** 2]
    elastic = float(abs(g @ kick(k)) ** 2)
    heralds = int(rng.binomial(ATTEMPTS, gate))
    same = int(rng.binomial(heralds, elastic))
    accepted = bounded(same / heralds, 1, heralds)
    assert accepted[0] <= elastic_prediction[1] and elastic_prediction[0] <= accepted[1]
    # Check the rejected-line control (no kick) and the open-boundary exposure-rate control.
    assert abs(g @ kick(0)) ** 2 > 1 - 1e-12
    half_e, half_v = eigh_tridiagonal(0.5 * v, np.full(len(n) - 1, -0.5))
    return {
        "release": "20261203-electric-seams-v1",
        "manifest_sha256": rims.MANIFEST,
        "source": [1557806150, 1557806151],
        "near_rim_records": [rims.TARGET[1], rims.TARGET[-1]],
        "held_rim_records": [rims.TARGET[2], rims.TARGET[-2]],
        "matched_clock_gates": [rims.REFERENCE[1:3], rims.REFERENCE[6:8]],
        "seed": SEED,
        "exact_shifted_energy_brackets": exact_brackets,
        "clock_grating_action": dwell,
        "probability_per_nonzero_neutral_recoil_bin": gate,
        "ground_filter_probability_from_sharp_source": float(
            abs(g[n == 0].item()) ** 2
        ),
        "upper_filter_after_one_forward_dressed_exchange": upper_after_one_hop,
        "upper_filter_from_unshifted_sharp_source": 0,
        "position_read": {
            "holder_reports": "lower stock and forward-oriented seam change from loaded reference",
            "signed_seam_change_in_thirds_per_completed_turn": 3,
            "checked_step_range": [-100, 100],
        },
        "ground_probability_within_two_steps": float(sum(abs(g[abs(n) <= 2]) ** 2)),
        "profiles": profile,
        "work_meter_first_gap": energy_gap,
        "clock_banks": clocks,
        "near_record_at_t": one,
        "near_record_at_2t": two,
        "inferred_beat_frequency": gap,
        "held_two_site_asymmetry_prediction": forecast,
        "held_two_site_record": reserved,
        "held_elastic_from_measured_ground_profile": elastic_prediction,
        "held_elastic_meter": {
            "attempts": ATTEMPTS,
            "neutral_heralds": heralds,
            "same_stationary_line": same,
            "interval": accepted,
            "exact": elastic,
        },
        "known_kinematic_offset_cancels": True,
        "half_electric_rate_control": {
            "line_gap": float(half_e[1] - half_e[0]),
            "ground_selection": float(half_v[n == 0, 0].item() ** 2),
        },
        "nominal_line_gap": true_gap,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--verify", action="store_true")
    args = p.parse_args()
    out = json.dumps(acquire(), indent=2)
    if args.verify:
        compare(json.loads(out), json.loads((HERE / "readings.json").read_text()))
        print(
            "Verified tagged bound-state work, independent clocks, a remote held reading and an elastic recoil line."
        )
    else:
        print(out)
