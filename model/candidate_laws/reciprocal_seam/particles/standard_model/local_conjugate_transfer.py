"""Local signed-charge intervention on independent, stationary one-weak-stock ports.

Upper and lower read 0 and -1 on the signed meter, so a change in the
mean number of uppers is a change in observed charge. Conditional on the
recorded original source sign, swapping its stock with the opposite spectator
changes no initial marginal at another guide site. The partner comparison
after free exposure t is a sum of signed changes in its local upper counts.

For original lower the site-r swap-minus-hold mean is C_rs(t), the uniform
word average of z_s(x) z_r(y) with transition probability |U_yx(t)|².
Reversing the original tag negates it. Each whole-slot exchange commutes
with the total number of uppers, so summing over r gives exactly one.
Holding the gateway factorizes the propagator across the cut. Its remote
factor preserves the independent uniform word distribution at all clocks.
Global tag reversal commutes with each bond and pairs the two release
preparations. Every energy measurement of the fixed guide then has the
same distribution on the two signs.
"""

import argparse
import json
from math import log, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import eigh, expm

from .conjugate_release import source_chart
from .quark_channels import ANGLE, sheet


OUT = Path(__file__).with_name("local-conjugate-transfer.json")
CLOCKS = (0, 1, 4, 8, 512, 4096)
READ_CLOCK = 4
ATTEMPTS = 2**18
SEED = 2026120307


def rounded(x):
    return np.asarray(x).round(10).tolist()


def evolution(length, source, gateway_live):
    words = np.arange(2**length)
    upper = (words[:, None] >> np.arange(length)) & 1
    z = 2*upper - 1
    polarization = {t: np.zeros(len(words)) for t in CLOCKS}
    z_source = z[:, source]
    second_numerator = np.zeros(length, dtype=np.int64)
    energy_trace = 0

    # In this all-single weak reference every contrast is zero. 2H sums I-S.
    for count in range(length + 1):
        sector = words[upper.sum(axis=1) == count]
        columns = np.arange(len(sector))
        twice_h = np.zeros((len(sector), len(sector)), dtype=np.int64)
        for left in range(length-1):
            if left == source and not gateway_live:
                continue
            different = upper[sector, left] != upper[sector, left+1]
            dest = sector ^ (different.astype(int) * (3 << left))
            rows = np.searchsorted(sector, dest)
            twice_h[columns, columns] += 1
            twice_h[rows, columns] -= 1
            # Different neighbouring words share exactly one generating edge.
            # Only off-diagonal matrix elements enter a diagonal detector's
            # second time derivative. Each squared (2H)_yx is one here.
            second_numerator += z_source[sector] @ (z[dest]-z[sector])
        assert np.array_equal(twice_h, twice_h.T)
        # Full tag reversal pairs this sector and its complement. Reversed words
        # occur in reverse numeric order; all local exchange matrices intertwine.
        opposite = (2**length-1) ^ sector
        assert np.array_equal(upper[opposite], 1-upper[sector])
        for left in range(length-1):
            if left == source and not gateway_live:
                continue
            mask = (upper[sector,left] != upper[sector,left+1]).astype(int) * (3 << left)
            reverse_mask = (upper[opposite,left] != upper[opposite,left+1]).astype(int) * (3 << left)
            assert np.array_equal((2**length-1) ^ (sector ^ mask), opposite ^ reverse_mask)
        energy_trace += int(np.trace(twice_h))
        h = twice_h * 0.5
        values, vectors = eigh(h)
        for t in CLOCKS:
            if t == 0:
                polarization[t][sector] = z_source[sector]
                continue
            unitary = (vectors * np.exp(-1j*t*values)) @ vectors.T
            transport = abs(unitary)**2
            assert np.max(abs(transport.sum(axis=0)-1)) < 2e-12
            polarization[t][sector] = transport @ z_source[sector]
            if t == READ_CLOCK:
                direct = abs(expm(-1j*t*h))**2 @ z_source[sector]
                assert np.max(abs(direct - polarization[t][sector])) < 3e-12

    second = second_numerator / (2*len(words))
    expected = np.zeros(length)
    expected[source-1:source+1] = [0.5,-0.5]
    if gateway_live:
        expected[source:source+2] += [-0.5,0.5]
    assert np.array_equal(second, expected)
    return upper, polarization, second, energy_trace/(2*len(words))


def cohort(upper, probability, cut, rng):
    enrolled = int(rng.binomial(ATTEMPTS, 0.5))
    counts = rng.multinomial(enrolled, probability)
    by_remote_count = np.bincount(upper[:,cut:].sum(axis=1), weights=counts,
                                  minlength=upper.shape[1]-cut+1).astype(int)
    return {"attempts": ATTEMPTS, "enrolled": enrolled,
            "upper_counts_by_port": (counts @ upper).tolist(),
            "by_number_of_uppers_at_partner": by_remote_count.tolist()}


def experiment(path, live, rng):
    length = len(path)
    cut = length//2
    source = cut-1
    upper, polarization, second, mean_energy = evolution(length, source, live)
    words = np.arange(len(upper))
    z = 2*upper-1
    dim = len(words)
    # Unconditioned reference is uniform: no pre-existing two-site tag correlation.
    assert np.array_equal(z.T@z, dim*np.eye(length, dtype=int))
    out = {"guide_mean_energy_both_enrolled_signs": mean_energy,
           "second_derivative_of_positive_excess_at_zero": second.tolist(),
           "clock_records": [], "simulated_single_trial_censuses_at_clock_4": []}
    for t, a in polarization.items():
        # Conditional on a local upper/lower at release, the complete terminal
        # word probabilities are (1 +/- a_y)/2^length. Holding selects the
        # enrolled sign; swapping with a paid opposite spectator reverses it.
        assert max(abs(a + a[::-1])) < 3e-11
        pplus = np.maximum(1+a,0)/dim
        pminus = np.maximum(1-a,0)/dim
        assert abs(sum(pplus)-1) < 1e-13 and abs(sum(pminus)-1) < 1e-13
        corr = z.T@a/dim
        assert np.max(abs((pplus-pminus)@upper - corr)) < 2e-13
        assert abs(sum(corr)-1) < 2e-12
        # The complete held-partner distribution is uniform, not just its mean.
        if not live or t == 0:
            remote_word = words >> cut
            for p in (pplus, pminus):
                marginal = np.bincount(remote_word, weights=p)
                assert np.max(abs(marginal-1/len(marginal))) < 3e-13
        out["clock_records"].append({"clock": t, "positive_excess_charge_by_port": rounded(corr),
                                     "positive_excess_charge_at_partner": rounded(sum(corr[cut:]))})
        if t != READ_CLOCK:
            continue
        remote_sites = length-cut
        for sign, flip_probs, hold_probs in ((1,pplus,pminus),(-1,pminus,pplus)):
            flipped = cohort(upper, flip_probs, cut, rng)
            held = cohort(upper, hold_probs, cut, rng)
            diff = (np.array(flipped["upper_counts_by_port"])/flipped["enrolled"]
                    - np.array(held["upper_counts_by_port"])/held["enrolled"])
            # Two guides, two gateway settings, two signed comparisons. In each,
            # every port and the normalized total at the partner lie in [0,1].
            comparisons = 2*2*2*(10+1)
            radius = sqrt(log(2*comparisons/0.01)/2
                          * (1/flipped["enrolled"]+1/held["enrolled"]))
            assert max(abs(diff-sign*corr)) <= radius
            assert abs(sum(diff[cut:])-sign*sum(corr[cut:])) <= remote_sites*radius
            out["simulated_single_trial_censuses_at_clock_4"].append({
                "initial_source_tag": "lower" if sign == 1 else "upper",
                "spectator_before_swap": "upper" if sign == 1 else "lower",
                "guide_charge_change_at_loading": sign, "spectator_charge_change": -sign,
                "swap": flipped, "hold_source": held, "observed_excess_charge_by_port": rounded(diff),
                "observed_excess_charge_at_partner": rounded(sum(diff[cut:])),
                "simultaneous_99_port_radius": rounded(radius),
                "simultaneous_99_partner_total_radius": rounded(remote_sites*radius)})
    return out


def run():
    birth, short, guarded, addresses = source_chart()
    spectator, mouth = addresses["positive_colour_route"]
    gates, weights, _, _ = sheet()
    signed_meter = np.tensordot(weights, (gates-gates.transpose(0,2,1).conj())/(2j*np.sin(ANGLE)), axes=1)
    assert np.max(abs(signed_meter[3:,3:] - np.diag([0,-1]))) < 1e-12
    # Two singly occupied ports have no contrast work. For a full exposure
    # π the odd eigenspace acquires phase -1, exactly the complete slot swap.
    swap = np.eye(4)[:,[0,2,1,3]]
    loading_gate = expm(-0.5j*np.pi*(np.eye(4)-swap))
    assert np.max(abs(loading_gate-swap)) < 1e-14
    assert np.array_equal(swap @ np.array([0,1,0,0]), [0,0,1,0])
    assert np.array_equal(swap @ np.array([0,0,1,0]), [0,1,0,0])
    rng = np.random.default_rng(SEED)
    out = {"birth_geometry": birth, "source_mouth": mouth, "paid_spectator_port": spectator,
           "guide_reference": "independent fair upper/lower draws with one weak stock per port",
           "source_enrollment_probability_each_original_tag": 0.5, "charge_upper_lower": [0,-1],
           "signed_excess": "swap minus hold on the same original tag; negative excess reverses every positive entry",
           "seed": SEED, "guides": {}}
    for name, path in (("minimal",short),("guarded",guarded)):
        assert addresses[name][len(path)//2-1] == mouth and spectator not in addresses[name]
        out["guides"][name] = {"station_ports": addresses[name],
                               "gateway_live": experiment(path, True, rng),
                               "gateway_held": experiment(path, False, rng)}
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.verify:
        if result != json.loads(OUT.read_text()):
            raise SystemExit("Local source and partner counts differ from the stored run.")
        print("Verified both signed local interventions, absent initial correlations, held controls and charge conservation.")
    else:
        OUT.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
