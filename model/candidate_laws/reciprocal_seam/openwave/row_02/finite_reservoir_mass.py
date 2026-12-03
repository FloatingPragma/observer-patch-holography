"""Test the entropy reader with a finite exchange reservoir and one conserved tag."""

import argparse
from hashlib import sha256
import json
from math import comb, log, pi, sqrt

import numpy as np
from scipy.optimize import brentq
from scipy.special import gammaln, logit
from scipy.stats import beta

from .compact_thermal_weight import COMPACT, GUIDE, HERE, SOURCE, instruments


OUT = HERE / "finite-reservoir-mass.json"
RESERVOIR_BITS, SHOTS, STEPS = 1024, 1 << 19, 160
METER = np.array([0, 4, 9])
TAIL = .01 / 96


def logshell(k):
    return gammaln(RESERVOIR_BITS + 1) - gammaln(k + 1) - gammaln(RESERVOIR_BITS - k + 1)


def logodds(k, gap):
    return logshell(k) - logshell(k - gap)


def odds(a, b):
    assert a > 0 and b > 0
    return np.array([logit(beta.ppf(TAIL, a, b + 1)), log(a / b), logit(beta.ppf(1 - TAIL, a + 1, b))])


def contacts(shell, energies, rng):
    # Symmetric mode/meter proposal followed by an energy-conserving bath
    # exchange with finitely many available reservoir microstates. The chains
    # start in one word. The acquisition does not draw a Gibbs distribution.
    cells = (energies[:, None] + METER[None, :]).ravel()
    bath = shell - cells
    assert np.all((bath >= 0) & (bath <= RESERVOIR_BITS))
    exact_integer_weights = [comb(RESERVOIR_BITS, int(k)) for k in bath]
    accept = np.array([[min(x, y) / x for y in exact_integer_weights] for x in exact_integer_weights])
    k = len(cells)
    transition = accept / k
    transition[np.diag_indices(k)] += 1 - transition.sum(axis=1)
    stationary = np.array([x / sum(exact_integer_weights) for x in exact_integer_weights])
    flux = stationary[:, None] * transition
    np.testing.assert_allclose(flux, flux.T, rtol=2e-15, atol=1e-16)
    reached = np.linalg.matrix_power(transition, STEPS)[0]
    residual = float(abs(reached - stationary).sum() / 2)
    assert residual < 1e-11
    v = np.zeros(SHOTS, dtype=np.int8)
    for _ in range(STEPS):
        proposed = rng.integers(0, k, size=SHOTS, dtype=np.int8)
        swap = rng.random(SHOTS) < accept[v, proposed]
        np.copyto(v, proposed, where=swap)
        assert (bath[v[:128]] + cells[v[:128]] == shell).all()
    counts = np.bincount(v, minlength=k).reshape(3, 3)
    assert np.max(abs(counts.ravel()/SHOTS - stationary)) < sqrt(log(2 * 64 / .01) / (2 * SHOTS)) + residual
    # Offsetting the energy of all words with one stock is exactly invisible
    # to these transitions and the reference based on their own ground rail.
    assert all(np.array_equal((shell+off)-(cells+off), bath) for off in (1,8,27))
    return counts, residual


def infer(counts):
    lo, hi = 420.0, 518.0
    z9 = odds(counts[0, 0], counts[0, 2])
    shells = np.array([brentq(lambda k: logodds(k, 9) - x, lo, hi) for x in z9[::-1]])
    assert (np.diff(shells) > 0).all()
    z4 = odds(counts[0, 0], counts[0, 1])
    pred4 = [float(logodds(k, 4)) for k in shells[::-1]]
    assert z4[0] <= pred4[2] and pred4[0] <= z4[2]

    def state(n):
        d = odds(counts[0, 0], counts[n, 0])
        # Required gap is increasing in shell and in log odds for this range.
        fit = [brentq(lambda q: logodds(k, q) - x, 0, 150) for k, x in zip(shells, d, strict=True)]
        p0, p1 = counts[[0, n], 0] / SHOTS
        eps = p0/8
        before = np.array([p0,p1])
        after = before + eps * np.array([-1,1])
        ent = -sum(after*np.log(after)-before*np.log(before))
        rel = sum(after*np.log(after/before))
        assert abs((ent+rel)/eps-d[1]) < 1e-13
        return {"logodds_joint99": d.tolist(), "finite_reservoir_gap_joint99": fit,
                "constant_temperature_shortcut": float(d[1]/(z9[1]/9)),
                "empirical_insertion_epsilon": float(eps), "delta_S_nats": float(ent), "D_nats": float(rel)}

    return {"bath_shell_inferred_using_ancillary_only": shells.tolist(),
            "ancillary_4_observed_odds_joint99": z4.tolist(), "ancillary_4_predicted_odds": pred4,
            "second_guide_mode": state(1), "compact_tag": state(2)}


def run():
    support = {name:(h, mode, phase) for name,h,mode,_,_,phase in instruments()}
    hc, vc, pc = support["compact_1"]
    hg, vg, pg = support["guide_18"]
    top = (-1.0)**np.arange(len(vg)) / sqrt(len(vg))
    rays = ((hg,vg), (hg,top), (hc,vc))
    values = [float(v@h@v) for h,v in rays]
    rounded = np.rint(values).astype(int)
    for (h,v), e in zip(rays, rounded, strict=True):
        np.testing.assert_allclose(h@v, e*v, atol=1e-12)
    differences = rounded - rounded[0]
    rng = np.random.default_rng(202612030501)
    panels = []
    for i,k in enumerate((486,502,495)):
        counts,residual = contacts(k, differences, rng)
        fit = infer(counts)
        assert fit["second_guide_mode"]["finite_reservoir_gap_joint99"][0] <= differences[1] <= fit["second_guide_mode"]["finite_reservoir_gap_joint99"][2]
        assert fit["compact_tag"]["finite_reservoir_gap_joint99"][0] <= differences[2] <= fit["compact_tag"]["finite_reservoir_gap_joint99"][2]
        panels.append({"panel": ["train_cool","train_warm","held_reservoir"][i], "true_bath_shell_calibration_control": k,
                       "raw_joint_counts_stock_mode_by_ancillary_level": counts.tolist(),
                       "exact_mixing_residual_bound": residual, **fit})
    t = panels[-1]
    for key in ("second_guide_mode", "compact_tag"):
        trained = [p[key]["finite_reservoir_gap_joint99"] for p in panels[:2]]
        shared = [max(x[0] for x in trained), min(x[2] for x in trained)]
        shared_energy = (shared[0]+shared[1])/2
        tlo, tm, thi = t["bath_shell_inferred_using_ancillary_only"]
        pred = float(logodds(tm, shared_energy))
        prediction_range = [float(logodds(thi, shared[0])), float(logodds(tlo, shared[1]))]
        obs = t[key]["logodds_joint99"]
        assert obs[0] <= pred <= obs[2] and prediction_range[0] <= obs[1] <= prediction_range[1]
        t[key]["prediction_from_two_other_reservoirs"] = {"common_gap_CI":shared,"predicted_logodds":pred,
                                                            "propagated_logodds_interval": prediction_range}
    clock_pulse = pi/6
    C, H, TP, A = 299792458, 6.62607015e-34, 5.391247e-44, 137.035999177
    p = (1+sqrt(5))/2+sqrt(pi)/A
    t_coeff = H / (2*pi*C*C*TP)
    return {"scope":"Commissioned finite-shell exchange of one conserved charged tag between existing Level 13 compact and guide modes. The ancillary meter and reservoir update are supplied. This identifies an energy difference, not a native equilibrium, free mass, or an SI calibration.",
            "receiver":1014049,"bath_bits":RESERVOIR_BITS,"copies_per_panel":SHOTS,"steps_each":STEPS,
            "ancillary_offsets":METER.tolist(),"mode_order":["zero_current_guide","opposite_edge_guide","compact_tag"],
            "input_sha256":{x.name:sha256(x.read_bytes()).hexdigest() for x in (COMPACT,GUIDE,SOURCE)},
            "phase_gap_difference_independent_saved_readout":pc-pg,"edge_generator_gaps_from_guide_ground":differences.tolist(),
            "panels":panels, "absolute_energy_offset_identifiable_within_one_stock":False,
            "unit_alternatives_not_measured": {"P_from_CODATA_alpha_and_outer_relation": p,"cell_square_root_area_over_Planck_length":sqrt(p),
               "kg_per_rad_per_pulse_Planck_time":t_coeff, "kg_per_rad_per_pulse_cell_area_crossing":t_coeff/sqrt(p),
               "conditional_support_gap_mass_equivalent_kg_for_pi_over_6_Planck_pulse":float(differences[2])*clock_pulse*t_coeff}}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    encoded = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    if cli.parse_args().verify:
        assert encoded == OUT.read_text()
        print("Verified finite-reservoir transitions, held entropy predictions and conditional unit ratios.")
    else:
        OUT.write_text(encoded)
