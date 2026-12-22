"""Audit the local exchange read in the same nine-period release event."""

import argparse
from hashlib import sha256
import json
from math import pi, log, sqrt
from pathlib import Path

import numpy as np

from ....row_09_neutral.critical_emission import apparatus, emitter
from .. import recurrence, verify
from . import calendar, measure, parity


HERE = Path(__file__).resolve().parent
SHOTS = 2**42
SEED = 98235
RADIUS = sqrt(log(2 * 2 / .01) / (2 * SHOTS))
ABSORPTION = "isolated_single_light_mode_tag_interval"


def exchange_instrument(p, rail_degree):
    assert rail_degree == 6
    dwell, wait = calendar.pin_for_phase(pi / 2)
    _, _, echo = calendar.local_echo(dwell)
    # The outer rail is occupied in the first orientation and the pin in both.
    phase = np.diag([echo[3, 3], echo[2, 2]])
    quarter = verify.native_layer((6, 6), 0, pi / 2)[1:3, 1:3]
    rotation = phase.conj().T @ quarter @ phase
    effects = []
    for i, row in enumerate(rotation):
        actual = np.outer(row.conj(), row)
        expected = (np.eye(2) + (-1)**i * recurrence.X) / 2
        np.testing.assert_allclose(actual, expected, atol=calendar.TOLERANCE, rtol=0)
        effects.append(float(np.linalg.norm(actual - expected, ord=2)))
    assert p.open_wait <= p.wait
    return {
        "tip_active_dwell": dwell,
        "tip_private_wait": wait,
        "largest_projector_difference": max(effects),
    }


def read_exchange(covariance, dimer, sign):
    if covariance is None:
        return 0.0, None
    if sign is None:
        return 1.0, covariance
    a = 2 * dimer
    remaining = tuple(i for i in range(len(covariance)) if i not in (a, a + 1))
    order = (a, a + 1, *remaining)
    p, post = emitter.selected_parent(covariance[np.ix_(order, order)], sign)
    if post is None:
        return p, None
    inverse = np.argsort(order)
    return p, post[np.ix_(inverse, inverse)]


def aperture(g, cfg, c, probability, vector, charged, label, threshold, clock, eps, vac_eps, kind):
    out = np.zeros((3, 2))
    if c is not None:
        out[1, 0] = probability * measure.charge.neutral_tag(c, vector, cfg.survival)[0]
        for col, q in ((0, -2), (2, 2)):
            stock = probability * cfg.exchange**2 * measure.charge.signed_probe_stock(c, -q // 2)
            op = charged[q]
            yes = float(np.trace(op @ stock @ op.conj().T).real)
            out[col] = yes, np.trace(stock).real - yes
        out[1, 1] = probability - out.sum()
    assert out.min() > -2e-12
    vac = parity.vacuum_record(
        g, kind, c, probability, label, threshold, clock, cfg.survival, eps, vac_eps,
    )
    return out.tolist(), vac


def arm(g, stock, cfg, launch, label, threshold, kind, cut):
    prep = launch["source_and_injected_packet_pulse"]
    launch_stock = parity.start_covariance(stock, kind, prep["packet_site"])
    expected = 1 if kind == "sham" else -1
    assert parity.orientation_parity(launch_stock) == expected
    evolution = np.linalg.matrix_power(stock.r if cut else g.r, 9 * g.n)
    held = evolution @ launch_stock @ evolution.T
    vec = measure.charge.clock_row(g, label / g.period, threshold / g.period)[0]
    clock = emitter.absorber(g, label / g.period)
    charged = {
        s: measure.release.frozen_neighbor_clock(2, -s // 2, cfg.inter, label)[0]
        for s in (-2, 2)
    }
    physical = launch["physical_separate_parent_and_cold_reservoir_preparation"]
    vac_eps = launch["physical_terminal_vacuum_analyzer"]["forward_operator_rounding_allowance"]
    # The exact local X reader has no parity defect. The padding covers its
    # native projector construction and the independently fixed parent phase.
    eps = cfg.open_error + physical["inverse_operator_rounding_allowance"] + 2e-12
    if cut:
        eps += 18 * g.n * abs(np.angle(cfg.g))
    records = {}
    for p in (1, -1, None):
        p_weight, p_cov = read_exchange(held, 0, p)
        row = {}
        for sign in (1, -1, None):
            e_weight, e_cov = read_exchange(p_cov, g.n - 1, sign)
            prob = p_weight * e_weight
            if e_cov is not None:
                assert parity.orientation_parity(e_cov) == expected
            q, result = aperture(
                g, cfg, e_cov, prob, vec, charged, label, threshold, clock, eps, vac_eps, kind,
            )
            row[str(sign)] = dict(
                two_exchange_results_probability=prob,
                signed_charge_clock_law_per_original=q,
                vacuum_after_clock=result,
            )
        np.testing.assert_allclose(
            row["1"]["two_exchange_results_probability"] + row["-1"]["two_exchange_results_probability"],
            p_weight, atol=2e-12, rtol=0,
        )
        records[str(p)] = row
    return {
        "end_exchange_plus_before_the_observer_measurement": float((1 + held[-2, -1]) / 2),
        "physical_branch_amplitude_allowance": eps,
        "all_parent_and_far_records": records,
    }


def induced_bound(records, w_range):
    minus, plus, unread = [records[s]["vacuum_after_clock"][ABSORPTION]
                           for s in ("-1", "1", "None")]
    # The upper expression is convex in w and increasing in x_- and x_+.
    bound = max(0, max((1 - w) * minus[1] + w * plus[1] - w * (1 - w) * unread[0]
                       for w in w_range))
    return {
        "excited_far_sign_excess_lower_after_induced_mode_control": minus[0] - bound,
        "ground_far_sign_excess_lower_after_induced_mode_control": plus[0] - bound,
        "both_far_signs_excess_lower_after_induced_mode_control": minus[0] + plus[0] - 2 * bound,
        "light_removed_from_the_input_then_far_projection_per_sign_upper": bound,
    }


def read():
    source = HERE / "results.json"
    registered = json.loads(source.read_bytes())["panels"]["1"]
    parent_clock = registered["source_clock_counts"]
    cutoff = measure.FRACTION * (parent_clock["energy"] - parent_clock["simultaneous_error"])
    cfg = calendar.calibrated(1)
    rng = np.random.default_rng(SEED)
    panels = {}
    for n in (23, 45):
        frozen = registered["finite_guide_records"][str(n)]
        g = apparatus.Guide(n, "native", 1)
        bath = apparatus.Guide(n, "native", 0)
        label = frozen["terminal_phase_angle"]
        cases = {
            label_key: arm(g, bath, cfg, frozen, label, cutoff, kind, cut)
            for label_key, kind, cut in (("parent", "parent", False), ("cold", "sham", False),
                                         ("cut", "parent", True), ("injected", "packet", True))
        }
        m = emitter.reflected(g.c, g.modes[:, 0].real)
        p_high = (1 - m[-2, -1]) / 2
        count = int(rng.binomial(SHOTS, p_high))
        interval = [count / SHOTS - RADIUS, count / SHOTS + RADIUS]
        i = {case: row["all_parent_and_far_records"]["1"] for case, row in cases.items()}
        observed_lower = i["parent"]["-1"]["vacuum_after_clock"][ABSORPTION][0]
        control_upper = max(i[k]["-1"]["vacuum_after_clock"][ABSORPTION][1] for k in ("cold", "cut"))
        assert observed_lower > control_upper
        induced = induced_bound(i["parent"], interval)
        assert induced["both_far_signs_excess_lower_after_induced_mode_control"] > 0
        panels[str(n)] = {
            "far_exchange_rails": frozen["physical_guide_rails"][-2:],
            "far_exchange_tip_and_fixed_double": [frozen["physical_guide_rails"][-1],
                                                  frozen["end_calibration_pin_ports"][-1]],
            "physical_periods_before_aperture": 9 * n,
            "exchange_meter": exchange_instrument(cfg, 6),
            "single_light_mode_calibration_far_high_and_low_counts": [count, SHOTS - count],
            "single_light_mode_calibrated_far_high_probability_interval": interval,
            "lower_parent_and_excited_far_single_light_excess_lower": observed_lower - control_upper,
            "mode_reassignment_control": induced,
            "arms": cases,
        }
    return {
        "preexisting_release_sha256": sha256(source.read_bytes()).hexdigest(),
        "protocol_sha256": sha256((HERE / "FAR_PROTOCOL.md").read_bytes()).hexdigest(),
        "seed": SEED,
        "panels": panels,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    path = HERE / "far.json"
    observed = read()
    if args.write:
        with path.open("x") as f:
            json.dump(observed, f, indent=2, allow_nan=False)
            f.write("\n")
    else:
        verify.compare(json.loads(path.read_bytes()), observed)
    for n, row in observed["panels"].items():
        print(n, row["lower_parent_and_excited_far_single_light_excess_lower"],
              row["mode_reassignment_control"])


if __name__ == "__main__":
    main()
