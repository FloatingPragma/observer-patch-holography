"""Measure orbital work on held X arrivals without conditioning on path phase."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from .....observer_atlas.smart_batch.records import counts, radius
from ...mass_calibration_leptons.bridge_work import COLD_STORE, LEVELS, store_lift
from ..persistent_x_loop.__main__ import archive_panels, lab
from ..x_kinetic_range.__main__ import plain
from ..x_probe_work.__main__ import booked_turn, meter_hold, probe_clock_read
from ..x_refund_fringe.__main__ import APERTURE, HOLD, ROUTES, paths_and_stores, service_bank


OUT = Path(__file__).with_name("receipt.json")
EARLIER = Path(__file__).parent.parent / "x_refund_fringe" / "receipt.json"
SWITCH = (2, 11)
SEEDS = (111427, 111443)
STARTS = 2**26
TOL = 2e-11
RUNGS = np.arange(3)
SHAPE = (3, 3, LEVELS, 3, 3, LEVELS)


def clock(appointment, marked):
    byte, rotation, phase = appointment
    block = slice(3, 6) if marked else slice(0, 3)
    values, basis = np.linalg.eigh(phase[block, block])
    gap = float(values[-1])
    assert 0 < gap < np.pi / 2
    np.testing.assert_allclose(values, gap * (RUNGS - 1), atol=TOL, rtol=0)
    return byte, rotation[block, block], basis, gap


def meter_endpoint(source, basis, turn):
    """Resolve separate initial, terminal and battery outcomes on a triplet."""
    rotation = basis.conj().T @ turn @ basis
    battery = store_lift(rotation)
    offered = (basis.conj().T @ source)[:, None] * battery[:, COLD_STORE::LEVELS].T
    return offered.reshape(3, 3, LEVELS)


def joint_amplitudes(materials, operation, rulers):
    routes = []
    for stocks in materials:
        clear = meter_endpoint(stocks[2][:3], rulers[0][2], operation[:3, :3])
        mark = meter_endpoint(stocks[11][3:], rulers[1][2], operation[3:, 3:])
        routes.append(clear[:, :, :, None, None, None] * mark[None, None, None, :, :, :])
    amplitudes = np.asarray(routes)
    np.testing.assert_allclose(np.sum(abs(amplitudes.reshape(len(ROUTES), -1))**2, axis=1), 1, atol=TOL)
    return amplitudes


def pooled(amplitudes, phase=1):
    """Read a common meter and pool the two orthogonal path arms."""
    flags = np.array([1, phase]).reshape((2,) + (1,) * len(SHAPE))
    assert abs(abs(phase) - 1) < TOL
    return np.sum(abs(amplitudes * flags / np.sqrt(2))**2, axis=0)


def budget(region):
    """Check both resolved store debits against their own orbital ruler."""
    off = (RUNGS[:, None, None] + COLD_STORE != RUNGS[None, :, None] + np.arange(LEVELS))
    np.testing.assert_array_equal(region[off], 0)
    stored = region.sum(axis=(0, 1))
    signed = stored @ (COLD_STORE - np.arange(LEVELS))
    return np.array(stored), float(signed)


def statistics(law):
    clear = law.sum(axis=(3, 4, 5))
    mark = law.sum(axis=(0, 1, 2))
    results = {}
    for name, channel in (("clear", clear), ("marked", mark)):
        levels, mean = budget(channel)
        results[name] = {
            "kept_store_distribution_low_to_high": levels,
            "probability_nonzero_work": float(levels.sum() - levels[COLD_STORE]),
            "mean_paid_rung_increment": mean,
            "initial_line_distribution": channel.sum(axis=(1, 2)),
            "terminal_line_distribution": channel.sum(axis=(0, 2)),
        }
    return results


def shot_bank(rng, law):
    records = counts(rng, np.r_[APERTURE * law.ravel(), 1 - APERTURE], STARTS)
    histogram = records[:-1].reshape(SHAPE)
    kept = int(histogram.sum())
    empirical = statistics(histogram / kept)
    expected = statistics(law)
    for name, target in expected.items():
        observed = empirical[name]
        assert abs(observed["probability_nonzero_work"] - target["probability_nonzero_work"]) <= radius(kept)
        assert abs(observed["mean_paid_rung_increment"]) <= radius(kept, width=4)
        np.testing.assert_array_less(abs(observed["terminal_line_distribution"]
                                         - target["terminal_line_distribution"]), radius(kept))
        observed.update(work_probability_radius=radius(kept), signed_rung_mean_radius=radius(kept, width=4))
    rows = [[*map(int, key), int(histogram[key])] for key in zip(*histogram.nonzero(), strict=True)]
    return {"qualified": kept, "refused": int(records[-1]), "count_bins_clear_then_marked": rows,
            "meter_readings": empirical}


def direct_marginals(materials, operation, rulers):
    return np.asarray([
        np.mean([abs(rulers[0][2].conj().T @ operation[:3, :3] @ stock[2][:3])**2 for stock in materials], axis=0),
        np.mean([abs(rulers[1][2].conj().T @ operation[3:, 3:] @ stock[11][3:])**2 for stock in materials], axis=0),
    ])


def direct_bank(rng, marginals):
    rows = []
    for law in marginals:
        hist = counts(rng, np.r_[APERTURE * law, 1 - APERTURE], STARTS)
        kept = int(hist[:-1].sum())
        np.testing.assert_array_less(abs(hist[:-1] / kept - law), radius(kept))
        rows.append({"terminal_line_counts_low_to_high": hist[:-1].tolist(),
                     "refused": int(hist[-1]), "middle_probability": float(hist[1] / kept),
                     "middle_radius": radius(kept)})
    return rows


def raised_work_control(rulers):
    """Demand a signed two-rung debit on a separately prepared low line."""
    x_basis = rulers[1][2]
    inversion = x_basis @ np.eye(3)[::-1] @ x_basis.conj().T
    signal = meter_endpoint(x_basis[:, 0], x_basis, inversion)
    expected = np.zeros(signal.shape)
    expected[0, 2, 0] = 1
    np.testing.assert_allclose(abs(signal)**2, expected, atol=TOL, rtol=0)
    return {"initial_marked_rung": 0, "terminal_marked_rung": 2,
            "initial_store_rung": COLD_STORE, "terminal_store_rung": 0}


def run():
    panels, archive = archive_panels()
    day, _, incoming, visits = panels[0]
    assert day == 1
    prior = EARLIER.read_bytes()
    prior_records = json.loads(prior)
    assert prior_records["archive"] == archive
    capture = json.loads(lab.RECEIPT.read_bytes())["capture"]
    start = service_bank(capture, 1)
    operators = [booked_turn(pair, start) for pair in lab.law.LABELLING]
    materials, _, reserve, refunded = paths_and_stores(incoming, visits[0][0], operators)
    assert prior_records["refund_and_pointer_levels"] == refunded
    late = service_bank(capture, 1000)
    reference = booked_turn(HOLD, late)
    switch = booked_turn(SWITCH, late)
    meter_hold(reference[1], reference[2])
    meter_hold(switch[1], switch[2])
    clocks = [tuple(clock(setting, marked) for marked in (False, True)) for setting in (reference, switch)]
    actual = joint_amplitudes(materials, switch[1], clocks[0])
    lanes = {"switched_phase_zero": pooled(actual), "switched_phase_quarter": pooled(actual, 1j),
             "switched_phase_pi": pooled(actual, -1),
             "original_reference_turn": pooled(joint_amplitudes(materials, reference[1], clocks[0])),
             "switch_measured_on_own_ruler": pooled(joint_amplitudes(materials, switch[1], clocks[1]))}
    for key in ("switched_phase_quarter", "switched_phase_pi"):
        np.testing.assert_array_equal(lanes[key], lanes["switched_phase_zero"])
    sensitivity = {key: statistics(law) for key, law in lanes.items()}
    for key in ("original_reference_turn", "switch_measured_on_own_ruler"):
        for channel in sensitivity[key].values():
            assert abs(channel["probability_nonzero_work"]) < TOL
    unmetered = direct_marginals(materials, switch[1], clocks[0])
    expected = sensitivity["switched_phase_zero"]
    assert expected["marked"]["probability_nonzero_work"] > .08
    assert expected["clear"]["probability_nonzero_work"] > .16
    for route in actual:
        for value in statistics(abs(route)**2).values():
            assert abs(value["mean_paid_rung_increment"]) < TOL
    banks = []
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        references = [[probe_clock_read(rng, item) for item in pair] for pair in clocks]
        record = {menu: shot_bank(rng, law) for menu, law in lanes.items()}
        direct = direct_bank(rng, unmetered)
        for i, name in enumerate(("clear", "marked")):
            metered = record["switched_phase_zero"]
            middle = metered["meter_readings"][name]["terminal_line_distribution"][1]
            assert middle + radius(metered["qualified"]) < direct[i]["middle_probability"] - direct[i]["middle_radius"]
        banks.append({"independent_clocks_reference_then_switch": references, "work": record,
                      "unmetered_after_switch_clear_then_marked": direct})
    return plain({
        "archive": archive, "refunded_fringe_receipt_sha256": sha256(prior).hexdigest(), "routes": ROUTES,
        "common_refunded_store": str(reserve), "reference_and_switch_seams": [HOLD, SWITCH],
        "held_sweep_1000_bytes": [f"{item[0]:02x}" for item in (reference, switch)],
        "exact_clock_spacings_reference_then_switch_clear_then_marked": [[item[-1] for item in row] for row in clocks],
        "exact_pooled_work": sensitivity,
        "unmetered_terminal_lines_clear_then_marked": unmetered,
        "separate_positive_control": raised_work_control(clocks[0]),
        "starts_per_work_bank": STARTS, "seeds": SEEDS, "banks": banks,
    })


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    result = run()
    if parser.parse_args().write:
        OUT.write_text(json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n")
    elif json.loads(OUT.read_text()) != result:
        raise SystemExit("Pooled X work and calibration comparison differs from the receipt")
    print("Verified pooled X work, both independent booked clocks and the same-arrival paid-store ledger.")


if __name__ == "__main__":
    main()
