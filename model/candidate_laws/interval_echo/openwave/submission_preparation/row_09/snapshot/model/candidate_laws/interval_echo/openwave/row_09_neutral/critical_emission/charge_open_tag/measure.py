"""Replay a complete end-clock instrument after opening one native link."""

from argparse import ArgumentParser
from hashlib import sha256
from itertools import product
import json
from math import cos, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm, schur
from scipy.special import betaincinv

from model.candidate_laws.contrast_memory_spherical_v1 import law
from model.candidate_laws.interval_echo.openwave.row_20_electric import (
    experiment as prior,
)
from model.candidate_laws.interval_echo.openwave.row_20_electric.schedule import DELTA
from model.executable_model import federation
from model.experiments.material_inertia.pair_spectrum.native_source_probe import (
    physical,
)
from model.experiments.material_inertia.pair_spectrum.native_source_probe.measure import (
    routes,
)

from ...passive_decay.measure import compare_records
from ..apparatus import Guide, aperture
from ..cycle_energy.interface_tag.measure import pointer_columns
from ..emitter import launch, selected_parent


HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent
X = np.array([[0, 1], [1, 0]])
Y = np.array([[0, -1j], [1j, 0]])
Z = np.diag([1, -1])
CLOCK_LABELS = 2048
SIGNS = (-2, 0, 2)
SHOTS = 2**42
SEED = 90134
TAIL = 0.01 / 240


def wick(contract, indices):
    """Expectation of the ordered Majoranas on a Gaussian input."""
    if not indices:
        return 1.0
    first, *tail = indices
    return sum(
        (-1) ** j * contract[first, other] * wick(contract, tail[:j] + tail[j + 1 :])
        for j, other in enumerate(tail)
    )


def contract(covariance):
    return np.eye(len(covariance)) - 1j * covariance


def signed_probe_stock(covariance, polarity):
    """Last dimer after the two boundary dimers were in one unlike order."""
    w = contract(covariance)
    n = len(covariance) // 2
    left, right, probe = n - 3, n - 2, n - 1
    xpair = [2 * probe, 2 * probe + 1]
    a, b = 2 * left + 1, 2 * right
    weight = (1 + covariance[a, b]) / 4
    x = (covariance[xpair[0], xpair[1]] - wick(w, [a, b, *xpair])) / 4
    y = z = 0j
    for source in (left, right):
        bonds = list(range(2 * source + 1, 2 * probe + 1))
        phase = 1j ** (probe - source)
        z += phase * wick(w, bonds)
        y -= phase * wick(w, xpair + bonds)
    rho = (
        weight * np.eye(2) + x.real * X + polarity * (y.real * Y + z.real * Z) / 4
    ) / 2
    np.testing.assert_allclose([x.imag, y.imag, z.imag], 0, atol=2e-12, rtol=0)
    assert np.linalg.eigvalsh(rho)[0] > -2e-12
    return rho


def clock_row(guide, target, cutoff):
    angle = target * guide.period
    ann = guide.receiver * aperture(angle - guide.phi, CLOCK_LABELS)
    cre = guide.receiver.conj() * aperture(angle + guide.phi, CLOCK_LABELS)
    vector = (guide.modes.conj() @ ann + guide.modes @ cre) / 2
    light = guide.phi / guide.period < cutoff
    bright = float(np.linalg.norm(ann[~light]) + np.linalg.norm(cre))
    light_strength = float(np.linalg.norm(ann[light]))
    return vector, bright, light_strength, guide.phi[light] / guide.period


def neutral_tag(covariance, vector, cos_half_dwell):
    """Temporal success after a charge-zero read on the opened link."""
    n = len(covariance) // 2
    a, b = 2 * n - 5, 2 * n - 4
    w = contract(covariance)
    kick = np.ones(len(covariance))
    kick[[a, b]] = -1
    # K_0 is a linear combination of I and S = i gamma_a gamma_b.
    identity = (1 + cos_half_dwell) / 2
    contrast = (cos_half_dwell - 1) / 2
    cross = 1j * (w[a, b] * w - np.outer(w[a], w[b]) + np.outer(w[b], w[a]))
    bare = float(np.vdot(vector, w @ vector).real)
    skew = np.vdot(vector, cross @ vector)
    flipped = float(np.vdot(kick * vector, w @ (kick * vector)).real)
    result = (
        identity**2 * bare + 2 * identity * contrast * skew.real + contrast**2 * flipped
    )
    return result, bare


def signed_clock(polarity, link_dwell, theta):
    # The neighbor is fixed at zero or two, with V = (65/4)(I + polarity Z).
    u = expm(-1j * polarity * (65 / 4) * link_dwell * Z) @ expm(1j * DELTA * X / 2)
    diagonal, frame = schur(u, output="complex")
    np.testing.assert_allclose(diagonal, np.diag(diagonal.diagonal()), atol=2e-15)
    phase = -np.angle(diagonal.diagonal())
    order = np.argsort(phase)
    phase, frame = phase[order], frame[:, order]
    gap = float(phase[1] - phase[0])
    if theta is None:
        theta = gap
    loss = phase[None, :] - phase[:, None]
    gate = (frame.conj().T @ Z @ frame) * aperture(theta - loss, CLOCK_LABELS)
    return frame @ gate @ frame.conj().T, gap, frame[:, 1]


def native_switch(link_dwell):
    """Check the one-link replacement; the mean differential switch work is zero."""
    edge = [law.SRC.index(w) for w in ((0, 2), (2, 0))]
    h = law.seam_term(8)
    h_pair = h[np.ix_(edge, edge)]
    exchange = h_pair - 32.5 * np.eye(2)
    np.testing.assert_array_equal(exchange, -X / 2)
    # The off-diagonal swap sends the guarded input on an unlike link to a
    # different two-dimer amount at the same diagonal link energy.
    np.testing.assert_allclose(
        expm(-1j * link_dwell * exchange),
        cos(link_dwell / 2) * np.eye(2) + 1j * sin(link_dwell / 2) * X,
        atol=3e-15,
        rtol=0,
    )
    return {
        "mean_extra_work_at_each_toggle": 0.0,
        "exchange_switch_operator_norm": 0.5,
        "same_dwell_and_retained_diagonal": True,
    }


def overlap_interval(probability, excluded_amplitude):
    observed = sqrt(max(0.0, probability))
    return [
        max(0.0, observed - excluded_amplitude) ** 2,
        (observed + excluded_amplitude) ** 2,
    ]


def one_arm(length, mode, source_duty, kind, target, cutoff):
    cold = Guide(length, mode, 0)
    guide = Guide(length, mode, source_duty)
    spin = launch(cold, kind)
    u = np.linalg.matrix_power(guide.r, 4 * length)
    evolved = u @ spin @ u.T
    vector, bright, light_strength, energies = clock_row(guide, target, cutoff)
    link_dwell = guide.period - DELTA
    c, s = cos(link_dwell / 2), sin(link_dwell / 2)
    no_parent_read, _ = neutral_tag(evolved, vector, c)
    charged = [
        signed_clock(polarity, link_dwell, target * guide.period)
        for polarity in (1, -1)
    ]
    records, calibrations = [], []
    for (transfer, gap, excited), polarity in zip(charged, (1, -1), strict=True):
        on_line, _, _ = signed_clock(polarity, link_dwell, None)
        calibrations.append(
            {
                "aperture_charge": -2 * polarity,
                "phase_gap_energy_per_period": gap / guide.period,
                "clock_at_signed_line": float(np.linalg.norm(on_line @ excited) ** 2),
                "clock_at_inherited_light_label": float(
                    np.linalg.norm(transfer @ excited) ** 2
                ),
            }
        )
    for parent in (1, -1):
        parent_weight, posterior = selected_parent(evolved, parent)
        tags, other = np.zeros(3), np.zeros(3)
        original = 0.0
        if posterior is not None:
            neutral, original = neutral_tag(posterior, vector, c)
            tags[1] = neutral
            for i, polarity, (gate, _, _) in zip((0, 2), (1, -1), charged, strict=True):
                stock = signed_probe_stock(posterior, polarity)
                weight = float(np.trace(stock).real) * s * s
                tags[i] = float(np.trace(gate @ stock @ gate.conj().T).real) * s * s
                other[i] = weight - tags[i]
            other[1] = 1 - other[[0, 2]].sum() - tags.sum()
        total = parent_weight * np.column_stack((tags, other))
        np.testing.assert_allclose(total.sum(), parent_weight, atol=3e-12, rtol=0)
        assert np.min(total) > -2e-12
        # The charge-zero filter can change the incoming amplitude by at most
        # 1-c. An input without a low mode can acquire at most this times the
        # norm of the light clock annihilator in the open-link intervention.
        before_error = sqrt(parent_weight) * (bright + light_strength * (1 - c))
        after_error = sqrt(max(0.0, float(total[1].sum()))) * bright
        tag = float(total[1, 0])
        records.append(
            {
                "parent_exchange": parent,
                "original_probabilities": total.tolist(),
                "same_parent_and_original_clock_tag_before_opening": parent_weight
                * original,
                "pre_open_light_absent_tag_upper": before_error**2,
                "pre_open_light_contribution": overlap_interval(tag, before_error),
                "measured_zero_bin_light_contribution": overlap_interval(
                    tag, after_error
                ),
            }
        )
    assert (
        abs(sum(np.asarray(row["original_probabilities"]).sum() for row in records) - 1)
        < 4e-12
    )
    return {
        "preparation": kind,
        "calendar": mode,
        "source_duty_fraction": source_duty,
        "target": target,
        "light_cutoff": cutoff,
        "eligible_positive_energies": energies.tolist(),
        "bright_amplitude_norm_upper": bright,
        "light_annihilator_norm": light_strength,
        "opening_and_read_amplitude_norm_upper_in_zero_bin": 1 - c,
        "signed_detector_calibration": calibrations,
        "switch_work": native_switch(link_dwell),
        "parent_records": records,
        "uninspected_parent_zero_charge_tag": {
            "light_port_probability": no_parent_read,
            "pre_open_light_contribution": overlap_interval(
                no_parent_read, bright + light_strength * (1 - c)
            ),
        },
    }


def binomial_interval(k):
    return [
        float(betaincinv(k, SHOTS - k + 1, TAIL)) if k else 0.0,
        float(betaincinv(k + 1, SHOTS - k, 1 - TAIL)) if k < SHOTS else 1.0,
    ]


def probability_bank(arm):
    return np.asarray([row["original_probabilities"] for row in arm["parent_records"]])


def sample_outcomes(data):
    sampled = {}
    rng = np.random.default_rng(SEED)
    for n, panel in data["panels"].items():
        sampled[n] = {}
        for name, arm in panel["arms"].items():
            probabilities = probability_bank(arm).ravel()
            assert min(probabilities) >= 0 and abs(sum(probabilities) - 1) < 4e-12
            pivot = int(np.argmax(probabilities))
            # Put the most probable complement last to preserve rare bins.
            order = np.r_[[i for i in range(12) if i != pivot], pivot]
            counts = np.empty(12, dtype=np.int64)
            counts[order] = rng.multinomial(SHOTS, probabilities[order])
            sampled[n][name] = counts.reshape(2, 3, 2).tolist()
    return {
        "draw_model": "seeded simulation draws from each computed Born law",
        "seed": SEED,
        "shots": SHOTS,
        "individual_tail": TAIL,
        "draws": sampled,
    }


def evaluate(data, samples):
    assert samples["seed"] == SEED and samples["shots"] == SHOTS
    assert samples["individual_tail"] == TAIL
    checks = {}
    for length, panel in data["panels"].items():
        intervals, rows = {}, panel["arms"]
        for name, arm in rows.items():
            bank = np.asarray(samples["draws"][length][name])
            assert bank.shape == (2, 3, 2) and bank.dtype.kind in "iu"
            assert bank.sum() == SHOTS and bank.min() >= 0
            for p, k in zip(probability_bank(arm).ravel(), bank.ravel(), strict=True):
                lo, hi = binomial_interval(int(k))
                # Integrity of the archived draw bank at the scale of replay tolerance.
                assert lo - 5e-10 <= p <= hi + 5e-10
            primary = arm["parent_records"][0]
            error = sqrt(primary["pre_open_light_absent_tag_upper"])
            lo, hi = binomial_interval(int(bank[0, 1, 0]))
            intervals[name] = [
                overlap_interval(lo, error)[0],
                overlap_interval(hi, error)[1],
            ]
        native = rows["decay"]["parent_records"][0]
        low = intervals["decay"][0]
        cold_hi = intervals["cold"][1]
        cut_hi = intervals["cut"][1]
        assert low > max(cold_hi, cut_hi)
        assert (
            rows["cut"]["parent_records"][0]["original_probabilities"]
            == [[0.0, 0.0]] * 3
        )
        half = rows["half_common_link_duty"]
        assert not half["eligible_positive_energies"]
        assert half["parent_records"][0]["pre_open_light_contribution"][0] == 0
        assert all(sum(native["original_probabilities"][i]) > 0 for i in (0, 2))
        assert all(
            c["clock_at_signed_line"] > 0
            for c in rows["decay"]["signed_detector_calibration"]
        )
        uninspected = {
            name: row["uninspected_parent_zero_charge_tag"][
                "pre_open_light_contribution"
            ]
            for name, row in rows.items()
        }
        uninspected_lower = uninspected["decay"][0] - max(
            uninspected["cold"][1], uninspected["cut"][1]
        )
        assert uninspected_lower > 0
        checks[length] = {
            "zero_charge_tag_pre_open_light_intervals": intervals,
            "decay_excess_lower_over_cold_and_cut": low - max(cold_hi, cut_hi),
            "calculated_excess_lower_without_parent_level_inspection": uninspected_lower,
        }
    return checks


def charge_routes(board, rails):
    protected = {p // 12 for p in rails}
    stations = {}
    for label, pair in (
        ("parent", rails[:2]),
        ("outside_neighbor", rails[-6:-4]),
        ("inside_neighbor", rails[-4:-2]),
    ):
        route = routes(board, protected)
        source = [route["source_park"], route["source_cross"]]
        paths = [
            route["endpoint_transposition_paths"][route["target_ports"].index(p)]
            for p in pair
        ]
        stations[label] = {
            "data_ports": list(pair),
            "pointer_ports": source,
            "routes": paths,
            "round_trip_swaps": [
                2 * physical.validate_route(board, path, *source) for path in paths
            ],
        }
        protected.add(source[0] // 12)
    return stations


def signed_pointer(probabilities, word):
    """Read the deterministic bits of the independently calibrated pointer."""
    index = law.SRC.index(word)

    def head20(setting):
        p = probabilities[setting][index]
        if min(abs(p), abs(1 - p)) > 8e-13:
            raise ArithmeticError("The selected signed pointer bit is ambiguous")
        return p >= 0.5

    if not head20("odd_magnitude"):
        return 1 if head20("odd_sign") else -1
    if head20("even_magnitude"):
        return 0
    return 2 if head20("even_sign") else -2


def check_charge_balance(word):
    aperture = word["inside_dimer"] + word["final_probe_dimer"]
    complement = word["outside_neighbor"] + word["other_guide_dimers"]
    total = word["parent"] + aperture + complement + word["pointer_stock_change"]
    if total != 0:
        raise ValueError("The independent signed records do not balance in this trial")
    return aperture, complement


def charge_support(length, calibration):
    """Check both pointer readings against a separate inventory sum."""
    if length < 4:
        raise ValueError("The parent, probe and two link dimers must be disjoint")
    native = law.seam_term(8)
    words = ((0, 2), (2, 0))
    calibrated_fields = ("parent", "outside_neighbor", "inside_dimer")
    ledger = {}
    witness_count = 0
    # The other n-4 dimers keep their amount under every untouched diagonal
    # link, every intradimer swap, and restoration of any routed pointer.
    untouched_total = 2 * (length - 4)
    for parent, left, right, probe in product(words, repeat=4):
        native_word = left[1], right[0]
        before = law.SRC.index(native_word)
        after = law.SRC.index(native_word[::-1])
        outputs = [(left, right)]
        if before != after and native[after, before] != 0:
            outputs.append(((left[0], right[0]), (left[1], right[1])))
        for outside, inside in outputs:
            pointer_pairs = (parent, outside, inside)
            independent_counts = tuple(sum(pair) - 2 for pair in pointer_pairs)
            pointer_reads = tuple(
                signed_pointer(calibration, pair) for pair in pointer_pairs
            )
            np.testing.assert_array_equal(pointer_reads, independent_counts)
            record = dict(zip(calibrated_fields, pointer_reads, strict=True))
            record.update(
                final_probe_dimer=sum(probe) - 2,
                other_guide_dimers=untouched_total - 2 * (length - 4),
                pointer_stock_change=0,
            )
            aperture, complement = check_charge_balance(record)
            direct_aperture = sum(inside) + sum(probe) - 4
            direct_complement = sum(outside) + untouched_total - 2 * (length - 3)
            assert (aperture, complement) == (direct_aperture, direct_complement)
            assert (
                sum(parent + outside + inside + probe) + untouched_total == 2 * length
            )
            if aperture in ledger:
                assert ledger[aperture] == record
            ledger[aperture] = record
            witness_count += 1
    assert tuple(sorted(ledger)) == SIGNS
    return {
        "input_and_output_total_guide_load": 2 * length,
        "unaffected_guide_dimer_raw_load": untouched_total,
        "enumerated_local_rail_preparation_continuations": witness_count,
        "pointer_charge_records": [ledger[q] for q in SIGNS],
        "outside_supported_charge_ledger_probability": 0,
    }


def run():
    emitter_file = SOURCE / "emitter.json"
    energy_file = SOURCE / "cycle_energy/results.json"
    oscillator = json.loads(emitter_file.read_text())
    cycle_rows = json.loads(energy_file.read_text())["panels"]
    board = federation(2)
    _, path, _ = prior.guide(board)
    calibration = pointer_columns()
    panels = {}
    for length in (23, 45):
        opening = next(
            p
            for p in oscillator["panels"]
            if p["dimers"] == length and p["source_link_fraction"] == 0.5
        )
        cycle = Guide(length, "native", 0.5).period
        cutoff = (
            0.1
            * (
                oscillator["clock"]["energy"]
                - oscillator["clock"]["simultaneous_error"]
            )
            / cycle
        )
        energy = next(
            p for p in cycle_rows if p["dimers"] == length and p["schedule"] == "native"
        )
        ordinary = energy["observed_energy_and_switch_work"]
        assert 0 < min(ordinary["cycle_average"]["simultaneous_99pct_interval"])
        assert max(ordinary["cycle_average"]["simultaneous_99pct_interval"]) < cutoff
        cases = {
            "decay": ("native", 0.5, "parent"),
            "cold": ("native", 0.5, "sham"),
            "cut": ("native", 0, "parent"),
            "ordinary_packet_with_cut_parent": ("native", 0, "packet"),
            "half_common_link_duty": ("half", 0.5, "parent"),
        }
        rails = path[1 : 1 + 2 * length]
        panels[str(length)] = {
            "receiver_ports": list(rails[-4:]),
            "opened_link": list(rails[-5:-3]),
            "pointers": charge_routes(board, rails),
            "charge_support": charge_support(length, calibration),
            "period_average_ordinary_energy_calibration": ordinary["cycle_average"],
            "original_cycle_relative_switch_work": ordinary[
                "daughter_relative_initial_switch_work"
            ],
            "arms": {
                name: one_arm(length, *case, opening["target"], cutoff)
                for name, case in cases.items()
            },
        }
    return {
        "protocol_sha256": sha256((HERE / "PROTOCOL.md").read_bytes()).hexdigest(),
        "source_emitter_sha256": sha256(emitter_file.read_bytes()).hexdigest(),
        "cycle_energy_sha256": sha256(energy_file.read_bytes()).hexdigest(),
        "reference_charge": "load relative to the same prepared local stock",
        "calibrated_pointer_word_order": [list(word) for word in law.SRC],
        "calibrated_pointer_head20_probabilities": calibration,
        "receiving_aperture_charge": list(SIGNS),
        "neighboring_complement_charge": [-q for q in SIGNS],
        "parent_and_other_material_charge_change": 0,
        "clock_switching_can_exchange_energy": True,
        "pointer_stocks_returned_to_declared_total_charge": True,
        "end_clock_outputs": ["light_frequency_port", "complement"],
        "clock_paths": {"delay_registers": 4, "labels_per_register": CLOCK_LABELS},
        "panels": panels,
    }


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", type=Path)
    args = parser.parse_args()
    data = run()
    if args.write:
        samples = sample_outcomes(data)
        checks = evaluate(data, samples)
        with args.write.open("x") as stream:
            json.dump(
                dict(instrument=data, samples=samples, checks=checks),
                stream,
                indent=2,
                allow_nan=False,
            )
            stream.write("\n")
    else:
        archived = json.loads((HERE / "results.json").read_text())
        for panel in archived["instrument"]["panels"].values():
            for word in panel["charge_support"]["pointer_charge_records"]:
                check_charge_balance(word)
        compare_records(archived["instrument"], data)
        checks = evaluate(data, archived["samples"])
        compare_records(archived["checks"], checks)
    for n, check in checks.items():
        print(
            f"{n} dimers: lower excess of the pre-opening light contribution "
            f"{check['decay_excess_lower_over_cold_and_cut']:.9g} per original."
        )


if __name__ == "__main__":
    main()
