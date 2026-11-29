"""Read the isolated-bath mode on the exposed short-calendar launches."""

import argparse
from hashlib import sha256
import json
from math import atan2, cos, pi, sin, sqrt
from pathlib import Path
import sys
from types import SimpleNamespace

import numpy as np
from scipy.linalg import expm, schur


TOL = 5e-11
PHASE_LABELS = 2048
LENGTHS = (23, 45)
KINDS = ("parent", "cold", "cut", "injected")


def rotate(n, starts, angle):
    out = np.eye(2*n)
    for j in starts:
        out[j:j + 2, j:j + 2] = ((cos(angle), sin(angle)), (-sin(angle), cos(angle)))
    return out


def period(n, a, b, cut):
    start = 3 if cut else 1
    return rotate(n, range(start, 2*n - 1, 2), b) @ rotate(n, range(0, 2*n, 2), -a)


def basis(operator):
    triangular, vectors = schur(operator, output="complex")
    np.testing.assert_allclose(triangular, np.diag(triangular.diagonal()), atol=TOL, rtol=0)
    phases = -np.angle(np.diag(triangular))
    positive = np.flatnonzero(phases > TOL)
    waves = positive[np.argsort(phases[positive])]
    if len(waves) * 2 != len(operator):
        raise ArithmeticError("Ambiguous isolated bath oscillator")
    modes = np.sqrt(2) * vectors[:, waves]
    vacuum = -(modes @ modes.conj().T).imag
    np.testing.assert_allclose(vacuum @ vacuum, -np.eye(len(operator)), atol=TOL, rtol=0)
    return phases[waves], modes, vacuum


def flip_word(covariance, vector):
    householder = np.eye(len(covariance)) - 2*np.outer(vector, vector)
    return householder @ covariance @ householder.T


def flip_at_site(covariance, site):
    # Z on dimer j negates each downstream Jordan-Wigner prefix and retains the earlier strings.
    signs = np.ones(len(covariance))
    signs[2*site + 1:] = -1
    return signs[:, None] * covariance * signs[None, :]


def target_probability(covariance, target):
    # Gaussian overlap with a pure target. The first argument supports a mixed reduced bath.
    sign, logdet = np.linalg.slogdet((np.eye(len(target)) - covariance @ target)/2)
    if sign == 0:
        return 0.0
    value = float(np.exp(logdet/2))
    if sign < 0 and value > 1e-10:
        raise ArithmeticError("Gaussian overlap sign is unresolved")
    return value


def after_parent(covariance, sign):
    denominator = 1 + sign*covariance[0, 1]
    if denominator <= 2e-12:
        return 0.0, None
    c02 = covariance[0, 2:]
    c12 = covariance[1, 2:]
    result = covariance[2:, 2:] - sign * (np.outer(c02, c12) - np.outer(c12, c02))/denominator
    np.testing.assert_allclose(result @ result, -np.eye(len(result)), atol=3e-8, rtol=0)
    return float(denominator/2), result


def joint_projection(covariance, target):
    independent = target_probability(covariance[2:, 2:], target)
    joint = []
    for sign in (1, -1):
        chance, reduced = after_parent(covariance, sign)
        joint.append((chance, 0.0 if reduced is None else chance*target_probability(reduced, target)))
    if abs(independent - sum(j[1] for j in joint)) > 2e-9:
        raise ArithmeticError("Prior bath read disagrees with the sum of both chronological parent signs")
    return {"bath_only_probability_with_parent_unread": independent,
            "lower_parent_probability": joint[0][0],
            "lower_parent_and_bath_mode": joint[0][1],
            "upper_parent_and_bath_mode": joint[1][1]}


def bath_end_compensation(setup, degrees, verify, calendar):
    """The normal right pin and a degree-five private phase close the isolated bath."""
    phase = atan2(setup.g.imag, setup.g.real)
    assert 0 < phase < pi and degrees[:2] == (5, 5) and degrees[-2:] == (6, 6)
    private = verify.private(degrees[0], 2)
    left_dwell = phase/private
    idle = verify.private_wait((degrees[0],), setup.inter + 2*setup.wait)[1]
    left_correction = verify.private_wait((degrees[0],), left_dwell)[1]
    np.testing.assert_allclose(idle, setup.g**2, atol=2e-14, rtol=0)
    np.testing.assert_allclose(idle*left_correction, setup.g, atol=2e-14, rtol=0)
    _, _, right = calendar.local_echo(setup.tip)
    right_phase = right[3, 3]/right[2, 2]
    np.testing.assert_allclose(right_phase, setup.g, atol=2e-14, rtol=0)
    # Physical native 16-column four-rail block includes both actual end phases.
    example = (5, 5, 6, 6)
    echo, _, g = verify.guard_piece(example, setup.inter)
    guard, words = verify.inventory(example)
    end_actions = left_correction**words[:, 0] * right_phase**words[:, -1]
    actual = (end_actions[:, None] * echo)[:, guard]
    expected = np.exp(-1j*calendar.ORDERING*setup.inter*(words[guard, 1] != words[guard, 2]))
    intended = (g**2 * np.diag(expected))
    error = float(np.linalg.norm(actual[guard] - intended, 2))
    error += float(np.linalg.norm(actual[~guard], 2))
    assert error < 2e-13
    return left_dwell, error


def bath_exchange_meters(board, rails, degrees, pins, calendar, verify):
    """Bind each measured exchange bit to an addressed native rail meter."""
    forbidden = set(rails) | set(pins)
    pin_time, pin_wait = calendar.pin_for_phase(pi/2)
    _, _, pin_echo = calendar.local_echo(pin_time)
    xy = np.array([[0., 1.], [1., 0.]])
    expected = ((np.eye(2)+xy)/2, (np.eye(2)-xy)/2)
    records = []
    for positions in range(2, len(rails), 2):
        pair = rails[positions:positions+2]
        degree = degrees[positions]
        assert degree == degrees[positions+1]
        if degree == 5:
            touch = pair[0]
            marker = None
            dwell = pi/(2*verify.private(degree, 2))
            phase_on_double = verify.private_wait((degree,), dwell)[1]
            phase_elapsed = dwell
        else:
            options = [
                (port, neighbor) for port in pair for neighbor in board.neighbours[port]
                if neighbor not in forbidden and board.degree[neighbor] == 5
            ]
            if not options:
                raise ValueError(f"Bath exchange word lacks an independent meter at {pair}")
            touch, marker = min(options)
            phase_on_double = pin_echo[3, 3]/pin_echo[2, 2]
            phase_elapsed = pin_time + 2*pin_wait
        # The local 02 or 20 combinations pick opposite diagonal phases.
        phase = np.diag((1, phase_on_double) if touch == pair[0] else (phase_on_double, 1))
        inverse_phase = np.linalg.matrix_power(phase, 3)
        theta = verify.native_layer((degree, degree), 0, pi/2)[1:3, 1:3]
        inv_theta = verify.native_layer((degree, degree), 0, 3*pi/2)[1:3, 1:3]
        forward = inverse_phase @ theta @ phase
        restore = inverse_phase @ inv_theta @ phase
        branches = []
        for rail_index in range(2):
            local_read = np.diag([int(i == rail_index) for i in range(2)])
            operator = restore @ local_read @ forward
            overlap = [np.vdot(ideal, operator) for ideal in expected]
            match = int(np.argmax(np.abs(overlap)))
            residual = float(np.linalg.norm(
                operator - overlap[match]/abs(overlap[match])*expected[match], 2
            ))
            assert residual < 2e-13
            branches.append({"rail_word": ("02", "20")[rail_index],
                             "exchange_sign": (1, -1)[match],
                             "branch_operator_residual": residual})
        assert {b["exchange_sign"] for b in branches} == {1, -1}
        records.append({"data_rails": pair, "phase_rail": touch, "native_reference_pin": marker,
                        "forward_elapsed": pi/2 + 4*phase_elapsed,
                        "forward_and_restore_elapsed": 2*pi + 8*phase_elapsed,
                        "outcomes": branches})
    return records


def native_opening_check(setup, degrees, verify):
    h = verify.blank(degrees)
    half = expm(-.5j*setup.inter*h)
    wait = lambda t: np.diag(verify.private_wait(degrees, t))
    guarded = (wait(setup.wait) @ half) @ (wait(setup.wait) @ half)
    opened = (wait(2*setup.wait-setup.open_wait) @ expm(-1j*setup.inter*h)
              @ wait(setup.open_wait))
    reversed_contact = np.eye(4, dtype=complex)
    reversed_contact[1:3, 1:3] = (
        (setup.survival, -1j*setup.exchange), (-1j*setup.exchange, setup.survival)
    )
    defect = float(np.linalg.norm(opened - reversed_contact @ guarded, 2))
    assert defect <= setup.open_error
    np.testing.assert_allclose(abs(opened[1, 2])**2, setup.exchange**2, atol=2e-14, rtol=0)
    return defect


def diagonal_link_integral(degrees, setup, verify):
    """Ordinary contact energy from all four local stages of a real native link."""
    hamiltonian = verify.blank(degrees)
    private = np.diag([
        sum(verify.private(degree, load) for degree, load in zip(degrees, word, strict=True))
        for word in verify.WORDS
    ])
    difference = np.diag([-1, 1, 1, -1]).astype(complex)/4
    integral = 0.0
    for h, t in ((hamiltonian, setup.inter/2), (private, setup.wait))*2:
        integral += t*float(np.trace(h @ difference).real)
        pulse = expm(-1j*t*h)
        difference = pulse @ difference @ pulse.conj().T
    return integral


def ordinary_energy(degrees, setup, mode, vacuum, verify, left_dwell=0.0):
    n = len(degrees)//2
    change = mode - vacuum
    slices = np.arange(0, 2*n, 2)
    # The two isolated equal-degree rail words have native exchange splitting one.
    for degree in sorted(set(degrees)):
        density = verify.blank((degree, degree))[1:3, 1:3]
        np.testing.assert_allclose(density[0, 1], -0.5, atol=2e-14, rtol=0)
        np.testing.assert_allclose(density[0, 0], density[1, 1], atol=2e-14, rtol=0)
    intra_integral = -setup.intra/2*float(np.sum(change[slices, slices+1]))
    pre_link = rotate(n, slices, -setup.intra)
    after_intra = pre_link @ change @ pre_link.T
    costs = {pair: diagonal_link_integral(pair, setup, verify) for pair in ((5, 6), (6, 5))}
    inter_integral = float(sum(
        costs[tuple(degrees[i:i+2])] * after_intra[i, i+1] for i in range(1, 2*n-1, 2)
    ))
    # On each unpaired boundary rail, the mode and vacuum have the same
    # diagonal 0/2 probabilities by definite exchange parity. The diagonal
    # inter echo preserves them; a local end reference cannot add contrast.
    return (intra_integral + inter_integral)/(setup.period + left_dwell)


def neutral_after(covariance, width, survival):
    """Connected local pointer's neutral Kraus continuation, by Wick contraction."""
    a = len(covariance) - 2*width - 1
    b = a + 1
    matrix = np.eye(len(covariance)) - 1j*covariance
    average, difference = (1 + survival)/2, (survival - 1)/2
    signs = np.ones(len(covariance))
    signs[[a, b]] = -1
    cross = 1j * (matrix[a, b]*matrix - np.outer(matrix[a], matrix[b])
                  + np.outer(matrix[b], matrix[a]))
    kept = average**2*matrix + difference**2*signs[:, None]*matrix*signs[None, :]
    kept += average*difference*(cross + cross.conj().T)
    neutral = float(average**2 + difference**2 + 2*average*difference*covariance[a, b])
    result = -kept.imag/neutral
    np.testing.assert_allclose(kept.real, neutral*np.eye(len(covariance)), atol=2e-13, rtol=0)
    np.testing.assert_allclose(result @ result, -np.eye(len(result)), atol=TOL, rtol=0)
    return {
        "neutral_aperture_probability_given_bath_mode": neutral,
        "each_opposite_charged_aperture_probability_given_bath_mode": (1-neutral)/2,
        "postopening": result,
    }


def positive_clock_transfer(lowest, vacuum, phases, modes, setup, width, cutoff):
    receiver = modes[-1]
    labels = [j for j in range(1, PHASE_LABELS//2) if 2*pi*j/PHASE_LABELS < cutoff]
    passed = neutral_after(lowest, width, setup.survival)
    after = passed.pop("postopening")
    accepted = []
    for bin_index in labels:
        tag = 2*pi*bin_index/PHASE_LABELS
        diff = tag - phases
        samples = np.sinc(PHASE_LABELS*diff/(2*pi))/np.sinc(diff/(2*pi))
        four_tick_arms = (np.exp(1j*(PHASE_LABELS-1)*diff/2)*samples)**4
        amplitude = receiver * four_tick_arms
        gain = float(np.vdot(amplitude, amplitude).real)
        detected = flip_word(vacuum, (modes @ (amplitude.conj()/sqrt(gain))).real)
        accepted.append(gain * target_probability(after, detected))
    # The matched phase probe returns in phase on zero charge. Distinct
    # diagonal (j,j,j,j) outcomes of the timing registers add as probabilities.
    passed["positive_fourier_labels"] = labels
    passed["neutral_clock_and_vacuum_by_label_given_bath_mode"] = [
        passed["neutral_aperture_probability_given_bath_mode"]*v for v in accepted
    ]
    passed["neutral_clock_and_vacuum_given_bath_mode"] = sum(
        passed["neutral_clock_and_vacuum_by_label_given_bath_mode"]
    )
    passed["in_phase_return_probability_given_neutral"] = 1.0
    return passed


def one_appointment(vacuum, live, cut, bath_mode, packet_site, time, allowances, continuation):
    controls = {}
    for kind in KINDS:
        if kind == "cold":
            initial = vacuum
        else:
            initial = flip_at_site(vacuum, packet_site if kind == "injected" else 0)
        uses_cut = kind in ("cut", "injected")
        propagator = np.linalg.matrix_power(cut if uses_cut else live, time)
        final = propagator @ initial @ propagator.T
        record = joint_projection(final, bath_mode)
        error = allowances["total_for_compiled_composition"]
        if uses_cut:
            error += time * allowances["per_cut_period"]
        bound = {}
        for width, after in continuation.items():
            value = record["lower_parent_and_bath_mode"] * after["neutral_clock_and_vacuum_given_bath_mode"]
            bound[width] = {
                "joint_model_weight": value,
                "lower": max(0.0, sqrt(value)-error)**2,
                "upper": min(1.0, (sqrt(value)+error)**2),
            }
        controls[kind] = {**record, "joined_native_probe_continuation": bound}
    return controls


def contrasts(controls, widths, herald_allowance):
    bound = {}
    for width in widths:
        def outcome(name, endpoint):
            return controls[name]["joined_native_probe_continuation"][width][endpoint]
        difference = outcome("parent", "lower") - max(outcome(k, "upper") for k in ("cold", "cut"))
        per_herald_launch = difference/2 - 2*herald_allowance
        if per_herald_launch <= 0 or outcome("injected", "lower") <= 0:
            raise ArithmeticError("A native joint light event or live-detector standard failed")
        bound[width] = {"excess_per_hot_start": difference,
                        "excess_per_original_rail_and_exchange_launch": per_herald_launch}
    return bound


def one_guide(length, compile_reader, calendar, parity, far, verify, apparatus, saved, meter):
    board, rails, degrees, pins = calendar.geometry(length)
    setup = calendar.calibrated(1)
    a, b = setup.intra, setup.inter * calendar.ORDERING
    live, cut = (period(length, a, b, severed) for severed in (False, True))
    full_reference = apparatus.Guide(length, "native", 1)
    cut_reference = apparatus.Guide(length, "native", 0)
    np.testing.assert_allclose(live, full_reference.r, atol=2e-15, rtol=0)
    np.testing.assert_allclose(cut, cut_reference.r, atol=2e-15, rtol=0)
    bath_step = cut[2:, 2:]
    levels, modes, vacuum = basis(bath_step)
    parent_ground = np.array([[0., 1.], [-1., 0.]])
    cold = np.zeros((2*length, 2*length))
    cold[:2, :2], cold[2:, 2:] = parent_ground, vacuum
    np.testing.assert_allclose(cold, cut_reference.c, atol=TOL, rtol=0)
    bench = parity.source_pulse(board, rails, degrees, pins)
    lowest = flip_word(vacuum, modes[:, 0].real)
    np.testing.assert_allclose(bath_step @ lowest @ bath_step.T, lowest, atol=TOL, rtol=0)
    cutoff_phase = 0.1*a  # Existing spectral threshold from the independent isolated parent.
    if not (0 < levels[0] < cutoff_phase < levels[1]):
        raise ArithmeticError("The bath-only mode is not isolated by the published phase window")
    reader = None
    bath_error = 0.0
    if compile_reader:
        bath = SimpleNamespace(n=length - 1, r=bath_step, modes=modes, c=vacuum)
        reader = parity.analyzer(bath, rails[2:], degrees[2:], board)
        bath_error = reader["forward_operator_rounding_allowance"] + reader["inverse_operator_rounding_allowance"]
    meter_schedules = bath_exchange_meters(board, rails, degrees, pins, calendar, verify)
    all_bits_read_roundoff = sum(
        max(outcome["branch_operator_residual"] for outcome in m["outcomes"]) + 2e-13
        for m in meter_schedules
    )

    left_dwell, native_end_error = bath_end_compensation(setup, degrees[2:], verify, calendar)
    bath_period = setup.period + left_dwell
    energy = ordinary_energy(degrees[2:], setup, lowest, vacuum, verify, left_dwell)
    full_mode = flip_word(full_reference.c, full_reference.modes[:, 0].real)
    full_bench = ordinary_energy(degrees, setup, full_mode, full_reference.c, verify)
    np.testing.assert_allclose(full_bench, saved["ordinary_energy"]["ordinary_one_mode_minus_vacuum"],
                               atol=2e-9, rtol=0)
    energy_cutoff = saved["ordinary_energy"]["ordinary_light_cutoff"]
    isolated = verify.blank(degrees[:2])[1:3, 1:3]
    native_ordinary_parent_gap = float(np.diff(np.linalg.eigvalsh(isolated))[0] * a/setup.period)
    np.testing.assert_allclose(energy_cutoff, .1*native_ordinary_parent_gap, atol=2e-14, rtol=0)
    assert 0 < energy < energy_cutoff
    transfer = {str(w): positive_clock_transfer(lowest, vacuum, levels, modes, setup, w, cutoff_phase)
                for w in (2, 3)}
    for width, written in transfer.items():
        site = len(degrees) - 2*int(width) - 1
        written["opening_physical_degrees"] = degrees[site:site + 2]
        written["opening_native_column_error"] = native_opening_check(
            setup, written["opening_physical_degrees"], verify,
        )
    parent_meter = far.exchange_instrument(setup, degrees[0])
    prep_error = saved["physical_separate_parent_and_cold_reservoir_preparation"][
        "inverse_operator_rounding_allowance"
    ]
    # The local phases and link echoes have exact column identities. Their
    # numerical allowances are accumulated by a norm bound for products.
    physical_word_roundoff = (2*length + 1)*(native_end_error + 2e-13)
    maximum_clock_exposures = 2*4*(PHASE_LABELS-1)
    clock_guard_error = maximum_clock_exposures*physical_word_roundoff
    numeric_error = 4e-10
    # The calibrated parent projector and locally compiled bath analyzer act
    # on disjoint factors. Native remainder terms use contraction in amplitude.
    # The bath-only forward analyzer acts once before the parent read and
    # once to acquire the final terminal vacuum. Its inverse restores the
    # retained word between the compatible reads and the opened aperture.
    terminal_error = 0.0 if reader is None else reader["forward_operator_rounding_allowance"]
    read_error = (prep_error + parent_meter["largest_projector_difference"] + bath_error
                  + terminal_error + 2*all_bits_read_roundoff + setup.open_error + numeric_error)
    allowance = {
        "source_preparation_amplitude": prep_error,
        "parent_read_amplitude": parent_meter["largest_projector_difference"],
        "bath_forward_and_inverse_before_opening_amplitude": bath_error,
        "terminal_bath_vacuum_amplitude": terminal_error,
        "all_native_exchange_bit_reads_amplitude": 2*all_bits_read_roundoff,
        "aperture_implementation_amplitude": setup.open_error,
        "closed_clock_word_amplitude": clock_guard_error,
        "per_closed_period_roundoff": physical_word_roundoff,
        "remaining_arithmetic_amplitude": numeric_error,
        "per_cut_period": 2*atan2(setup.g.imag, setup.g.real),
        "total_for_compiled_composition": read_error + clock_guard_error,
    }
    herald_error = meter["native_parent_meter"]["per_exchange_and_later_event_probability_allowance"]

    motion_rows = {}
    product_rows = {}
    product_reference = np.kron(np.eye(length), parent_ground)
    for hold in (4, 9):
        gate_allowance = dict(allowance)
        gate_allowance["total_for_compiled_composition"] += hold*length*physical_word_roundoff
        controls = one_appointment(cold, live, cut, lowest, bench["packet_site"],
                                   hold*length, gate_allowance, transfer)
        motion_rows[str(hold)] = {
            "arms": controls,
            "contrasts": contrasts(controls, transfer, herald_error),
        }
        # Retain the same source allowance for the independently prepared
        # plus-word product rather than taking credit for a tighter budget.
        product = one_appointment(product_reference, live, cut, lowest, bench["packet_site"],
                                  hold*length, gate_allowance, transfer)
        product_rows[str(hold)] = {
            "arms": product,
            "contrasts": contrasts(product, transfer, herald_error),
        }
    return {"isolated_bath_phase_frequency": float(levels[0]/bath_period),
            "isolated_next_bath_phase_frequency": float(levels[1]/bath_period),
            "parent_cutoff_in_phase_frequency": float(cutoff_phase/setup.period),
            "isolated_bath_ordinary_energy": energy,
            "ordinary_light_cutoff": energy_cutoff,
            "independent_full_guide_energy_check": full_bench,
            "isolated_bath_corrected_period": bath_period,
            "bath_left_private_reference_duration": left_dwell,
            "bath_4_rail_guard_column_residual": native_end_error,
            "bath_only_native_analyzer": reader,
            "bath_exchange_bit_meters": meter_schedules,
            "conditional_bath_mode_aperture_and_clock_laws": transfer,
            "physical_composition_allowances_include_compiled_reader": compile_reader,
            "amplitude_allowances_before_flight": allowance,
            "herald_probability_allowance_per_exchange_sign": herald_error,
            "exposed_appointments": motion_rows,
            "matched_isolated_product_exposed_appointments": product_rows}


def run(root, compile_reader):
    sys.path.insert(0, str(root))
    from model.candidate_laws.interval_echo.openwave.row_20_electric.guard_echo import verify
    from model.candidate_laws.interval_echo.openwave.row_20_electric.guard_echo.short import calendar, parity, far
    from model.candidate_laws.interval_echo.openwave.row_09_neutral.critical_emission import apparatus

    source = Path(calendar.__file__).parent
    saved_bytes = (source / "results.json").read_bytes()
    meter_bytes = (source / "parent_preparation/records.json").read_bytes()
    saved = json.loads(saved_bytes)
    meter = json.loads(meter_bytes)
    raw_sha = sha256(saved_bytes).hexdigest()
    assert meter["input_sha256"] == raw_sha
    expected = [(z, q, 0.25) for z in (1, -1) for q in (1, -1)]
    calibrated = meter["native_parent_meter"]
    actual = [(row["rail"], row["exchange"], row["probability_from_lower_parent"])
              for row in calibrated["four_initial_records"]]
    assert actual == expected
    assert 4*calibrated["max_branch_operator_discrepancy"] < calibrated[
        "per_exchange_and_later_event_probability_allowance"
    ]
    panels = {
        str(n): one_guide(n, compile_reader, calendar, parity, far, verify, apparatus,
                          saved["panels"]["1"]["finite_guide_records"][str(n)], meter)
        for n in LENGTHS
    }
    return {
        "scope": "exposed full-duty short calendars, independently chosen cut-bath exchange word",
        "source_sha256": {"compact_native_archive": raw_sha,
                           "native_parent_preparation": sha256(meter_bytes).hexdigest()},
        "ordered_same_launch_records": [
            "record the isolated source's launch exchange sign, hot or cold",
            "allow the complete connected or cut short-calendar flight",
            "shutter the first link and record the complete isolated-bath exchange word by the compiled bath analyzer",
            "record the remnant parent exchange sign on its own rails",
            "restore the retained bath word with the positive-time reverse analyzer, keeping the first link closed",
            "record both aperture charges and their native external probe return",
            "read all four eligible diagonal clock labels and the complete bath vacuum word",
        ],
        "direct_count_draws": False,
        "panels": panels,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--compile-reader", action="store_true")
    args = parser.parse_args()
    print(json.dumps(run(args.root.resolve(), args.compile_reader), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
