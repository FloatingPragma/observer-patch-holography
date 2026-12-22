"""Full native binary-port checks, independent of the long-guide decoder."""

from itertools import product
from math import atan2, sqrt

import numpy as np
from scipy.linalg import expm, schur

from .. import energy_audit, recurrence, verify
from . import calendar


def left_action(op, sites, array, width):
    order = (*sites, *(i for i in range(width) if i not in sites), width)
    shape = [2] * width + [array.shape[-1]]
    factors = array.reshape(shape).transpose(order)
    result = op @ factors.reshape(len(op), -1)
    return result.reshape(factors.shape).transpose(np.argsort(order)).reshape(array.shape)


def rail_wait(d, time):
    return -1j * time * np.diag([0, verify.private(d, 2)])


def small_native(p, degrees, terminal=False):
    """All binary words, including unbalanced dimers and both ancillary rails."""
    n = len(degrees)
    all_degrees = (*degrees, 5, 5)
    width = len(all_degrees)
    value, derivative = np.eye(2**width, dtype=complex), np.zeros((2**width, 2**width), complex)

    def step(sites, generator):
        nonlocal value, derivative
        op = expm(generator)
        derivative = (left_action(op, sites, derivative, width) +
                      left_action(generator @ op, sites, value, width))
        value = left_action(op, sites, value, width)

    def wait(port, time):
        step((port,), rail_wait(all_degrees[port], time))

    def link(a, b, time):
        term = verify.blank((all_degrees[a], all_degrees[b]))
        step((a, b), -1j * time * term)

    def echo(a, b, duration, delay):
        for _ in range(2):
            link(a, b, duration / 2)
            for i in (a, b):
                wait(i, delay)

    for i in range(0, n, 2):
        link(i, i + 1, p.intra)
    for i in (n, n + 1):
        wait(i, p.intra)
    intra = value

    common = max(p.wait, p.open_wait) if terminal else p.wait
    opening = n - 5
    for i in range(1, n - 1, 2):
        if terminal and i == opening:
            for j in (i, i + 1):
                wait(j, p.open_wait)
            link(i, i + 1, p.inter)
            for j in (i, i + 1):
                wait(j, 2 * common - p.open_wait)
        else:
            echo(i, i + 1, p.inter, p.wait)
            for j in (i, i + 1):
                wait(j, 2 * (common - p.wait))
    for i in (0, n - 1, n, n + 1):
        wait(i, p.inter + 2 * common)

    echo(0, n, p.tip, p.tip_wait)
    echo(n - 1, n + 1, p.tip, p.tip_wait)
    for i in range(1, n - 1):
        wait(i, p.tip + 2 * p.tip_wait)
    return intra, value, 1j * value.conj().T @ derivative, opening


def check(p):
    _, rail_addresses, deg, pins = calendar.geometry(3)
    n = len(deg) // 2
    width = len(deg) + len(pins)
    a, whole, integral, opening = small_native(p, deg)
    words = np.asarray(list(product((0, 1), repeat=width)))
    pinned = (words[:, -2:] == 1).all(axis=1)
    normal = (words[:, 0:-2:2] != words[:, 1:-2:2]).all(axis=1) & pinned
    stock = (words[:, :-2].sum(axis=1) == n) & pinned
    q = words[stock]
    ordering = (q[:, 1:-3:2] != q[:, 2:-2:2]).sum(axis=1)
    expected = np.exp(-1j * calendar.ORDERING * p.inter * ordering)[:, None] * a[np.ix_(stock, stock)]
    kept = whole[np.ix_(stock, stock)]
    common = kept[0, 0] / expected[0, 0]
    np.testing.assert_allclose(kept, common * expected, atol=calendar.TOLERANCE, rtol=0)
    np.testing.assert_allclose(whole[np.ix_(~stock, stock)], 0, atol=calendar.TOLERANCE, rtol=0)

    _, opened, _, _ = small_native(p, deg, terminal=True)
    mixed = np.eye(4, dtype=complex)
    mixed[1:3, 1:3] = [[p.survival, -1j * p.exchange], [-1j * p.exchange, p.survival]]
    nominal = left_action(mixed, (opening, opening + 1), whole, width)
    assert p.wait >= p.open_wait
    # All native transformations preserve the two parked loads as well as
    # the total signed inventory, including the leaking dimer continuations.
    eps = float(np.linalg.norm((opened - nominal)[:, stock], ord=2))
    assert eps <= p.open_error + calendar.TOLERANCE
    np.testing.assert_allclose(opened[np.ix_(~stock, stock)], 0, atol=calendar.TOLERANCE, rtol=0)

    deg_mask = np.array([*deg, 5, 5]) == 5
    after_open = opened[np.ix_(stock, normal)]
    # For three dimers the inner affected dimer is the only degree-five dimer.
    # Both parked reference doubles are invariant under the complete period.
    affected_q = 2 * (q[:, 2:4].sum(axis=1) - 1)
    absolute_phase = -calendar.REFERENCE * (np.pi / 64) * q[:, deg_mask].sum(axis=1)
    base_phase = -calendar.REFERENCE * (np.pi / 64) * 3
    np.testing.assert_allclose(
        np.exp(1j * (absolute_phase - base_phase)),
        np.exp(-1j * calendar.REFERENCE * (np.pi / 64) * affected_q / 2),
        atol=calendar.TOLERANCE, rtol=0,
    )
    charged = [float((abs(after_open[affected_q == s])**2).sum()) for s in (-2, 2)]
    assert min(charged) > 0

    aa = a[np.ix_(normal, normal)]
    uu = whole[np.ix_(normal, normal)]
    bb = uu @ aa.conj().T
    Z, X, Y = recurrence.Z, recurrence.X, recurrence.Y
    north = np.kron(Y, np.eye(4))
    across = np.kron(np.kron(X, Z), recurrence.IDENTITY)
    btapes = [recurrence.two_sign_law(bb, source, north) for source in (north, across)]
    b_angle = atan2(recurrence.signed_product(btapes[1]), recurrence.signed_product(btapes[0]))

    _, parent_addresses, parent_degrees, parent_pins = calendar.geometry(1, parent=True)
    parent_a, parent_period, parent_work, _ = small_native(p, parent_degrees)
    parent_bits = np.asarray(list(product((0, 1), repeat=4)))
    parent = (parent_bits[:, 0] != parent_bits[:, 1]) & (parent_bits[:, -2:] == 1).all(axis=1)
    parent_a = parent_a[np.ix_(parent, parent)]
    atapes = [recurrence.two_sign_law(parent_a, source, Z) for source in (Z, Y)]
    a_angle = atan2(-recurrence.signed_product(atapes[1]), recurrence.signed_product(atapes[0]))
    p_vec = np.array([[1, 1], [1, -1]]) / sqrt(2)
    obs = np.diag(p_vec @ parent_period[np.ix_(parent, parent)] @ p_vec)
    phase = float(-np.angle(obs[1] / obs[0]))
    parent_energy = np.diag(p_vec @ parent_work[np.ix_(parent, parent)] @ p_vec).real
    np.testing.assert_allclose(parent_energy[1] - parent_energy[0], phase, atol=calendar.TOLERANCE, rtol=0)

    # The calibrated angles predict the entire native string action.
    r = recurrence.heisenberg(n, a_angle, b_angle)
    strings = np.array([recurrence.register_operator(n, i, axis)
                        for i in range(n) for axis in (Z, Y)])
    for row, op in zip(r, strings, strict=True):
        np.testing.assert_allclose(uu.conj().T @ op @ uu,
                                   np.einsum("i,ijk->jk", row, strings),
                                   atol=calendar.TOLERANCE, rtol=0)

    # Subtract the common temporal phase before ordering the small,
    # independently diagonalized native mode and vacuum reference.
    shift = common * aa[0, 0] / abs(aa[0, 0])
    shift *= np.exp(-0.5j * calendar.ORDERING * p.inter * (n - 1))
    phases, frame = schur(uu / shift, output="complex")
    index = np.argsort(-np.angle(phases.diagonal()))
    vac, child = frame[:, index[:2]].T
    k = integral[np.ix_(normal, normal)]
    integrated = float((np.vdot(child, k @ child) - np.vdot(vac, k @ vac)).real)
    duty = 1 if np.isclose(p.inter / p.intra, 2 / 65) else 0.5
    reference = energy_audit.mode_energy(deg, duty)["elapsed_integral_short_and_echoed_ordering"]
    np.testing.assert_allclose(integrated, reference, atol=calendar.TOLERANCE, rtol=0)
    return phase, (float(a_angle), float(b_angle)), {
        "parent_calibration_rails": parent_addresses,
        "parent_calibration_pins": parent_pins,
        "parent_ordinary_gap_times_full_period": parent_energy[1] - parent_energy[0],
        "direct_three_dimer_rails": rail_addresses,
        "direct_three_dimer_pins": pins,
        "physical_terminal_opening_operator_error": eps,
        "charged_word_output_weight_sum_by_sign": charged,
        "ordinary_integral_direct": integrated,
        "ordinary_integral_from_contact_comparison": reference,
        "signed_pulse_calibration": {"intra": atapes, "inter": btapes},
    }
