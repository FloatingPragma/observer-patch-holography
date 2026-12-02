"""Coherent comparison for the declared frame gateway before it reads the ports.

On count sectors with contrast at least two the registered writer moves one
fermion from the fuller code to the other code. In their common chart, a
vacuum receiver gives one orthogonal output for each occupied giver mode.
Each output identifies its input by returning the received mode. With a
nonempty receiver the only eligible counts are (3,1) in dimension three.
Here the giver is full and its missing output mode identifies the transferred
mode. Deleting it from the receiver recovers the input. Thus distinct input
columns have disjoint support and each has squared norm n-m. A unitary change
of receiver chart acts by its exterior powers on the input and output and
preserves this Gram identity. Tensoring the normalized write with any
reference identity preserves inner products on the entire count sector.

The comparison can retain the two signed input contrasts, as the registered
gateway does. Within a contrast, distinct input count pairs have different
total counts and orthogonal outputs. Different contrasts have orthogonal
pointer records. Consequently the direct sum of the signed writes and idle
blocks is an isometry with the pointers retained. Each event needs fresh
pointer capacity. This is a gateway-level construction.
"""
from functools import lru_cache
from itertools import combinations, product
from math import comb

import numpy as np

from . import gateways, law, turns


def _count(value, dimension):
    if isinstance(value, bool) or not isinstance(value, (int, np.integer)) or not 0 <= value <= dimension:
        raise ValueError('a local count must be an integer in the framed code')
    return int(value)


def output_counts(left, right):
    left, right = (_count(n, max(gateways.LIMIT.values())) for n in (left, right))
    move = int(left - right >= 2) - int(right - left >= 2)
    return left - move, right + move


def write_block(chart, left, right):
    """Normalized map in left-then-right exterior bases, with the chart from left to right."""
    chart = np.asarray(chart, dtype=complex)
    if chart.ndim != 2:
        raise ValueError('the frame gateway chart must be a matrix')
    d = chart.shape[0]
    if d not in (2, 3) or chart.shape != (d, d) or not np.allclose(
            chart.conj().T @ chart, np.eye(d), atol=1e-10, rtol=0):
        raise ValueError('the frame gateway requires a unitary chart of dimension two or three')
    left, right = (_count(n, d) for n in (left, right))
    if abs(left - right) <= 1:
        return np.eye(comb(d, left) * comb(d, right))

    forward = left > right
    change = chart if forward else chart.conj().T
    n, m = max(left, right), min(left, right)
    sectors = [tuple(combinations(range(d), k)) for k in range(d + 1)]
    give, take = sectors[n - 1], sectors[m + 1]
    matrix = np.zeros((len(give), len(take), len(sectors[n]), len(sectors[m])), complex)
    for i, giver in enumerate(sectors[n]):
        for j, receiver in enumerate(sectors[m]):
            for k, mode in enumerate(giver):
                row = give.index(giver[:k] + giver[k + 1:])
                for target in range(d):
                    if target in receiver:
                        continue
                    col = take.index(tuple(sorted((*receiver, target))))
                    sign = (-1) ** (n - 1 - k + sum(site < target for site in receiver))
                    matrix[row, col, i, j] += sign * change[target, mode]
    if not forward:
        matrix = matrix.transpose(1, 0, 3, 2)
    a, b, x, y = matrix.shape
    return matrix.reshape(a * b, x * y) / np.sqrt(n - m)


@lru_cache(maxsize=None, typed=True)
def _port_frame(species, count):
    """Embedding of the exterior code into all sorted port subsets by matrix minors."""
    if species not in law.FRAMED:
        raise ValueError('the gateway requires a framed species')
    basis = turns.code(species)
    count = _count(count, basis.shape[1])
    if count == 0:
        return np.ones((1, 1))
    modes = list(combinations(range(basis.shape[1]), count))
    return np.array([[np.linalg.det(basis[np.ix_(ports, cols)]) for cols in modes]
                     for ports in gateways.SUBSETS[count]])


def port_probabilities(species, left, right, state):
    """Joint port law of a normalized state, with an optional trailing reference index."""
    first, second = _port_frame(species, left), _port_frame(species, right)
    state = np.asarray(state)
    if state.ndim not in (1, 2) or state.size == 0 or state.shape[0] != first.shape[1] * second.shape[1]:
        raise ValueError('the state must have one row per joint code basis state')
    if not np.isclose(np.vdot(state, state), 1, atol=1e-10, rtol=0):
        raise ValueError('a normalized joint state and reference are required')
    code = state.reshape(first.shape[1], second.shape[1], -1)
    amplitudes = np.einsum('pi,qj,ijr->pqr', first, second, code, optimize=True)
    return (np.abs(amplitudes) ** 2).sum(axis=2)


class _PortLaw:
    """Read the complete categorical law supplied to the registered sampler."""
    def choice(self, size, *, p):
        self.p = np.array(p).reshape(size)
        return int(np.argmax(p))


def _require_close(actual, expected):
    error = float(np.max(np.abs(actual - expected)))
    if not np.isfinite(error) or error > 1e-10:
        raise ArithmeticError(f'frame gateway comparison residual {error}')


def write_audit():
    """Check all count blocks on all proper charts and one port preparation per signed write."""
    report = {}
    for species in law.FRAMED:
        d = turns.code(species).shape[1]
        frames = [_port_frame(species, n) for n in range(d + 1)]
        for frame in frames:
            _require_close(frame.conj().T @ frame, np.eye(frame.shape[1]))
        blocks = writes = entries = 0
        maps, _, inverse, _ = gateways.group()
        for i, rotation in enumerate(maps):
            chart = turns.rotation_on_code(rotation, (species,))
            back = turns.rotation_on_code(maps[inverse[i]], (species,))
            for left, right in product(range(d + 1), repeat=2):
                matrix = write_block(chart, left, right)
                _require_close(matrix.conj().T @ matrix, np.eye(matrix.shape[1]))
                blocks += 1
                if abs(left - right) <= 1:
                    continue
                # The first sorted port subset on each side is a registered
                # port preparation. Every possible output port subset enters.
                a, b = output_counts(left, right)
                state = np.kron(frames[left][0].conj(), frames[right][0].conj())
                state /= np.linalg.norm(state)
                observed = port_probabilities(species, a, b, matrix @ state)
                sampler = _PortLaw()
                n, m = max(left, right), min(left, right)
                gateways.write_and_read(species, gateways.SUBSETS[n][0], gateways.SUBSETS[m][0],
                                        chart if left > right else back, sampler)
                expected = observed if left > right else observed.T
                _require_close(expected.ravel(), sampler.p)
                _require_close(expected.sum(), 1)
                writes += 1
                entries += expected.size
        report[species.name] = {'count_blocks': blocks, 'signed_write_comparisons': writes,
                                'output_port_probabilities_compared': entries}
    return report


@lru_cache(maxsize=1)
def _read_again():
    """Conditional distribution of the next native read at each of the twelve reported ports."""
    sampler = _PortLaw()
    rows = []
    for port in range(law.PORTS):
        _, norm = gateways.read(law.B, (port,), sampler)
        _require_close(norm, 1)
        rows.append(sampler.p)
    return np.array(rows)


def split_pair_records(rotation, *, from_right=False, exchange=False):
    """Four port records for a full doublet split. Both endpoints use the left chart.

    Axes give the first left and right ports, then the second left and right
    ports. The fair exchange bit determines which local output belongs to
    each observer. The second read acts on each recorded port's own state.
    """
    rotation = tuple(rotation)
    if rotation not in gateways.group()[0]:
        raise ValueError('the two endpoints require a proper frame gateway chart')
    back = tuple(np.argsort(rotation))
    donor_chart = turns.rotation_on_code(back if from_right else rotation, (law.B,))
    sampler = _PortLaw()
    gateways.write_and_read(law.B, (0, 1), (), donor_chart, sampler)
    raw = sampler.p.reshape(law.PORTS, law.PORTS)
    in_local_order = raw.T if from_right else raw
    # Right port rotation[q] carries the same chart label as left port q.
    first = in_local_order[:, list(rotation)]
    if exchange:
        first = first.T
    again = _read_again()
    right_again = again[np.ix_(rotation, rotation)]
    return first[:, :, None, None] * again[:, None, :, None] * right_again[None, :, None, :]


def feedforward_records(rotation, *, from_right=False, exchange=False, reply='opposite'):
    """Four port readings with a classical message sent before the receiver prepares its ray.

    The giver prepares a uniform mixture of the twelve owned rays and measures its port.
    Its label selects an owned ray in the receiver's chart. Both then continue from their
    own measured rays. All four indices are in the left observer's chart.
    """
    rotation = tuple(rotation)
    if rotation not in gateways.group()[0]:
        raise ValueError('the two endpoints require a proper frame gateway chart')
    again = _read_again()
    initial = again.mean(axis=0)
    # The antipode is the unique owned ray that never returns the given label.
    target_labels = np.argsort(rotation) if from_right else np.asarray(rotation)
    if reply == 'opposite':
        response = again[np.argmin(again, axis=1)[target_labels]]
    elif reply == 'parallel':
        response = again[target_labels]
    elif reply == 'unreported':
        response = np.broadcast_to(initial, again.shape)
    else:
        raise ValueError('unknown first-port response')
    joint = initial[:, None] * response  # native giver and receiver labels
    first = joint[list(rotation)].T if from_right else joint[:, list(rotation)]
    if exchange:
        first = first.T
    right_again = again[np.ix_(rotation, rotation)]
    return np.einsum('pq,pr,qs->pqrs', first, again, right_again)


def coincidence_audit():
    """Read the premeasurement singlet and the reread product outputs on every gateway chart."""
    basis = turns.code(law.B)
    own = np.array([gateways.own(law.B, q) for q in range(law.PORTS)])
    overlap = np.abs(own.conj() @ own.T) ** 2
    effects = np.einsum('pi,pj->pij', basis.conj(), basis)
    equal_ports = sum(np.kron(e, e) for e in effects)
    swap = np.eye(4).reshape(2, 2, 2, 2).swapaxes(0, 1).reshape(4, 4)
    _require_close(equal_ports, (np.eye(4) + swap) / 18)
    # The swap expectation on a product equals the squared ray overlap.
    # Orthogonal and identical real port preparations attain both extrema.
    separable = _read_again() @ _read_again().T
    _require_close(separable, (1 + overlap) / 18)
    _require_close(separable.min(), 1 / 18)
    _require_close(separable.max(), 1 / 9)
    if (np.abs(_port_frame(law.B, 2)) <= 1e-10).any():
        raise ArithmeticError('a two-port preparation has no filled-code component')

    arms = 0
    for rotation in gateways.group()[0]:
        for from_right, exchange in product((False, True), repeat=2):
            records = split_pair_records(rotation, from_right=from_right, exchange=exchange)
            _require_close(records, feedforward_records(rotation, from_right=from_right, exchange=exchange))
            first = records.sum(axis=(2, 3))
            second = records.sum(axis=(0, 1))
            _require_close(records.sum(), 1)
            _require_close(first, (1 - overlap) / 72)
            _require_close(first.trace(), 0)
            _require_close(second.trace(), 2 / 27)
            arms += 1
    for reply, coincidence in (('parallel', 1 / 6), ('unreported', 1 / 12)):
        control = feedforward_records(tuple(range(law.PORTS)), reply=reply)
        _require_close(control.sum(), 1)
        _require_close(control.sum(axis=(2, 3)).trace(), coincidence)
    return {'charts_directions_and_bits': arms, 'joint_four_port_entries': arms * law.PORTS ** 4,
            'classical_feedforward': {'matching_four_port_laws': arms, 'parallel_reply_coincidence': '1/6',
                                      'unreported_first_port_coincidence': '1/12'},
            'coincidence_on_write': '0', 'separable_minimum': '1/18', 'separable_maximum': '1/9',
            'coincidence_on_reread': '2/27'}
