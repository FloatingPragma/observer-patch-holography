"""Comparison link laws on cells whose registered loads can cross a gateway.

Each oriented external seam owns one cyclic signed-export register. Its ends
add opposite signs of that register at their gateway ports when forming the
link field. Internal registered moves use the original law. For comparison,
an alternative with no export memory distributes the cell's deficit equally.
"""
from functools import lru_cache
from math import gcd, lcm
from numbers import Integral

import numpy as np
import sympy as sp
from scipy.linalg import expm

from . import law


def _integer(value):
    return isinstance(value, Integral) and not isinstance(value, (bool, np.bool_))


def _vector(values, *, physical=False):
    values = tuple(values)
    if len(values) != law.PORTS or any(not _integer(n) for n in values):
        raise ValueError('expected twelve integer port entries')
    if physical and any(n < 0 or n > 2 for n in values):
        raise ValueError('registered loads must be 0, 1 or 2')
    return tuple(int(n) for n in values)


@lru_cache(maxsize=1)
def face_incidence():
    """Oriented face-seam incidence and unsigned face-port incidence of the cell."""
    seams, faces = law.CELL_SEAMS, law.faces()
    index = {edge: k for k, edge in enumerate(seams)}
    curl, incidence = sp.zeros(len(faces), len(seams)), sp.zeros(len(faces), law.PORTS)
    for row, face in enumerate(faces):
        for u, v in zip(face, face[1:] + face[:1]):
            curl[row, index[min(u, v), max(u, v)]] = 1 if u < v else -1
            incidence[row, u] = 1
    return sp.ImmutableMatrix(curl), sp.ImmutableMatrix(incidence)


@lru_cache(maxsize=1)
def _chart_map():
    """Return P and integer numerators so the registered link turns equal numerators/P.

    On the oriented closed cell curl C has the constants as its left kernel.
    C.T (C C.T + 11.T)^(-1) is its least-norm inverse on mean-zero face
    sources. The other summand is the registered table for the mean load.
    """
    seams = law.CELL_SEAMS
    curl, incidence = face_incidence()
    face_count = curl.rows
    if curl.rank() != face_count - 1 or any(sp.ones(1, face_count) * curl):
        raise ArithmeticError('the cell does not have the declared closed face incidence')
    deviation = sp.eye(law.PORTS) - sp.ones(law.PORTS) / law.PORTS
    source = incidence * deviation
    inverse = curl.T * (curl * curl.T + sp.ones(face_count)).inv()
    if curl * inverse * source != source:
        raise ArithmeticError('the deviation has no exact face potential')
    baseline = sp.Matrix([int(law.UNIT_LINKS[a, b]) for a, b in seams])
    turns = (3 * baseline * sp.ones(1, law.PORTS) / law.PORTS + inverse * source) / 60
    winding = (curl * baseline - sp.ones(face_count, 1)) / 20
    if (any(not z.is_Integer for z in winding)
            or 60 * curl * turns != incidence + 5 * winding * sp.ones(1, law.PORTS)):
        raise ArithmeticError('the link map does not give the native closed-surface flux')
    period = lcm(law.PORTS, *(int(entry.q) for entry in turns))
    numerators = np.array(turns * period, dtype=np.int64)
    numerators.setflags(write=False)
    return period, numerators


def link_period():
    """Least independent coordinate period preserving admissibility and every fixed-chart link."""
    return _chart_map()[0]


def completed_links(loads, exports):
    """Local source from physical ternary loads and signed exports, in units of 2 pi / 60."""
    loads, exports = _vector(loads, physical=True), _vector(exports)
    period, numerators = _chart_map()
    virtual = np.asarray([(n + e) % period for n, e in zip(loads, exports)], dtype=np.int64)
    if int(virtual.sum()) % law.PORTS:
        raise ValueError('the flux preparation requires a compensated total divisible by twelve')
    units = 60 * ((numerators @ virtual) % period) / period
    table = np.zeros((law.PORTS, law.PORTS))
    for (p, q), y in zip(law.CELL_SEAMS, units, strict=True):
        table[p, q], table[q, p] = y, -y
    return table


def completed_cost(species, loads, exports):
    if species not in law.FRAMED:
        raise ValueError('a framed species is required')
    return law.framed_cell_cost_from_links(species, completed_links(loads, exports))


def uniform_cost(species, loads):
    """Stateless comparison; choose the higher multiple of twelve at a tie."""
    if species not in law.FRAMED:
        raise ValueError('a framed species is required')
    loads = np.asarray(_vector(loads, physical=True))
    total = int(loads.sum())
    level = (total + law.PORTS // 2) // law.PORTS
    return law.framed_cell_cost(species, loads - (total / law.PORTS - level))


def completed_seam(species, p, q, loads, exports, operation):
    """Conditional framed write, echo or local Hamiltonian, including all written memories.

    Rephase each target and source load state by exp(-i theta * left-load).
    The quotient gives exp(i theta * delivered-load) on each transfer.
    """
    if species not in law.FRAMED or not _integer(p) or not _integer(q) or tuple(sorted((p, q))) not in law.CELL_SEAMS:
        raise ValueError('expected a framed species and an internal cell seam')
    base = law.seam_at(0, species.rule, species.kappa)
    if operation not in ('write', 'echo', 'generator'):
        raise ValueError('expected write, echo or generator')
    units = completed_links(loads, exports)[p, q]
    theta = 2 * np.pi * species.load * units / 60 + np.pi * (species.load * int(law.UNIT_LINKS[p, q]) % 2)
    phases = np.exp(-1j * theta * np.array([a for a, _ in base.loads]))
    if operation == 'write':
        return (np.tile(phases, len(base.labels))[:, None] * base.W) * phases.conj()[None, :]
    full = np.tile(phases, 1 + len(base.labels))
    op = base.U if operation == 'echo' else base.h
    return (full[:, None] * op) * full.conj()[None, :]


def record_transfer(coin, contrast):
    """Signed export in a native blank-memory write, from the recorded pair."""
    if not _integer(coin) or coin not in (0, 1) or not _integer(contrast) or abs(int(contrast)) > 2:
        raise ValueError('expected a registered (coin, signed contrast) record')
    contrast = int(contrast)
    return (contrast + contrast % 2) // 2 - int(coin) * (contrast % 2)


def lifted_seam_action(operator, state, input_left, output_left=None):
    """Act on code amplitudes by counter residue, with an optional reference index.

    A matrix entry a→a' shifts the export by a−a'. This is conjugation
    of the ordinary operator times the counter identity by subtraction of the
    instantaneous left load (on its own input and output basis). The other
    endpoint sees the negative of the same counter. Native operators preserve
    total load, which keeps both effective link sources fixed on a crossing.
    """
    def basis(values):
        values = tuple(values)
        if not values or any(not _integer(n) or not 0 <= n <= 2 for n in values):
            raise ValueError('a native seam basis must list its left ternary loads')
        return np.asarray(values, dtype=int)

    left = basis(input_left)
    right = left if output_left is None else basis(output_left)
    op = np.asarray(operator)
    if op.shape != (len(right), len(left)) or not np.isfinite(op).all():
        raise ValueError('operator does not act between these two bases')
    period, result, trailing = link_period(), {}, None
    for counter, block in state.items():
        amplitudes = np.asarray(block)
        if not _integer(counter) or not 0 <= counter < period:
            raise ValueError('counter outside the cyclic register')
        if (amplitudes.ndim not in (1, 2) or amplitudes.shape[0] != len(left)
                or not amplitudes.size or not np.isfinite(amplitudes).all()):
            raise ValueError('invalid native amplitudes or reference')
        if trailing is not None and amplitudes.shape[1:] != trailing:
            raise ValueError('all counter branches require the same reference')
        trailing = amplitudes.shape[1:]
        for old in np.unique(left):
            for new in np.unique(right):
                out = op[np.ix_(right == new, left == old)] @ amplitudes[left == old]
                if np.any(out):
                    target = (int(counter) + int(old - new)) % period
                    if target not in result:
                        result[target] = np.zeros((len(right), *trailing), dtype=complex)
                    result[target][right == new] += out
    return result


def _close(actual, expected):
    np.testing.assert_allclose(actual, expected, atol=1e-11, rtol=0, equal_nan=False)


def _coherent_checks():
    """Keep the original seam basis as a reference and resolve the shifted counter on every column."""
    seam = law.seam_at(0, 'stack')
    loads = np.array(seam.loads, dtype=int)
    left, right = np.tile(loads.T, (1, 1 + len(seam.labels)))
    size, period = seam.dim, link_period()
    initial = np.eye(size) / np.sqrt(size)
    propagator = expm(-0.25j * seam.h)
    checked = {}
    for name, op in (('echo', seam.U), ('free_seam_at_quarter_exposure', propagator)):
        written = lifted_seam_action(op, {0: initial}, left)
        gram = np.zeros((size, size), complex)
        transfers = set()
        for residue, block in written.items():
            shift = residue if residue <= 2 else residue - period
            supports = (left[None, :] - left[:, None] == shift) & (right[:, None] - right[None, :] == shift)
            _close(block, np.where(supports, op, 0) / np.sqrt(size))
            if np.linalg.norm(block) > 1e-11:
                transfers.add(shift)
            gram += block.conj().T @ block
        _close(gram, np.eye(size) / size)
        returned = lifted_seam_action(op.conj().T, written, left)
        _close(returned[0], initial)
        for residue, block in returned.items():
            if residue:
                _close(block, np.zeros_like(block))
        checked[name] = sorted(transfers)

    branches = 0
    for column, (a, b) in enumerate(seam.loads):
        for record, (coin, contrast) in enumerate(seam.labels):
            entries = seam.kraus()[record][:, column]
            weight = np.sum(abs(entries) ** 2)
            if weight == 0:
                continue
            _close(weight, 0.5)
            outputs = np.flatnonzero(entries)
            if len(outputs) != 1 or contrast != a - b:
                raise ArithmeticError('the registered write has an unexpected pointer or load output')
            first, second = seam.loads[outputs[0]]
            k = record_transfer(coin, contrast)
            if k != a - first or k != second - b:
                raise ArithmeticError('export disagrees with a native crossing')
            branches += 1
    if branches != 2 * len(seam.loads):
        raise ArithmeticError('the registered write lost a branch')
    return {'native_write_branches': branches, 'memory_and_port_basis_dimension': size,
            'signed_exports_in_complete_basis': checked}


def run():
    period, numerators = _chart_map()
    periods = [period // gcd(period, *map(int, column)) for column in numerators.T]
    placements = [np.full(law.PORTS, n, dtype=int) for n in range(3)]
    for donor in range(law.PORTS):
        for receiver in range(law.PORTS):
            if donor != receiver:
                loads = np.ones(law.PORTS, dtype=int)
                loads[donor], loads[receiver] = 0, 2
                placements.append(loads)
    for loads in placements:
        for species in law.FRAMED:
            registered = law.framed_cell_cost(species, loads)
            _close(completed_cost(species, loads, [0] * law.PORTS), registered)
            _close(uniform_cost(species, loads), registered)

    # One period at one mouth leaves every fixed-chart seam phase unchanged.
    # Sixty units at that mouth leave every face holonomy unchanged. A
    # shorter single-coordinate period must pass both species' five faces.
    curl, incidence = face_incidence()
    for p in range(law.PORTS):
        turns = sp.Matrix([sp.Rational(int(n), period) for n in numerators[:, p]])
        face_error = curl * (60 * turns) - incidence[:, p]
        if any(not entry.is_Integer for entry in face_error):
            raise ArithmeticError('a sixty-unit displacement has nonintegral face holonomy')
        # Native level changes by five for a sixty-unit shift, so the real
        # curl differs from the prescribed face turn only by whole turns.
        if not any((60 * entry).q != 1 for entry in turns):
            raise ArithmeticError('the sixty-unit face period also preserved every seam')
    # Actual registered (2,0) to (1,1) write. At each end construct the
    # complete charged seam independently from the original placement's
    # native one-load hopping element and the echo dilation of its write.
    checked = 0
    for before_mouth in (2, 0):
        before = np.ones(law.PORTS, dtype=int)
        before[0], before[1] = before_mouth, 2 - before_mouth
        after = before.copy()
        after[0] = 1
        exports = np.zeros(law.PORTS, dtype=int)
        exports[0] = before_mouth - 1
        for species in law.FRAMED:
            cost = law.framed_cell_cost(species, before)
            base = law.seam_at(0, species.rule, species.kappa)
            charges = np.array([x for x, _ in base.loads])
            shifts = charges[None, :] - np.tile(charges, len(base.labels))[:, None]
            memory_cost = base.U @ base.h @ base.U
            for a, b in law.CELL_SEAMS:
                for p, q in ((a, b), (b, a)):
                    write = base.W * (-2 * cost[q, p]) ** shifts
                    echo = np.block([[np.zeros((len(charges), len(charges))), write.conj().T],
                                     [write, np.eye(len(write)) - write @ write.conj().T]])
                    for op, expected in (('write', write), ('echo', echo), ('generator', echo @ memory_cost @ echo)):
                        _close(completed_seam(species, p, q, after, exports, op), expected)
                        checked += 1
    return {'fixed_chart_register_period': period, 'independent_mouth_periods': periods,
            'same_face_holonomy_period_both_species': 60,
            'legal_zero_export_placements_compared': len(placements),
            'compensated_charged_seam_operators_compared': checked,
            'registered_crossing_lift': _coherent_checks()}
