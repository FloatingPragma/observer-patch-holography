"""Compile a finite one-way classical protocol for a pair of three-axis readers."""

from functools import lru_cache
from itertools import product

import numpy as np
from scipy.optimize import linprog

from . import NATIVE_TICKS, native_equal_ticks


LOTTERY = 1 << 52


def _projections(axis, shared_vectors):
    """Project two shared unit vectors on a single reader's unit axis."""
    axis, vectors = map(np.asarray, (axis, shared_vectors))
    if axis.shape != (3,) or vectors.shape[-2:] != (2, 3):
        raise ValueError("Expected one axis and pairs of three-dimensional unit vectors")
    for array in (axis, vectors):
        if array.dtype.kind not in "ifu" or not np.allclose(
            np.linalg.norm(array.astype(float), axis=-1), 1, atol=1e-12, rtol=0
        ):
            raise ValueError("Reader axes and shared directions must be real unit vectors")
    return vectors @ axis.astype(float)


def vector_choice(active_axis, shared_vectors):
    """Active reader's singlet sign and one-bit message for the two-vector protocol."""
    dots = _projections(active_axis, shared_vectors)
    bits = np.argmax(abs(dots), axis=-1)
    selected = np.take_along_axis(dots, bits[..., None], axis=-1)[..., 0]
    return np.where(selected >= 0, -1, 1), bits


def vector_read(held_axis, shared_vectors, bits):
    """Held reader's output from the received bit, shared vectors and its own axis."""
    dots = _projections(held_axis, shared_vectors)
    bits = np.asarray(bits)
    if bits.shape != dots.shape[:-1] or bits.dtype.kind not in "iu" or not np.isin(bits, (0, 1)).all():
        raise ValueError("One message bit is required for each shared pair")
    selected = np.take_along_axis(dots, bits[..., None], axis=-1)[..., 0]
    return np.where(selected >= 0, 1, -1)


def instructions(signs):
    """Encode a deterministic product table by an active sign, a bit, and two held words."""
    signs = np.asarray(signs)
    if signs.shape != (3, 3) or signs.dtype.kind not in "ifu" or not np.isin(signs, (-1, 1)).all():
        raise ValueError("Nine deterministic spin products required")
    active = signs[:, 0]
    words, messages = np.unique(active[:, None] * signs, axis=0, return_inverse=True)
    if len(words) > 2:
        raise ValueError("A single bit cannot name three different held words")
    return active, messages, words


@lru_cache(maxsize=1)
def vertices():
    rows = []
    for flat in product((-1, 1), repeat=9):
        table = np.array(flat, dtype=np.int8).reshape(3, 3)
        if len(set(map(tuple, table[:, :1] * table))) <= 2:
            rows.append(table)
    result = np.stack(rows)
    result.setflags(write=False)
    return result


def compile_lottery(target):
    """Fit no data: realize nine specified product means by a convex instruction bank."""
    target = np.asarray(target)
    if (target.shape != (3, 3) or target.dtype.kind not in "ifu"
            or not np.isfinite(target).all() or np.any(target < -1-1e-12) or np.any(target > 1+1e-12)):
        raise ValueError("Expected finite binary correlation coefficients")
    menu = vertices()
    system = np.vstack((np.ones(len(menu)), menu.reshape(-1, 9).T))
    solution = linprog(np.zeros(len(menu)), A_eq=system, b_eq=np.r_[1., target.ravel()],
                       method="highs-ds", options={"primal_feasibility_tolerance": 1e-10})
    if not solution.success:
        raise ValueError("Correlation table has no verified one-bit realization")
    weights = np.maximum(0., solution.x)
    support = np.flatnonzero(weights > 0)
    probabilities = weights[support] / weights.sum()
    # Round cumulative masses so the exact integer counts sum to 2**52.
    cuts = np.rint(LOTTERY * np.cumsum(probabilities)).astype(np.int64)
    cuts[-1] = LOTTERY
    counts = np.diff(np.r_[0, cuts])
    if len(counts) > 10 or np.any(counts < 0):
        raise ArithmeticError("Invalid sparse instruction bank")
    reconstructed = np.einsum("k,kij->ij", counts / LOTTERY, menu[support])
    if np.max(abs(reconstructed - target)) > 2e-9:
        raise ArithmeticError("Finite instruction mixture misses its target")
    return support[counts > 0], counts[counts > 0]


def emit(bank, ticket, flip, active_axis, held_axis):
    """One ticket and one fair sign are shared; only the instruction index bit is sent."""
    parameters = (ticket, flip, active_axis, held_axis)
    if (any(not isinstance(v, (int, np.integer)) or isinstance(v, (bool, np.bool_)) for v in parameters)
            or not 0 <= ticket < LOTTERY or flip not in (-1, 1)
            or active_axis not in range(3) or held_axis not in range(3)):
        raise ValueError("Invalid ticket, shared sign or axis")
    support, counts = map(np.asarray, bank)
    if (support.ndim != 1 or counts.shape != support.shape or support.dtype.kind not in "iu"
            or counts.dtype.kind not in "iu" or np.any(support < 0) or np.any(support >= len(vertices()))
            or np.any(counts <= 0) or sum(map(int, counts)) != LOTTERY):
        raise ValueError("Invalid instruction indices or ticket counts")
    entry = np.searchsorted(np.cumsum(counts), ticket, side="right")
    active, messages, words = instructions(vertices()[support[entry]])
    bit = int(messages[active_axis])
    return int(flip * active[active_axis]), bit, int(flip * words[bit, held_axis])


def verify_menu(tables):
    """Compile each distinct oriented response and check every original, unrounded table."""
    source = np.asarray(tables)
    if (source.shape[-2:] != (3, 3) or not source.size or source.dtype.kind not in "ifu"
            or not np.isfinite(source).all() or np.any(source < -1-1e-12) or np.any(source > 1+1e-12)):
        raise ValueError("Expected a nonempty menu of real binary correlation tables")
    source = source.astype(float, copy=False).reshape(-1, 3, 3)
    keys, first, indices = np.unique(np.round(source, 12).reshape(-1, 9), axis=0,
                                     return_index=True, return_inverse=True)
    equal_tickets = np.empty((len(keys), 3, 3), dtype=np.int64)
    largest = 0
    for n, representative in enumerate(first):
        ids, counts = compile_lottery(source[representative])
        curves = []
        for i in ids:
            active, message, held = instructions(vertices()[i])
            curves.append(active[:, None] * held[message])
        equal_tickets[n] = np.einsum("k,kij->ij", counts, np.asarray(curves) == 1)
        largest = max(largest, len(ids))
    complete = equal_tickets[indices]
    error = float(np.max(abs((2 * complete - LOTTERY) / LOTTERY - source)))
    if error > 2e-9:
        raise ArithmeticError("An input table fails the one-bit reconstruction")
    # Both laws have fair margins. Their four-outcome TV equals the difference
    # in probability of equal signs. Count both on the same integer lattice.
    tick_gap = int(np.max(abs(complete * (NATIVE_TICKS // LOTTERY) - native_equal_ticks(source))))
    return {"tables_checked": len(source), "distinct_lotteries": len(keys),
            "instruction_vertices": len(vertices()), "maximum_support": largest,
            "ticket_bits": 52, "shared_sign_bits": 1, "largest_compiler_correlation_error": error,
            "maximum_equal_event_tick_gap": tick_gap, "worst_joint_tv": tick_gap / NATIVE_TICKS}
