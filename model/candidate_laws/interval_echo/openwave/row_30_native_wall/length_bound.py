"""Certify resolved native wall lines with finite omitted-sector bounds."""

from dataclasses import dataclass
from fractions import Fraction
from hashlib import sha256
from math import isqrt

import numpy as np

from model.candidate_laws.contrast_memory_spherical_v1 import law
from model.executable_model.carrier import federation

from ..row_20_electric.experiment import guide


INTEGER_LIMIT = 2**63 - 1
VECTOR_SCALE = 2**26
ENERGY_SCALE = 2**24
ROOT_SCALE = 2**40


@dataclass(frozen=True)
class LineBound:
    energy: tuple[Fraction, Fraction]
    vector_error: Fraction
    wave_number: tuple[Fraction, Fraction] | None
    schur_shift: tuple[Fraction, Fraction] | None


@dataclass(frozen=True)
class FrameBound:
    diagonal_reference: Fraction
    complement_upper: Fraction
    off_diagonal_squared: Fraction
    ritz_error: Fraction
    dyadic_frame_sha256: str
    lines: tuple[LineBound, ...]


def square_root(x):
    """Enclose a nonnegative rational square root on a fixed dyadic grid."""
    assert x >= 0
    squared = x * ROOT_SCALE**2
    lo = isqrt(squared.numerator // squared.denominator)
    hi = lo + int(lo**2 < squared)
    return Fraction(lo, ROOT_SCALE), Fraction(hi, ROOT_SCALE)


def max_abs(a):
    return int(np.max(np.abs(a), initial=0))


def exact_product(a, b):
    """Use integer accumulation only when every partial sum fits in int64."""
    if hasattr(a, "tocsr"):
        assert a.nnz * max_abs(a.data) <= INTEGER_LIMIT
        bound = int(np.max(np.asarray(abs(a).sum(axis=1)), initial=0))
    else:
        assert a.shape[1] * max_abs(a) <= INTEGER_LIMIT
        bound = int(np.max(np.abs(a).sum(axis=1), initial=0))
    assert bound * max_abs(b) <= INTEGER_LIMIT
    return a @ b


def abs_row_sum(a):
    assert a.shape[1] * max_abs(a) <= INTEGER_LIMIT
    return int(np.max(np.abs(a).sum(axis=1), initial=0))


def square_sum(a):
    """Upper bound a sum of squares by rounding up before accumulation."""
    biggest = max_abs(a)
    divisor = 1
    while a.size * ((biggest + divisor - 1) // divisor) ** 2 > INTEGER_LIMIT:
        divisor *= 2
    assert biggest + divisor - 1 <= INTEGER_LIMIT
    scaled = (np.abs(a) + divisor - 1) // divisor
    return int(np.square(scaled).sum()) * divisor**2


def words(keys, width, parity):
    assert np.unique(keys).size == len(keys)
    assert np.all(keys >> np.uint64(width + 1) == 0)
    loads = np.ones(len(keys), dtype=np.uint8)
    stock = np.zeros_like(loads)
    on_private = np.zeros_like(loads)
    for j in range(width):
        loads ^= 1 - ((keys >> np.uint64(j)) & 1).astype(np.uint8)
        stock += loads
        if j % 4 >= 2:
            on_private += loads
    loads ^= 1 - ((keys >> np.uint64(width)) & 1).astype(np.uint8)
    assert np.all(loads == parity) and np.all(stock == width // 2)
    return np.bitwise_count(keys).astype(np.int64), on_private.astype(np.int64)


def exchange_columns(matrix, source, target):
    assert matrix.has_canonical_format
    rows, cols = matrix.nonzero()
    assert len(rows) == matrix.nnz
    changed = source[cols] ^ target[rows]
    lowest = changed & (~changed + np.uint64(1))
    assert np.all(changed != 0) and np.all(changed == 5 * lowest)
    assert np.all(source[cols] & (lowest << np.uint64(1)) == 0)
    return np.bincount(cols, minlength=len(source))


def bind_native_operator(sector, dimers, endpoint):
    """Reconstruct the diagonal and verify every unlike exchange from its word."""
    width = 2 * dimers
    assert 0 < width < 63 and dimers % 2 == 0 and endpoint in (0, 2)
    board = federation(2)
    route = guide(board)[1][: width + 2]
    assert len(route) == width + 2 and len(set(route)) == width + 2
    ports = route[1:-1]
    assert [6 - int(board.degree[p]) for p in ports] == [0, 0, 1, 1] * (dimers // 2)
    assert all(
        q in board.neighbours[p] for p, q in zip(route[:-1], route[1:], strict=True)
    )

    gate = law.seam_term(8)
    same, unlike, reverse = [law.SRC.index(state) for state in [(0, 0), (0, 2), (2, 0)]]
    assert (gate[same, same], gate[unlike, unlike], gate[unlike, reverse]) == (
        0,
        32.5,
        -0.5,
    )
    parity = endpoint // 2
    reference = Fraction(65, 2) * (width + 1 - parity) + 32 * (dimers // 2)
    assert Fraction(sector.diagonal_reference) == reference
    source = np.asarray(sector.walls, dtype=np.uint64)
    omitted = np.asarray(sector.outside_walls, dtype=np.uint64)
    counts, on_private = words(source, width, parity)
    words(omitted, width, parity)
    assert not np.intersect1d(source, omitted, assume_unique=True).size
    primary = (1 << np.arange(0, width + 1, 2)) if parity else np.array([0])
    np.testing.assert_array_equal(source[: len(primary)], primary)
    assert np.all(counts[len(primary) :] > parity)

    kept = sector.operator
    outside = sector.outside
    assert kept.shape == (len(source), len(source))
    assert outside.shape == (len(omitted), len(source))
    assert kept.has_canonical_format
    diag = 65 * (width + 1 - counts) + 64 * on_private - int(2 * reference)
    np.testing.assert_array_equal(2 * kept.diagonal(), diag)
    off = kept.copy()
    off.setdiag(0)
    off.eliminate_zeros()
    off.sort_indices()
    assert np.all(off.data == -0.5) and np.all(outside.data == -0.5)
    inside_choices = exchange_columns(off, source, source)
    outside_choices = exchange_columns(outside, source, omitted)
    internal_bonds = np.uint64((1 << width) - 2)
    available = width - 1 - np.bitwise_count(source & internal_bonds).astype(int)
    np.testing.assert_array_equal(inside_choices + outside_choices, available)
    return (2 * kept).astype(np.int64), (2 * outside).astype(np.int64), reference


def high_band_gap(dimers, parity):
    """Gap from the least-wall diagonal to all higher-wall words."""
    links = 2 * dimers - 1
    weight = Fraction(1, 5)
    candidates = []
    for count in range(parity + 2, links + 3, 2):
        raises = weight * links
        drops = (count - 1) / weight if count > parity + 2 else 0
        radius = (2 * count + raises + drops) / 2
        candidates.append(Fraction(33, 2) * (count - parity) - radius)
    return min(candidates)


def frame_bias(kept_z, z, theta):
    target = 2 * VECTOR_SCALE**2
    energy_matrix = exact_product(z.T, kept_z)
    off_energy = max(
        sum(
            abs(Fraction(int(e), target) - (theta[i] if i == j else 0))
            for j, e in enumerate(row)
        )
        for i, row in enumerate(energy_matrix)
    )
    return off_energy


def real_cosine(x):
    """Outward Taylor bounds on the interval used by the wavelength reader."""
    assert 0 <= x <= 3
    partial, term = Fraction(1), Fraction(1)
    for order in range(1, 18):
        term *= -(x**2) / ((2 * order) * (2 * order - 1))
        partial += term
    return partial, partial - term * x**2 / (36 * 35)


def inverse_cosine(c):
    if c >= 1:
        return Fraction(0), Fraction(0)
    lo, hi = Fraction(0), Fraction(3)
    bottom, top = real_cosine(hi)
    if c <= top:
        return (hi if c <= bottom else lo), Fraction(22, 7)
    for _ in range(26):
        t = (lo + hi) / 2
        bottom, top = real_cosine(t)
        if bottom >= c:
            lo = t
        elif top <= c:
            hi = t
        else:
            break
    return lo, hi


def spatial_bound(one_wall, error, normalization_upper):
    """Propagate the certified line error through the conditional fringe."""
    norm_squared = int(one_wall @ one_wall)
    projected = (
        square_root(Fraction(norm_squared, VECTOR_SCALE**2))[0] / normalization_upper
    )
    assert projected > error
    sine = error / (projected - error)
    assert sine < 1
    adjacent = np.zeros_like(one_wall)
    adjacent[1:] -= one_wall[:-1]
    adjacent[:-1] -= one_wall[1:]
    center = Fraction(int(adjacent @ one_wall), 2 * norm_squared)
    variance = Fraction(int(adjacent @ adjacent), 4 * norm_squared) - center**2
    deviation = square_root(variance)[1]
    radius = 2 * deviation * sine + 2 * sine**2
    cosine = max(Fraction(-1), center - radius), min(Fraction(1), center + radius)
    return cosine, (inverse_cosine(cosine[1])[0], inverse_cosine(cosine[0])[1])


def certify_frame(sector, values, vectors, *, dimers, endpoint):
    """Certify the represented top lines without a full fixed-stock matrix.

    The certificate covers the normalized supplied Ritz vectors in their
    declared native word coordinates and includes every discarded neighbour.
    Energies use the original absolute generator; the measured frequency is
    the separately certified host energy minus the wall energy.
    """
    matrix, outside, reference = bind_native_operator(sector, dimers, endpoint)
    d = dimers + 1 if endpoint == 2 else 1
    assert vectors.shape == (matrix.shape[0], d) and len(values) == d
    assert np.isfinite(vectors).all() and np.isfinite(values).all()
    assert np.max(np.abs(vectors)) <= 1 and np.max(np.abs(values)) < 3
    z = np.rint(vectors * VECTOR_SCALE).astype(np.int64)
    theta_n = np.rint(values * ENERGY_SCALE).astype(np.int64)
    theta = tuple(Fraction(int(k), ENERGY_SCALE) for k in theta_n)
    assert all(x > y for x, y in zip(theta[:-1], theta[1:], strict=True))
    gram = exact_product(z.T, z)
    assert max_abs(gram) + VECTOR_SCALE**2 <= INTEGER_LIMIT
    gram -= np.eye(d, dtype=np.int64) * VECTOR_SCALE**2
    delta = Fraction(abs_row_sum(gram), VECTOR_SCALE**2)
    assert delta < Fraction(1, 4)
    one_wall = z[:d]
    overlap = exact_product(one_wall, one_wall.T)
    overlap_min = min(
        int(overlap[i, i])
        - sum(abs(int(entry)) for j, entry in enumerate(row) if i != j)
        for i, row in enumerate(overlap)
    )
    deficiency = 1 - Fraction(overlap_min, VECTOR_SCALE**2) / (1 + delta)
    assert 0 <= deficiency < 1
    gap = high_band_gap(dimers, endpoint // 2)
    first_coupling_squared = Fraction((2 * dimers - 1) * (endpoint // 2 + 1), 4)
    cross = square_root(first_coupling_squared * deficiency)[1]
    complement = -gap + (gap + 1) * deficiency + 2 * cross

    kept_z = exact_product(matrix, z)
    regularization = delta / (1 - delta)
    norm_adjustment = square_root(1 / (1 - delta))[1]
    normalization_upper = square_root(1 + delta)[1]
    ritz_error = frame_bias(kept_z, z, theta) / (1 - delta) + regularization * (
        1 + norm_adjustment
    ) * max(map(abs, theta))
    assert (
        max_abs(kept_z) * ENERGY_SCALE + 2 * max_abs(z) * max_abs(theta_n)
    ) <= INTEGER_LIMIT
    residual = kept_z * ENERGY_SCALE - 2 * z * theta_n
    inside_squared = Fraction(
        square_sum(residual), (2 * VECTOR_SCALE * ENERGY_SCALE) ** 2
    )
    escaped = exact_product(outside, z)
    escaped_gram = exact_product(escaped.T, escaped)
    outside_squared = Fraction(abs_row_sum(escaped_gram), (2 * VECTOR_SCALE) ** 2)
    coupling_squared = (inside_squared + outside_squared) / (1 - delta)
    coupling = square_root(coupling_squared)[1]
    assert theta[-1] - ritz_error > complement
    base = square_root(Fraction(matrix.shape[0], (2 * VECTOR_SCALE) ** 2))[1]
    vector_rounding = (
        regularization * (1 + normalization_upper) + 2 * base * norm_adjustment
    )

    intervals = []
    for value in theta:
        lower = value - ritz_error
        raise_by = coupling_squared / (lower - complement)
        intervals.append((lower, value + ritz_error + raise_by))
    assert all(a[0] > b[1] for a, b in zip(intervals[:-1], intervals[1:], strict=True))

    lines = []
    for i, (lower, upper) in enumerate(intervals):
        denom = lower - complement
        # The spectral equation on the well-isolated frame has norm error
        # at most ritz_error + coupling_squared / denom.
        local_error = ritz_error + coupling_squared / denom
        leakage = coupling / denom
        off_mode = Fraction(0)
        if d > 1:
            distance = min(
                min(abs(v - lower), abs(v - upper))
                for j, v in enumerate(theta)
                if j != i
            )
            assert distance > local_error
            off_mode = local_error / distance
        angle_to_vector = square_root(Fraction(2))[1] * (leakage + off_mode)
        error = angle_to_vector + vector_rounding
        q = None
        schur_shift = None
        if endpoint == 2:
            cosine, q = spatial_bound(one_wall[:, i], error, normalization_upper)
            # H_PP - D0 has off-diagonal -1/2, so its Rayleigh reading
            # on the admitted one-wall component is exactly cos(q).
            schur_shift = max(Fraction(0), lower - cosine[1]), upper - cosine[0]
            assert schur_shift[0] <= schur_shift[1]
        lines.append(
            LineBound((reference + lower, reference + upper), error, q, schur_shift)
        )
    digest = sha256(z.astype("<i8", copy=False).tobytes()).hexdigest()
    return FrameBound(
        reference, complement, coupling_squared, ritz_error, digest, tuple(lines)
    )
