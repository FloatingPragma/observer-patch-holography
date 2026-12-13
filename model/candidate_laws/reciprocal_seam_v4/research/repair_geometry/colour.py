"""A total singlet test and ten tests against independent three-colour fragments."""

from collections import Counter
from itertools import combinations, permutations
import numpy as np

from ..common_source import motion
from ..common_source.price import calibrate
from ..free_records.box import cli
from ..tie_code.study import source, camera
from .neutral import initial, dynamics
from .probe import costs, prediction

PARTS = [(0, *p) for p in combinations(range(1, 6), 2)]


def action(words, i, j):
    pos = {w: k for k, w in enumerate(words)}
    return [pos[w[:i] + (w[j],) + w[i + 1 : j] + (w[i],) + w[j + 1 :]] for w in words]


def matrix(words, subset=None):
    eye = np.eye(len(words), dtype=np.int64)
    return sum(
        eye - eye[action(words, i, j)]
        for i, j in combinations(range(6), 2)
        if subset is None or ((i in subset) != (j in subset))
    )


def spectrum():
    # One representative for each multiset of six names. Sum every multiplicity.
    levels = [0, 6, 10, 12, 15, 18]
    counts = Counter()
    for a in range(7):
        for b in range(min(a, 6 - a) + 1):
            c = 6 - a - b
            if not 0 <= c <= b:
                continue
            copies = len(set(permutations((a, b, c))))
            words = sorted(set(permutations((1,) * a + (2,) * b + (3,) * c)))
            m = matrix(words)
            eye = np.eye(len(words), dtype=np.int64)
            # Exact unnormalized spectral projectors by interpolation.
            for r in levels:
                f = eye
                den = 1
                for s in levels:
                    if s != r:
                        f = f @ (m - s * eye)
                        den *= r - s
                assert not np.any((m - r * eye) @ f)
                assert int(f.trace()) % den == 0
                counts[str(r)] += copies * (int(f.trace()) // den)
                if r == 18 and np.any(f):
                    assert a == b == c == 2
    assert sum(counts.values()) == 729 and counts["18"] == 5
    return dict(counts)


def determinant(w):
    x, y, z = w
    return (y - x) * (z - x) * (z - y) // 2


def products():
    words = sorted(set(permutations((1, 1, 2, 2, 3, 3))))
    columns = []
    for subset in PARTS:
        other = sorted(set(range(6)) - set(subset))
        columns.append(
            [
                determinant([w[i] for i in subset]) * determinant([w[i] for i in other])
                for w in words
            ]
        )
    b = np.array(columns, dtype=np.int64).T
    np.testing.assert_array_equal(
        abs(b.T @ b), 12 * np.ones((10, 10), int) + 24 * np.eye(10, dtype=int)
    )
    np.testing.assert_array_equal(matrix(words) @ b, 18 * b)
    np.testing.assert_array_equal(b @ b.T @ b, 72 * b)
    for j, subset in enumerate(PARTS):
        np.testing.assert_array_equal(
            6 * matrix(words, subset) @ b, 72 * b - np.outer(b[:, j], b[:, j] @ b)
        )
    return words, b


def reduced():
    words, b = products()
    odd = camera.camera.singlet(((0, 1), (2, 3), (4, 5)))
    basis = [np.array([odd.get(t, 0) for t in words]) / np.sqrt(48)]
    for col in basis:
        for i in range(5):
            y = col[action(words, i, i + 1)]
            for prev in basis:
                y -= prev * (prev @ y)
            if np.linalg.norm(y) > 1e-11:
                basis.append(y / np.linalg.norm(y))
    z = np.column_stack(basis)
    for i, m in enumerate(motion.colour()):
        np.testing.assert_allclose(
            z[action(words, i, i + 1)], z @ m, atol=2e-14, rtol=0
        )
    np.testing.assert_allclose(b @ b.T @ z, 72 * z, atol=2e-13, rtol=0)
    return b.T @ z / 6, {
        (i, j): z.T @ z[action(words, i, j)] for i, j in combinations(range(6), 2)
    }


def responses(gram, swaps, even, odd):
    eye = np.eye(5)
    rows = []
    for i, j, k in combinations(range(6), 3):
        u = (eye + swaps[i, j] - 1j * (eye - swaps[i, j])) / 2
        signal = (eye - swaps[j, k]) / 2

        def ret(t):
            op = t.conj().T @ signal @ t
            probability = np.sum(gram * op).real
            return float(even + (odd - even) * probability)

        rows.append([ret(u), ret(u @ u @ u)])
    diff = np.diff(rows, axis=1)
    return dict(
        one_three=rows,
        rms=float(np.linalg.norm(diff) / np.sqrt(20)),
        peak=float(np.max(abs(diff))),
    )


def read(mounted=False):
    chart, _ = source(mounted)
    geo = motion.route(12, mounted)
    data, spaces, ids = motion.sector(12)
    v = np.stack(
        [
            initial(spaces, ids, k, len(data[0]), p)
            for p in (0, 1)
            for k in (False, True)
        ],
        axis=-1,
    )
    step = dynamics(data)
    project, swaps = reduced()
    meter = calibrate()
    delta = costs((1, 3), (-1, 2), meter["unit"])
    even, odd = [float(prediction(meter["g"], delta, k)[-1]) for k in (False, True)]
    rows = []
    for n in range(max(motion.COUNTS) + 1):
        if n in motion.COUNTS:
            row = dict(count=n)
            for j, label in enumerate(("packed", "split", "packed_P", "split_P")):
                x = v[:, :, j]
                gram = x.conj().T @ x
                p = np.diag(project @ gram @ project.T).real
                assert abs(p.sum() - 2) < 1e-11
                w = (2 - p) / 3
                # Settings chosen separately for each partition. No outcome discarded.
                phase = responses(gram, swaps, even, odd)
                row[label] = dict(
                    product=p.tolist(),
                    odd=w.tolist(),
                    phase=phase,
                    return_37=(even + (odd - even) * w).tolist(),
                )
            rows.append(row)
        if n < max(motion.COUNTS):
            step(v, geo["layers"][n % len(geo["layers"])])
    return dict(
        manifest_sha256=chart["manifest_sha256"],
        **geo,
        triples=[list(t) for t in combinations(range(6), 3)],
        twice_sum_spectrum=spectrum(),
        parts=[list(p) for p in PARTS],
        even=even,
        odd=odd,
        independent_max=even + (odd - even) * 17 / 27,
        all_pairs=even + (odd - even) * 3 / 5,
        readings=rows,
    )


if __name__ == "__main__":
    cli(read, __file__)
