"""Calibrate the single-contact response on entry 1235 from prompt aperture records."""

import json
from fractions import Fraction
from itertools import combinations, product

import numpy as np

from . import dial_field as d
from . import pace_band
from . import pace_light as p

N = d.NAMES
EDGES = tuple((i, j) if N[i] in p.TX else (j, i) for i, j in pace_band.p.EDGES)
LABELS = tuple(N[i] + N[j] for i, j in EDGES)
PAIRS = tuple(combinations(range(10), 2))
TX = ("Y2", "3X")
RX = ("56", "54")


def enrol():
    source, C, A, m, _ = d.window()
    data = json.loads(d.MOUNT.read_bytes())
    names = data["sites"]
    draw = {x: r for x, *r in data["rows"]}
    links = sorted({e for _, _, col in d.rings(names, draw.__getitem__) for e in col})

    def slot(i, j):
        return 3 * i + draw[names[i]].index(names[j])

    a = np.array([slot(i, j) for i, j in EDGES])
    b = np.array([slot(j, i) for i, j in EDGES])
    np.testing.assert_array_equal(m[a], m[b] * [1, -1])
    assert np.all(m[a, 1] != 0)
    assert not C[m[a, 0]].sum(axis=1).any()
    U = d.components(m[a], C)
    assert np.all(np.count_nonzero(U, axis=1) == 2)
    return source, C, np.array(A), m[a], U, links


def entries(M, slots):
    return M[:, slots[:, 0]] * slots[:, 1]


def check_ruler(source):
    report = pace_band.run()
    assert report["source"] == source
    out = []
    for b in report["panels"]:
        a = np.array(b["positions"])
        delta = a[:, None] - a[None, :]
        squared = (delta**2).sum(-1)
        # A basis of steps can be recovered from the colour positions alone.
        basis = a[[1, 1, 3]] - a[[0, 2, 4]]
        g = 1 / np.sqrt(5)
        np.testing.assert_allclose(basis @ basis.T, (1 + g) * np.eye(3) - g, atol=1e-12)
        z = np.rint(a @ np.linalg.pinv(basis)).astype(int)
        np.testing.assert_allclose(z @ basis, a, atol=1e-12)
        # Verify the four affine aperture formulas by interpolation on
        # a unisolvent tensor grid, in each coefficient of g separately.
        for u, v in product(range(3), repeat=2):

            def pt(tag, f, z=z):
                i, j = map(N.index, tag)
                return z[i] * (1 - f) + z[j] * f

            def dist(x, y, u=u, v=v, pt=pt):
                h = pt(x, u) - pt(y, v)
                return np.array([h @ h, h @ h - h.sum() ** 2])

            A, B, C, D = [dist(x, y) for x, y in product(TX, RX)]
            assert np.all(C - A == 2 * u) and np.all(B - D == 2 * (v - u))
        out.append(
            {
                "receiver": b["receiver"],
                "display": z.tolist(),
                "fit_error": round(float(abs(z @ basis - a).max()), 12),
                "measured_13": round(float(squared[0, 2]), 8),
                "other_band_13": round(b["conjugate_ranges"][0][2], 8),
            }
        )
    return out


def closure(k):
    t = np.where(k != 0, 1, 99)
    for j in range(10):
        t = np.minimum(t, t[:, j, None] + t[None, j, :])
    return t


def route_test(wide, M):
    Q = closure(M)
    incident = [[i for i, edge in enumerate(EDGES) if a in edge] for a in range(10)]
    T = np.ones((10, 10), int)
    for a, b in PAIRS:
        val = np.min(Q[np.ix_(incident[a], incident[b])])
        T[a, b] = T[b, a] = wide[N[a] + N[b]]["first"]
        assert T[a, b] == val
    for i, j in PAIRS:
        assert Q[i, j] == max(T[a, b] for a, b in product(EDGES[i], EDGES[j]))
    return Q


def masked(K, slots, index):
    # The only noncontact columns that enter a zero-prompt convolution.
    M = entries(K, slots)
    dark = [(i, j) for i, j in PAIRS if not M[i, j]]
    exterior = sorted(
        {r for i, j in dark for r in np.flatnonzero(K[i] * K[j]) if r not in index}
    )
    B = K[:, exterior]
    reduced = M @ M.T
    extra = B @ B.T
    full = K @ K.T
    for i, j in dark:
        assert full[i, j] == reduced[i, j] + extra[i, j]

    def misses(y):
        return [
            LABELS[i] + "-" + LABELS[j]
            for i, j in dark
            if bool(full[i, j]) != bool(y[i, j])
        ]

    assert len(misses(reduced)) == 1
    fixes = []
    for r in exterior:
        offset = np.outer(K[:, r], K[:, r])
        if not misses(reduced + offset):
            fixes.append(int(r))
        assert any(offset[i, j] for i, j in dark)
    assert len(fixes) == 1
    return exterior, misses(reduced), fixes


def blind(K, slots, C, w):
    # Predict the complete first three stops at 56 from adjacent prompt
    # readings and strictly earlier records, withholding both 56 outputs.
    t = LABELS.index("56")
    p0, q = LABELS.index("54"), LABELS.index("5Z")
    r = int(slots[t, 0])
    orient = slots[t, 1]
    # No drive or detector on 56, even as a reciprocal calibration.
    # Reconstruct its drive by zero divergence at 5, then its detector.
    K = K.copy()
    K[t] = 0
    K[:, r] = 0
    K[t] = -K[p0] - K[q]
    K[:, r] = -orient * entries(K, slots)[:, [p0, q]].sum(axis=1)
    neighbors = np.flatnonzero(K[t])
    near = neighbors[neighbors != r]
    assert len(near) == 10
    reports = {}
    for label in TX:
        i = LABELS.index(label)
        # Row of prompt readings on all other seams. Divergence zero at 5.
        x = K[i].copy()
        # Strictly held target value predicted by the above sum.
        assert x[r] == 0
        terms = x * K[t]
        # Numerators at denominator 180*540^(n-1).
        y = 1080 * x[r] * orient - terms.sum()
        # At stop two the other ten seams can be read directly, or
        # calculated via the earlier row and one neighbourhood update.
        second = 1080 * x[near] - ((x @ C) * w) @ C[near].T
        z = (
            1080 * y
            - 540**2 * x[r] * orient
            - second @ K[t, near]
            - y * orient * K[t, r]
        )
        reports[label] = {
            "through_two": {str(k): int(terms[k]) for k in np.flatnonzero(terms)},
            "other_stop_two_numerators": second.tolist(),
            "predicted": [int(v) for v in [x[r] * orient, y, z]],
        }
    return {
        "target": "56",
        "other_indices": near.tolist(),
        "receiver_calibration": K[t, near].tolist(),
        "receiver_self": int(K[t, r] * orient),
        "launches": reports,
    }


def recover(y, x):
    b = (81 * x + 3 - 15 * y) / 9
    c = b + 3 * y
    return (1 - b - c, b, c)


def apertures(full):
    """Two signed pilots, including a zero control and the sharp spread bound."""
    arms = ("56", "54", "5Z")

    def pulse(source, n):
        P, D = full[n - 1]
        return tuple(
            Fraction(int(P[LABELS.index(source), LABELS.index(t)]), int(D))
            for t in arms
        )

    one, two, third = pulse("Y2", 1), pulse("3X", 2), pulse("Y2", 3)
    # Obtain the linear response coefficients using 54 and 5Z only.
    det = one[1] * two[2] - one[2] * two[1]
    left = (third[1] * two[2] - third[2] * two[1]) / det
    r = (one[1] * third[2] - one[2] * third[1]) / det
    assert left * one[0] + r * two[0] == third[0]
    out = []
    for raw in ((6, 0, 0), (0, 6, 0), (0, 0, 6), (2, 2, 2), (2, 5, -1)):
        w = tuple(Fraction(q, 6) for q in raw)
        y, x = w @ np.array(one), w @ np.array(two)
        a = recover(y, x)
        assert a == w
        spread = sum((v - Fraction(1, 3)) ** 2 for v in a)
        assert spread >= (3 * y) ** 2 / 2
        pred = left * y + r * x
        assert pred == w @ np.array(third)
        out.append(
            {
                "pilots": [str(y), str(x)],
                "weights": list(map(str, a)),
                "spread": str(spread),
                "held_Y2_3": str(pred),
            }
        )
    return {
        "arms": arms,
        "first_Y2": list(map(str, one)),
        "second_3X": list(map(str, two)),
        "transfer_from_54_5Z": [str(left), str(r)],
        "third_Y2": list(map(str, third)),
        "normalized": out,
    }


def main():
    source, C, A, slots, U, links = enrol()
    panels = check_ruler(source)
    wide = p.space.load("pace_light")
    assert wide["source"] == source
    w = 60 // A
    assert np.all(w * A == 60)
    K = (U * w) @ C.T
    M = entries(K, slots)
    reserved = blind(K, slots, C, w)
    Q = route_test(wide["all_pairs"], M)
    exterior, misses, fixes = masked(K, slots, set(slots[:, 0]))
    full = p.stops(C, A, U)
    assert np.array_equal(M, full[0][0])
    assert np.array_equal(1080 * M - K @ K.T, full[1][0])
    assert all(np.array_equal(X, X.T) for X, _ in full)
    T = np.argmax(np.array([X != 0 for X, _ in full]), axis=0) + 1
    assert np.all(np.array([X != 0 for X, _ in full]).any(axis=0))
    late = [LABELS[i] + "-" + LABELS[j] for i, j in PAIRS if Q[i, j] != T[i, j]]
    assert len(late) == 4 and np.all(T >= Q)
    for a, item in reserved["launches"].items():
        assert item["predicted"] == [
            M[LABELS.index(a), LABELS.index("56")] for M, _ in full
        ]
    rect = np.ix_([LABELS.index(e) for e in TX], [LABELS.index(e) for e in RX])
    assert T[rect].tolist() == [[3, 1], [2, 2]]
    values = [
        abs(Fraction(int(X[i, j]), int(r)))
        for i, j in PAIRS
        for X, r in full
        if X[i, j]
    ]
    return {
        "source": source,
        "question": "2a and 2b. Simulated narrow launch and reciprocal reading on matched c2 stops. No conversion to proper time.",
        "private_turn_checks": panels,
        "contacts": LABELS,
        "contact_indices": slots.tolist(),
        "contact_prompt_over_180": M.tolist(),
        "shortest_prompt_chain": Q.tolist(),
        "narrow_first_stop": T.tolist(),
        "delayed": late,
        "missing_exterior_control": misses,
        "one_extra_seam": fixes,
        "external_indices": [int(k) for k in exterior],
        "external_prompt_over_180": K[:, exterior].tolist(),
        "reserved_56": reserved,
        "apertures": apertures(full),
        "crossed": {
            "launch": TX,
            "receive": RX,
            "first": T[rect].tolist(),
            "numerators": [X[rect].tolist() for X, _ in full],
            "denominators": [int(r) for _, r in full],
        },
        "minimum_nonzero_absolute": str(min(values)),
        "probe_links": {
            str(k): links[k]
            for k in sorted({*exterior, *reserved["other_indices"], *slots[:, 0]})
        },
    }


if __name__ == "__main__":
    print(json.dumps(main(), indent=1))
