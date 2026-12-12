"""Independent impulse and exchange readings on released triples, in rationals."""

from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise
import json
from pathlib import Path
import sys

import numpy as np

from ...row_04.equal_visit import acquire
from ...row_13.coherent_exit import support
from ....electric import swap_term, repair_terms, CHARGE_THIRDS

HERE = Path(__file__).resolve().parent
RIM = (35, 33, 74, 75, 73, 34, 35)
PAIR = (10, 36)
HELPERS = {32: 5, 35: 1, 14: 2, 70: 3}
H, K = F(1, 3), 18


def pulse(edges, reverse=False):
    """One known colour tours five vacancies without a free interval."""
    stocks = [HELPERS.get(i, 0) for i in range(80)]
    J = [0] * len(edges)
    for a, b in pairwise(RIM[::-1] if reverse else RIM):
        u, v = sorted((a, b))
        i = edges.index((u, v))
        s = swap_term(stocks[u], stocks[v], J[i])
        assert s.amplitude == 1
        stocks[u], stocks[v], J[i] = s.left, s.right, s.flux
    assert all(x == HELPERS.get(i, 0) for i, x in enumerate(stocks))
    return np.array(J, dtype=object)


def rank_certificate(C, A, J, probe):
    """Phase Hankel determinant modulo a prime, using the electric recurrence."""
    p = 1000003

    def residue(x):
        return x.numerator * pow(x.denominator, -1, p) % p

    r = (C.astype(np.int64) * np.array([residue(H**2 / a) for a in A])) % p
    M = (2 * np.eye(len(C), dtype=np.int64) - r @ C.astype(np.int64).T) % p
    a, b = np.zeros(len(C), dtype=np.int64), J.astype(np.int64)
    series = []
    for _ in range(103):
        series.append(int(a[probe]) * residue(4 * H / K) % p)
        a, b = b, (M @ b - a) % p
    L = np.array([series[k : k + 52] for k in range(52)], dtype=np.int64)
    det = 1
    for i in range(52):
        j = next(k for k in range(i, 52) if L[k, i])
        if i != j:
            L[[i, j]] = L[[j, i]]
            det = -det
        pivot = int(L[i, i])
        det = det * pivot % p
        factors = (L[i + 1 :, i] * pow(pivot, -1, p)) % p
        L[i + 1 :] = (L[i + 1 :] - factors[:, None] * L[i]) % p
    return dict(size=52, prime=p, determinant_mod=det)


def run(mounted=False):
    src, g = support.source()
    chart, c, area, D, _, digest = acquire.chart(1, mounted)
    assert digest == src["sphere_sha256"]
    edges = list(chart.seams)
    assert set(edges) == set(g.edges)
    assert set(g[32]) == {14, 35, 70}
    assert CHARGE_THIRDS[5] == -3
    assert all(repair_terms(i, j)[0].flux == 0 for i in range(6) for j in range(6))
    C = c.toarray().astype(int).astype(object)
    A = np.array([F(round(a * 6), 6) for a in area], dtype=object)
    J = pulse(edges)
    assert np.array_equal(J, C[:, 16]) and np.array_equal(-J, pulse(edges, True))
    assert not np.any(D @ J.astype(float))
    assert sum(J * J) == 6
    probe = edges.index(PAIR)
    E, B = J.copy(), np.zeros(len(A), object)
    # A tick's electric shear supplies an extra ramp d h E / kappa.
    # At a terminal swap the displacement has advanced through n shears.
    phase = F(0)
    rows = []
    for n in range(7):
        X = E - H / 2 * (C @ B)
        assert E @ E + (A * B) @ B - H * (B @ C.T @ E) == 6
        rows.append(
            dict(
                wait=n,
                raw=str(E[probe]),
                corrected=str(X[probe]),
                phase4=str(4 * phase),
                work4=str(F(4, 9) * X[probe]),
            )
        )
        phase += H * E[probe] / K
        B -= H * (C.T @ E) / A
        E += H * (C @ B)
    for a, b, c in zip(rows, rows[1:], rows[2:]):
        assert F(b["work4"]) == 3 * (F(c["phase4"]) - F(a["phase4"]))
    assert F(rows[3]["work4"]) < 0 < F(rows[4]["work4"])
    assert abs(F(rows[4]["work4"]) - F(rows[4]["raw"]) * 4 / 9) > F(6, 100)
    record = HERE.parent.parent / "row_13/contrast_floor/readings.json"
    contrast = json.loads(record.read_bytes())
    assert (
        src["level1_manifest_sha256"]
        == acquire.PINS[0]
        == contrast["level1_manifest_sha256"]
    )
    out = {}
    for family in ("neutral", "positive"):
        s = src[family]
        sites = s["sites"]
        assert set(sites).isdisjoint(set(HELPERS) | set(RIM))
        i, j = map(sites.index, PAIR)
        words = {tuple(x["q"]) for x in s["rows"]}
        assert len(words) == 81 and i // 3 == j // 3
        counts = Counter()
        for w in words:
            flipped = list(w)
            flipped[i], flipped[j] = w[j], w[i]
            assert tuple(flipped) in words
            counts[w[j] - w[i]] += 1
        assert counts[0] == 27 and counts[-4] == counts[4] and counts[-1] == counts[1]
        # Squared coherent amplitude <= quadratic norm squared / 36.
        # ||J_terminal|| <= 4, one copy of launch remainder on each arm.
        r = F(s["residual_radius"])
        visibility = 1 - (4 + 2 * r) ** 2 / 72
        assert visibility > F(77, 100)
        out[family] = dict(
            sites=sites,
            counts={str(k): v for k, v in sorted(counts.items())},
            mean_abs_nonzero=str(F(sum(abs(k) * v for k, v in counts.items()), 54)),
            mean_square_nonzero=str(F(sum(k * k * v for k, v in counts.items()), 54)),
            visibility_lower_ppm=int(visibility * 10**6),
            prior_deficit_upper=contrast[family]["deficit_upper"]["value"],
        )
    return dict(
        release=src["release"],
        manifest_sha256=acquire.PINS[0],
        archive_sha256=digest,
        contrast_sha256=sha256(record.read_bytes()).hexdigest(),
        launch_sha256=support.HASH,
        circuit=list(RIM),
        pair=list(PAIR),
        even_work="1/3",
        phase_hankel=rank_certificate(C, A, J, probe),
        readings=rows,
        **out,
    )


if __name__ == "__main__":
    report = run("--archive" in sys.argv)
    file = HERE / "result.json"
    if "--write" in sys.argv:
        file.write_text(json.dumps(report, indent=2) + "\n")
    assert report == json.loads(file.read_bytes())
    for row in report["readings"]:
        print(row["wait"], float(F(row["phase4"])), float(F(row["work4"])))
