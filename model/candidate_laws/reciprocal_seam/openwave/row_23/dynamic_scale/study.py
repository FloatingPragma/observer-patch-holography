"""Does the first active charged pattern leave a signed pole on a second bill?"""

from argparse import ArgumentParser
from fractions import Fraction
from itertools import product
import json
from pathlib import Path

import networkx as nx
import numpy as np

from ....electric import CHARGE_THIRDS, repair_terms, swap_term
from ...row_04.equal_visit import acquire
from ...row_04.quantum_flight.launch import Field
from ..charged_standard.study import Meter, standards, unit

FILE = Path(__file__).with_name("result.json")
U = 10**12
N = 4096
SAMPLES = [0, 1, 13, 100, 128, 256, 512, N]
RATES = [50, 100, 125, 150, 250]  # times 1e-4 per record


def pp(x):
    return round(float(x) * U)


def inventory():
    """Every primary column preserves each holder's colour indicator."""
    seen = set()
    for i, j in product(range(7), repeat=2):
        for x in repair_terms(i, j):
            w = (x.left, x.right, x.collar)
            assert w not in seen
            seen.add(w)
            assert x.flux % 3 == 0
            assert CHARGE_THIRDS[x.left] % 3 == CHARGE_THIRDS[i] % 3
            assert CHARGE_THIRDS[x.right] % 3 == CHARGE_THIRDS[j] % 3
    assert swap_term(1, 4).flux == -1 and swap_term(5, 4).flux == 3
    return len(seen)


def oriented(f, a, b):
    return f.edges.index(tuple(sorted((a, b)))), (1 if a < b else -1)


def station(f, tips, h, x, K):
    e, sign = oriented(f, h, x)
    candidates = []
    for v, w in f.edges:
        if not {v, w}.isdisjoint({h, x}) or len({v, w} & tips) != 1:
            continue
        a, b = (v, w) if v in tips else (w, v)
        u, s = oriented(f, a, b)
        candidates.append((-abs(K[e, u]), a, b, u, s))
    _, a, b, u, s = min(candidates)
    return e, sign, u, s, a, b


def opening(f, m, L, K, addresses):
    h, x, y = addresses
    q = -L[h] + unit(y) - unit(x)
    r = q + 3 * (unit(h) - unit(x))
    tips = set(map(int, np.flatnonzero(q == 1)))
    assert q[h] == -3 and q[x] == 0 and len(tips) == 3
    e, sign, u, orient, a, b = station(f, tips, h, x, K)

    def work(v):
        return Fraction(int(v @ m.exact @ v), 18 * m.den)

    gap = (work(r) - work(q)) / 6
    g = float(gap)
    assert 0.01 < g < 0.016
    amp = 3 * sign * f.write[:, e]
    A = np.vdot(amp, amp).real
    assert 0 < A < 0.04
    ns = np.arange(N + 2)
    z = f.phase[:, None] ** ns
    d = amp[:, None] * z
    overlap = np.exp(
        1j * (amp.conj() @ d).imag - np.sum(abs(d - amp[:, None]) ** 2, axis=0) / 2
    )
    # Full bill on a colour-to-upper transposition. A sharp pulse of
    # three at the source evolves before the terminal exchange at u.
    waves = f.u / np.sqrt(f.k)
    sharp = -sign * orient * (waves[e] * waves[u]) @ (z.real - 1) / 3
    assert abs(sharp[1] - sign * orient * K[e, u] / 54) < 1e-14
    assert abs(sharp[1]) > 0.01
    bills = []
    for direction, charge in ((1, q), (-1, r)):
        column = repair_terms(6, 0) if direction == 1 else repair_terms(0, 6)
        assert sorted(t.flux * direction for t in column) == [0, 0, 3, 3]
        base = (1 - 2 * float((m.exact[a] - m.exact[b]) @ charge) / m.den) / 18
        direct = base + direction * sharp[1:]
        ordinary = sum(
            float(t.amplitude**2) * (base + t.flux * sharp[1:] / 3) for t in column
        )
        # After n free records try either phase of the inverse. From
        # the blank sign obtain the probability of the moved output.
        fringe = np.exp(-1j * direction * g * ns[:-1]) * overlap[:-1]
        ordered = [ordinary, direct, np.full_like(ordinary, base)]
        for mask in (-1j, 1j):
            blank = (1 + (mask * fringe).real) / 2
            moved = (1 - blank) / 2
            ordered.append(ordinary + direction * sharp[1] * (moved - 0.5))
        marked = ordinary - direction * sharp[1] / 4
        ordered.extend([marked, marked])
        bills.append(ordered)
    data = np.array(bills)  # [direction, condition, age]
    residual = 2 * (data[:, 0] - data[:, 2]) - (data[:, 1] - data[:, 2])
    assert abs(residual).max() < 2e-15
    effect = (data[:, 3] - data[:, 4]).sum(axis=0) / sharp[1]
    assert abs(effect - overlap[:-1].real * np.sin(g * ns[:-1])).max() < 1e-13
    denom = np.exp(-A) / (2 * np.tan(g / 2))
    spectra = []
    for code in RATES:
        s = code * 1e-4
        weights = np.exp(-s * np.arange(1, N + 1))
        mean = data[:, :, 1:] @ (weights / weights.sum())
        prediction = (1 - np.cos(g)) / (np.cosh(s) - np.cos(g))
        value = (mean[:, 3] - mean[:, 4]).sum() * weights.sum() / (sharp[1] * denom)
        assert abs(value - prediction) < 0.002
        assert np.max(abs(2 * mean[:, 0] - mean[:, 1] - mean[:, 2])) < 1e-14
        assert abs(mean[0, 1] - mean[0, 2]) > 0.01
        spectra.append(
            dict(
                rate=code,
                mean=[[pp(v) for v in row] for row in mean],
                predicted=pp(prediction),
                response=pp(value),
            )
        )
    return dict(
        opening=[h, x],
        tips=sorted(tips),
        visitor=[a, b],
        work=[str(work(v)) for v in (q, r)],
        gap=str(gap),
        phase=pp(g),
        no_radiation=pp(np.exp(-A)),
        calibration=pp(sharp[1]),
        samples=[[[pp(v) for v in row] for row in data[:, :, n]] for n in SAMPLES],
        windows=spectra,
    )


def run(mounted=False):
    t, C, area, D, _, digest = acquire.chart(1, mounted)
    f = Field(C.toarray(), area, t.seams, 1)
    graph = nx.Graph(t.seams)
    L = (D @ D.T).toarray().astype(int)
    K = (f.c / area) @ f.c.T
    m = Meter(graph)
    price, stars, candidates = standards(graph, m)
    assert len(candidates) == 4 and len(stars) == 53
    rows = [opening(f, m, L, K, site) for site in candidates]
    assert all(Fraction(r["work"][0]) == (3 + price) / 18 for r in rows)
    return dict(
        release=acquire.native.RELEASE,
        manifest_sha256=acquire.PINS[0],
        archive_sha256=digest,
        seed=2026120113,
        unit=U,
        outputs=inventory(),
        resistance=str(price),
        dark_stars=len(stars),
        cutoff=N,
        ages=SAMPLES,
        rate_unit=10**4,
        cases=rows,
    )


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--mounted", action="store_true")
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args()
    result = run(args.mounted)
    if args.write:
        FILE.write_text(json.dumps(result, indent=2) + "\n")
    assert json.loads(FILE.read_bytes()) == result
    for row in result["cases"]:
        print(
            row["opening"],
            row["visitor"],
            row["phase"] / U,
            row["calibration"] / U,
            [w["response"] / U for w in row["windows"]],
        )
