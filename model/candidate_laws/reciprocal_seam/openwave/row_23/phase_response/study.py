"""Separate phase at the ordinary strict write from propagation and readout."""

from argparse import ArgumentParser
from fractions import Fraction
from itertools import combinations_with_replacement
from pathlib import Path
import json
import math

import numpy as np

from ....electric import repair_terms, swap_term
from ...row_04.receiver_first import measure as cap
from ...check_readings import check
from ..intrinsic_work import study as prior

FILE = Path(__file__).with_name("result.json")
U = prior.U
pp = prior.pp
SITES = (9, 37)
AGES = (0, 1, 13, 100)
TOL = {
    k: 500
    for k in [
        "powers",
        "prices",
        "one",
        "native",
        "prediction",
        "switch",
        "flight",
        "reader",
        "bare",
        "same_error",
        "cross_error",
        "missed_shear",
        "pilot_error",
        "detuning",
    ]
}


def phases(x):
    return pp(np.stack([x.real, x.imag], axis=-1))


def native_sign(d, R, g, inputs, index):
    """Two quadratures of the signed exchange, both coin records."""
    col = repair_terms(6, 0)
    z = 0j
    for stay in col:
        if stay.flux:
            continue
        shift = swap_term(stay.left, stay.right)
        moved = next(x for x in col if x.collar == stay.collar and x.flux == shift.flux)
        assert (moved.left, moved.right) == (shift.left, shift.right)
        assert swap_term(moved.left, moved.right).flux == -3
        assert len(repair_terms(stay.left, stay.right)) == 1
        assert len(repair_terms(moved.left, moved.right)) == 1
        z -= 2 * float(stay.amplitude * moved.amplitude) * np.exp(-1j * g * index)
    assert z != 0
    delta = d * R**index - d
    z *= np.exp(
        1j * np.imag(d.conj() @ (R**index * d)) - np.vdot(delta, delta).real / 2
    )
    for i, m in inputs.items():
        a = abs(delta[i]) ** 2
        z *= sum((-a) ** h * math.comb(m, h) / math.factorial(h) for h in range(m + 1))
    return z


def controls(f, t, edge):
    """At terminal readout the receiver may extract just one uniform line."""
    r = t.seams.index((52, 56))
    R = f.phase
    A = f.field[r] * R[None, :] ** cap.SLOTS[:, None]
    W = np.linalg.inv(np.column_stack([np.ones(len(A)), A.real, -A.imag]))
    H = np.zeros(len(t.seams))
    H[edge] = 3
    flux = np.zeros(len(f.area))
    ys = []
    for _ in range(max(cap.SLOTS) + 1):
        ys.append(H[r])
        flux -= f.c.T @ H / 3
        H += f.c @ (flux / f.area) / 3
    b = W @ np.array(ys)[cap.SLOTS]
    est = (b[1:27] + 1j * b[27:]) / 2
    assert abs(est - 3 * f.write[:, edge]).max() < 2e-12
    bad = []
    worst = 0
    for j, u in enumerate(np.eye(26)):
        for good in [True, False]:
            T, *_ = cap.swap(u, R, f.field[r], W, correct=good)
            B = T[-2:]
            if good:
                target = np.eye(54)[[j, 26 + j]]
                worst = max(worst, abs(B - target).max())
            else:
                bad.append(1 - 2 / np.sqrt(np.linalg.det(np.eye(2) + B @ B.T)))
    assert worst < 1e-10 and min(bad) > 0
    return est, pp(min(bad)), pp(worst)


def rotated_block(d, R, g, n, source, high):
    """Fringe contribution with exactly one quantum on each selected output."""
    p = abs(d) ** 2
    # Probability to leave each line empty under its displaced input.
    w = p.copy()
    v = np.exp(-sum(p))
    for j in source:
        v *= p[j]
        w[j] = (1 - p[j]) ** 2 / p[j]
    t = R**n
    a, b = source
    return (
        v
        * np.exp(-1j * g * n)
        * sum(w[i] * w[j] * t[i] * t[j] for i, j in sorted(high))
        / (t[a] * t[b])
    )


def witnesses(count):
    """A Gaussian ensemble and an independently tested number pair."""
    p = Fraction(13, 14) ** 26 / 196
    change = p * count
    hit = 1 - Fraction(2 * 14**2, 15**3)
    quiet = Fraction(1, 15)
    dark = 2 * change * (24 * quiet + 2 * hit) / 26
    assert 0 < change < 1 and 0 < dark < 1
    # Columns are odd-sign failures, random single-line clicks after subtraction.
    tests = {
        "registered": [0, 0],
        "relative": [change / 2, dark / 2],
        "common": [0, dark],
        "marker": [Fraction(1, 2), 0],
    }
    N = 2**22
    seed = 2026121723
    rng = np.random.default_rng(seed)
    clicks = {
        k: [int(rng.binomial(N, float(x))) for x in vals] for k, vals in tests.items()
    }
    cap = -math.expm1(math.log(0.01) / N) / float(p)
    return dict(
        orders=378,
        command_variance="1/13",
        weight=pp(p),
        fails={k: [round(x * U) for x in vals] for k, vals in tests.items()},
        draw=seed,
        counts=clicks,
        attempts=N,
        limit=math.ceil(cap * U),
        average=math.floor((1 - 26 * math.log(100) / N) * U),
    )


def run(mounted=False):
    ref = json.loads(prior.FILE.read_bytes())
    t, c, A, D, _, sha = prior.src.chart(1, mounted)
    assert sha == ref["archive_sha256"] and prior.src.PINS[0] == ref["manifest_sha256"]
    cost, contacts, edges, _, _ = prior.prepare(t)
    assert contacts[0] == SITES and str(cost) == ref["floor"]
    f = prior.prev.Field(c.toarray(), A, t.seams, 1)
    direct = 3 * f.write[:, edges[0]]
    d, missed, err = controls(f, t, edges[0])
    g = float(Fraction(ref["gap"])) / 6
    prices = 2 * f.nu
    assert np.all(np.diff(prices) > 0)
    pairs = list(combinations_with_replacement(range(26), 2))
    diff = {(i, j): prices[j] - prices[i] for i, j in pairs}
    high = {k for k, x in diff.items() if x > float(cost)}
    low = {k for k, x in diff.items() if 0 < x < float(cost)}
    assert len(high) == 262 and len(low) == 63
    nearest = [max(low, key=diff.get), min(high, key=diff.get)]
    rows = []
    for n in AGES:

        def read(inputs, age=n):
            return native_sign(direct, f.phase, g, inputs, age)

        blank = read({})
        singles = np.array([read({i: 1}) for i in range(26)])
        C = abs((f.phase**n - 1) * d) ** 2
        # Sharp-pilot forecast, independent of native number-pair readings.
        base = np.exp(-1j * n * g + abs(d) ** 2 @ (f.phase**n - 1))
        assert np.max(abs(singles - base * (1 - C))) < 2e-12
        assert abs(blank - base) < 2e-12
        cross, same = {}, {}
        for i, j in pairs:
            if i != j:
                actual = read({i: 1, j: 1})
                cross[i, j] = actual
                assert abs(actual - base * (1 - C[i]) * (1 - C[j])) < 2e-12
            else:
                actual = read({i: 2})
                same[i] = actual
                assert abs(actual - base * (1 - 2 * C[i] + C[i] ** 2 / 2)) < 2e-12
        errors = [
            abs(a * blank / singles[i] / singles[j] - 1) for (i, j), a in cross.items()
        ]
        assert max(errors) < 1e-13
        ratio = np.array([a * blank / singles[i] ** 2 for i, a in same.items()])
        worst = int(abs(ratio - 1).argmax()) if n else 0
        held = np.array([cross[k] for k in nearest])
        forecast = np.array([singles[i] * singles[j] / blank for i, j in nearest])
        block = np.array(
            [rotated_block(direct, f.phase, g, n, k, high) for k in nearest]
        )
        # Same switch after translation, either every free count or at readout.
        flight = held + ((1j) ** n - 1) * block
        reader = held + (1j - 1) * block
        # A calibrated controlled swap of two weak singles gives the same
        # radiation/charge contrast without any strict opening.
        bare = base * np.array([(1 - C[i]) * (1 - C[j]) for i, j in nearest])
        assert max(abs(bare - held)) < 2e-12 and abs(block[-1]) > 0.9
        rows.append(
            dict(
                age=n,
                one=phases(np.r_[blank, singles]),
                native=phases(held),
                prediction=phases(forecast),
                switch=phases(held * [1, 1j]),
                flight=phases(flight),
                reader=phases(reader),
                bare=phases(bare),
                cross_error=pp(max(errors)),
                same_line=worst + 1,
                same_error=pp(abs(ratio[worst] - 1)),
            )
        )
    return dict(
        release=ref["release"],
        archive_sha256=sha,
        manifest_sha256=ref["manifest_sha256"],
        prior_sha256=prior.src.digest(prior.FILE),
        seed=ref["seed"],
        level=1,
        contact=list(SITES),
        receiver=[52, 56],
        unit=U,
        floor=str(cost),
        prices=pp(prices),
        powers=pp(abs(d) ** 2),
        pilot_error=err,
        missed_shear=missed,
        held=[[i + 1, j + 1] for i, j in nearest],
        detuning=pp([diff[k] for k in nearest]),
        pairs=len(pairs),
        switched=len(high),
        rows=rows,
        **witnesses(len(high)),
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--mounted", action="store_true")
    args = parser.parse_args()
    record = run(args.mounted)
    if args.write:
        FILE.write_text(json.dumps(record, indent=2) + "\n")
    check(record, json.loads(FILE.read_bytes()), TOL)
    print(
        record["fails"], record["held"], record["missed_shear"], record["pilot_error"]
    )
    for row in record["rows"]:
        print(row["age"], row["native"], row["same_error"], row["same_line"])
