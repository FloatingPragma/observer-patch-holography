"""Interference across both parities and an ordinary input with full support."""

from argparse import ArgumentParser
from fractions import Fraction
from itertools import combinations_with_replacement
import json
from math import ceil, exp, expm1, factorial, log, sqrt
from pathlib import Path

import numpy as np
from scipy.special import betaincinv

from ..clocked_impulses import measure as prior
from ..clocked_impulses.resolved import resolve
from ...row_23.closed_price import study as benchmark
from ...row_13.radiation_exchange.check import determinant

HERE = Path(__file__).parent
FILE = HERE / "result.json"
U = prior.UNIT
pp = prior.pp
S = prior.S
SEED = 2026121504
SIZES = [2**35, 2**41, 2**41]
K = [26, 26, 325]
SHOTS = 2**30
clock = prior.clock
src = clock.src


def series(even):
    # Squared amplitudes. Truncate after m=16 (unnormalized remainder
    # at most sum_{m>=17} (4S)^m/m! for |z| <= 1).
    a = 16 if even else 8
    d = a * exp(S / 2) + exp(2 * S) + (15 if even else 0)
    coeff = np.zeros(17)
    for m in range(2 if even else 1, 17, 2):
        coeff[m] = (a - 2**m) ** 2 * S**m / factorial(m)
    total = coeff.sum()
    return coeff / total, total / d**2


def timed(f, theta, vectors):
    rng = np.random.default_rng(SEED)
    odd, h = series(False)
    even, g = series(True)
    pair = np.triu_indices(26, 1)
    probability = [odd[1], even[2], odd[1] ** 2]
    herald = [h, g, h**2]
    upper = [0] * 3
    val = np.polynomial.polynomial.polyval
    banks = []
    for j in range(prior.WIDTH):
        d = 1 << j
        z = (vectors**2) @ np.exp(1j * d * f.angles)
        phase = np.exp(1j * d * theta)
        singles = val(z, odd) * phase
        twins = val(z, even) * phase**2
        # Calibrated axes diagonalize the step. A test of this premise
        # uses the native off-diagonal response in test_echo.
        mixed = singles[pair[0]] * singles[pair[1]]
        flashes, misses, limits, means = [], [], [], []
        for r, signal in enumerate((singles, twins, mixed)):
            assert len(signal) == K[r]
            q = (1 - signal.real.mean()) / 2
            assert 0 <= q < 2e-8
            n = int(rng.binomial(SIZES[r], herald[r]))
            k = int(rng.binomial(n, q))
            e = ceil(U * betaincinv(k + 1, n - k, 1 - 0.01 / 54))
            flashes.append(n)
            misses.append(k)
            limits.append(e)
            means.append(pp(q))
            upper[r] = max(upper[r], e)
        banks.append(
            dict(delay=d, flashes=flashes, dark=misses, upper=limits, mean=means)
        )
    terms = max(prior.costs(prior.MAX_AGE))
    delta = terms * sqrt(4 * np.dot(K, np.array(upper) / U + prior.ERR)) + 2 * sqrt(
        2 - 2 * sqrt(min(probability))
    )
    # A fresh record of a reset on exactly two kills only that overlap.
    # A sign on two doubles its contribution to the dark fraction.
    reset = [0, even[2] * np.cos(2 * (theta + f.angles)).mean() / 2, 0]
    reset[2] = (
        odd[1] ** 2
        * np.real(
            np.exp(1j * (theta + f.angles))[pair[0]]
            * np.exp(1j * (theta + f.angles))[pair[1]]
        ).mean()
        / 2
    )
    return dict(
        seed=SEED,
        attempts=SIZES,
        sizes=K,
        herald=pp(herald),
        weight=pp(probability),
        trials=banks,
        worst=upper,
        allowance=pp(prior.ERR),
        terms=terms,
        max_age=prior.MAX_AGE,
        error=ceil(U * delta),
        retention=int(U * (1 - delta**2)),
        reset_gain=pp(reset),
        phase_gain=pp(2 * np.array(reset)),
    )


def cyclic(C, area, contact):
    # First 26 coordinates of powers of the symmetric seam operator
    # after mapping to face circulations. The sum of the 27 rows is zero.
    p = 331
    units = np.rint(area * 6).astype(int)
    assert np.max(abs(area - units / 6)) < 1e-13
    scale = np.array([6 * pow(int(x), -1, p) % p for x in units])
    L = (C.T @ C * scale) % p
    out = []
    for J in contact:
        v = C.T @ J % p
        seq = []
        for _ in range(26):
            seq.append(v[:26])
            v = L @ v % p
        out.append(determinant(np.stack(seq), p))
    assert all(out)
    return out


def law(t):
    # Rows are vacuum and 26 displaced incident singles.
    # Columns are all outputs of degree <= 2. No division by a tiny power.
    inputs = np.vstack((np.zeros(26, dtype=int), np.eye(26, dtype=int)))
    words = np.vstack(
        (
            inputs,
            [
                inputs[i] + inputs[j]
                for i, j in combinations_with_replacement(range(1, 27), 2)
            ],
        )
    )
    P = np.ones((27, len(words)))
    for j, x in enumerate(t):
        poisson = np.array([1, x, x * x / 2])
        single = np.array([x, (1 - x) ** 2, x * (2 - x) ** 2 / 2])
        P *= np.where(inputs[:, j, None], single[words[:, j]], poisson[words[:, j]])
    return exp(-sum(t)) * P, words


def blind(D, forecast, f, theta, low_words):
    """Score a public release after an independent stop, all movement words."""
    rng = np.random.default_rng(SEED + 1)
    runs = []
    for s in range(2):
        for line in (0, 19, 20):
            N = 16384
            word = rng.integers(4, size=N)
            age = rng.integers(1, prior.MAX_AGE + 1, size=(N, 1))
            # Express the two amplitudes on axes co-rotating with the decoder.
            actual = D[s, word] * np.exp(1j * (theta + f.angles) * age)
            target = forecast[s, word]
            overlap = np.exp(
                np.sum(
                    target.conj() * actual - (abs(target) ** 2 + abs(actual) ** 2) / 2,
                    axis=1,
                )
            )
            if line:
                overlap *= 1 - abs(target[:, line - 1] - actual[:, line - 1]) ** 2
            flip = word == 3

            def selected(a):
                base = np.exp(-np.sum(abs(a) ** 2, axis=1) / 2)
                v = []
                for m in low_words:
                    c = base.astype(complex)
                    for j in np.flatnonzero(m):
                        c *= a[:, j] ** m[j] / sqrt(factorial(m[j]))
                    if line:
                        x = a[:, line - 1]
                        c *= (m[line - 1] - abs(x) ** 2) / x
                    v.append(c)
                return np.array(v)

            low = (selected(target[flip]).conj() * selected(actual[flip])).sum(axis=0)
            marked = overlap.copy()
            marked[flip] = 2 * low - overlap[flip]
            q = 1 - abs(overlap) ** 2
            r = 1 - abs(marked) ** 2
            assert q.min() > -1e-13 and q.max() < 1.3e-11
            assert np.array_equal(q[~flip], r[~flip])
            # Matched random numbers on separate simulated copies.
            coin = rng.random(N)
            runs.append(
                dict(
                    sign=1 - 2 * s,
                    line=line,
                    words=np.bincount(word).tolist(),
                    misses=int((coin < q).sum()),
                    marked=int((coin < r).sum()),
                    prediction=pp(r[flip].mean()),
                )
            )
    return runs


def ordinary(t, C, area, f, theta, prices, mounted):
    old, R, field, inv, pilots = benchmark.receiver.frame(mounted)
    benchmark.bank(R, field, inv)
    # Use the same receiver calibration with the resolved phase powers.
    r = t.seams.index(tuple(old["receiver"]))
    contacts = [t.seams.index(tuple(a)) for a in old["contacts"]]
    _, _, _, refined = benchmark.receiver.prob.detector(f, contacts, r)
    signs = np.sign(field * f.field[r])
    np.testing.assert_allclose(np.asarray(pilots) * signs, refined, atol=1e-11, rtol=0)
    pilots = refined
    J = clock.old.words(
        *(
            3
            * np.eye(len(t.seams), dtype=int)[
                [t.seams.index(tuple(p)) for p in prices["contacts"]]
            ]
        )
    )
    det = cyclic(C, area, J[:, 1:].reshape(6, -1))
    D = J @ f.write.T
    forecast = clock.old.words(*pilots)
    error = abs(theta + f.angles) * prior.MAX_AGE
    residual = np.linalg.norm(abs(D - forecast) + abs(forecast) * error, axis=-1)
    assert np.max(residual) < 2.1e-6
    # Stop at a private uniform positive age, only disclosed for decoding.
    # Bound every age at once. No power series truncation in the pass test.
    miss = 3 * residual.max() ** 2
    energy = 2 * f.nu
    cut = energy[12] + float(Fraction(prices["inventory"]["price"]))
    assert 3 * min(energy) > cut
    limit = -expm1(log(0.01 / (6 * 27)) / SHOTS)
    records = []
    for k, d in enumerate(D[:, 1:].reshape(6, 26)):
        P, words = law(abs(d) ** 2)
        low = words @ energy <= cut
        assert np.sum(low) == 24
        prob = P[:, low].sum(axis=1)
        phase = 4 * prob * (1 - prob) if k % 3 == 2 else np.zeros(27)
        # Another fault gives a sign to words occupying >= 3 distinct lines.
        # Exactly sum all events on zero, one or two distinct lines.
        power = abs(d) ** 2
        none = np.exp(-power) * np.where(
            np.vstack((np.zeros(26), np.eye(26))), power, 1
        )
        unmarked = np.zeros((27, 3))
        unmarked[:, 0] = 1
        for col in none.T:
            unmarked = unmarked * col[:, None] + np.pad(
                unmarked[:, :-1], ((0, 0), (1, 0))
            ) * (1 - col[:, None])
        normal = unmarked.sum(axis=1)
        triple = 4 * normal * (1 - normal)
        pair_cost = np.sqrt(1 / P[:, :1] + 1 / P[:, 1:])
        coeff = pair_cost.min(axis=0).max()
        vacuum = pair_cost[0].max()
        # Assumes perfect detector. A systematic bound adds in probability.
        records.append(
            dict(
                sign=1 if k < 3 else -1,
                move=["10", "01", "11"][k % 3],
                determinant=det[k],
                power=pp(power),
                low=pp(prob),
                phase=pp(phase),
                three=pp(triple),
                raw_factor=ceil(vacuum * 1000),
                factor=ceil(coeff * 1000),
                loss=ceil(U * min(1, coeff**2 * limit)),
                corrected=ceil(
                    U * min(1, coeff**2 * (sqrt(limit) + sqrt(13 / U)) ** 2)
                ),
                omitted=pp(1 - P.sum(axis=1)),
            )
        )
    return dict(
        cut=pp(cut),
        low_pairs=(np.flatnonzero(low[27:]) + 27).tolist(),
        miss=ceil(U * miss),
        residual=ceil(U * residual.max()),
        shots=SHOTS,
        limit=ceil(U * limit),
        records=records,
        blind=blind(D, forecast, f, theta, words[low]),
    )


def run(mounted=False):
    prev = json.loads(prior.FILE.read_bytes())
    prices = json.loads(benchmark.FILE.read_bytes())
    t, c, area, _, _, digest = src.chart(1, mounted)
    for doc in prev, prices:
        assert doc["manifest_sha256"] == src.PINS[0] and doc["archive_sha256"] == digest
    f = resolve(clock.local.Field(c.toarray(), area, t.seams, 1))
    vectors, _, _, _ = prior.calibrated_modes(t, f)
    angles = json.loads(clock.FILE.read_bytes())
    assert prices["prior_sha256"] == src.digest(clock.FILE)
    theta = np.array(angles["angles"]) / angles["unit"]
    return dict(
        release=prev["release"],
        manifest_sha256=src.PINS[0],
        archive_sha256=digest,
        prior_sha256=src.digest(prior.FILE),
        price_sha256=src.digest(benchmark.FILE),
        design_sha256=src.digest(HERE / "DESIGN.md"),
        receiver=prev["receiver"],
        contacts=prev["contacts"],
        unit=U,
        **timed(f, theta, vectors),
        **ordinary(t, c.toarray().astype(int), area, f, theta, prices, mounted),
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--mounted", action="store_true")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run(args.mounted)
    if args.write:
        FILE.write_text(json.dumps(result, indent=2) + "\n")
    assert result == json.loads(FILE.read_bytes())
    print({k: v for k, v in result.items() if k not in ("trials", "records")})
    print(
        sum(sum(t["flashes"]) for t in result["trials"]),
        sum(sum(t["dark"]) for t in result["trials"]),
    )
    for r in result["records"]:
        print(
            r["sign"],
            r["move"],
            r["determinant"],
            r["raw_factor"],
            r["factor"],
            r["loss"],
            min(r["three"]),
            max(r["three"]),
            min(r["phase"]),
            max(r["phase"]),
            r["phase"][19:21],
            max(r["omitted"]),
        )
