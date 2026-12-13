"""Bound a whole free flight by the signs of two possible launch times."""

import argparse
import json
from math import sqrt, exp, sinh, ceil
from pathlib import Path
import numpy as np
from scipy.special import betaincinv

from ..receiver_first import measure as prior
from .resolved import powers as rotations, resolve
from ...row_23.local_threshold import study as clock

HERE = Path(__file__).parent
FILE = HERE / "result.json"
UNIT = 10**12
A = 1 / 8
S = A * A
SIZE = 2**32
SEED = 2026121404
WIDTH = 18
MAX_AGE = 262145
ERR = 5e-7


def pp(v):
    return np.rint(np.asarray(v) * UNIT).astype(np.int64).tolist()


def odd(z):
    return 64 * np.sinh(S * z) - 16 * np.sinh(2 * S * z) + np.sinh(4 * S * z)


def costs(n):
    """Construct signed sums, never subtract a later physical recording."""
    size = 2 ** (WIDTH - 1)
    count = [0]
    for j in range(1, n + 1):
        p = min(size, 1 << (j.bit_length() - 1))
        c = count[j - p]
        if p < size and j > p:
            c = min(c, count[2 * p - j])
        count.append(c + 1)
    return count


def bounds(e, offset, m):
    delta = m * sqrt(4 * 26 * e) + 2 * offset
    return dict(
        error=pp(delta + 2e-12),
        one=pp(1 - delta**2 - 2e-12),
        prepared=pp(1 - (sqrt(1 - 0.9863) + delta) ** 2 - 2e-12),
    )


def calibrated_modes(t, f):
    # Eigenvectors and gains of the equal-age electric covariance alone.
    # The signs of real eigenvectors are an arbitrary observer convention.
    G = f.field @ f.field.T
    powers, B = np.linalg.eigh(G)
    powers = powers[-26:]
    B = B[:, -26:]
    assert powers[0] > 1 and np.min(np.diff(powers)) > 1e-6
    weights = B / np.sqrt(powers)
    vectors = weights.T @ f.field
    order = np.argmax(abs(vectors), axis=0)
    target = vectors[order]
    np.testing.assert_array_equal(order, np.arange(26))
    np.testing.assert_allclose(abs(target), np.eye(26), atol=1e-10, rtol=0)
    bright = np.linalg.norm(f.field, axis=1) > 1e-8
    assert bright.sum() == 101 and len(t.seams) == 105
    return (
        vectors / np.linalg.norm(vectors, axis=1)[:, None],
        order,
        powers[order],
        bright,
    )


def samples(f, theta, vectors, order):
    rng = np.random.default_rng(SEED)
    data = []
    for k in range(WIDTH):
        delay = 2**k
        # The pulse and its reciprocal are built from equal-age data, not
        # from an estimate of the output phase. Only scoring uses theta.
        z = ((vectors**2) @ np.exp(1j * f.angles * delay))[order]
        C = odd(z) / odd(1.0)
        score = C * np.exp(1j * delay * theta)
        dark = np.maximum(0, 1 - score.real) / 2
        assert min(1 - score.real) > -1e-13
        # Do not promote a numerically uncertain sign to an observation.
        assert max(dark) < 1e-8
        success = odd(1.0) / (8 * exp(S / 2) + exp(2 * S)) ** 2
        flags = int(rng.binomial(SIZE, success))
        misses = int(rng.binomial(flags, dark.mean()))
        upper = float(betaincinv(misses + 1, flags - misses, 1 - 0.01 / WIDTH))
        data.append(
            dict(
                delay=delay,
                flashes=flags,
                dark=misses,
                upper=ceil(UNIT * upper),
                mean=pp(dark.mean()),
                worst=pp(dark.max()),
                signs=pp(score.imag),
            )
        )
    return data


def local(f, t, words, bright):
    # Single-strength herald. Calibrate against every other bright contact.
    e = t.seams.index((52, 56))
    F = f.field[bright].copy()
    F /= np.linalg.norm(F, axis=1)[:, None]
    a = f.field[e] / np.linalg.norm(f.field[e])
    index = [t.seams.index(tuple(p)) for p in words["contacts"]] + [e]
    idx = [np.flatnonzero(np.flatnonzero(bright) == i)[0] for i in index]
    out = []
    for r in words["rows"]:
        if r["sign"] < 0:
            continue
        n = r["age"]
        cross = F @ (a * rotations(f, n))
        overlap = np.sinh(S * cross) / sinh(S)
        direct = abs(overlap) ** 2
        j = int(np.argmax(direct))
        out.append(
            dict(
                age=n,
                sites=pp(direct[idx]),
                largest=pp(direct[j]),
                edge=list(t.seams[np.flatnonzero(bright)[j]]),
                changed=int(
                    (abs(direct - (np.sinh(S * (F @ a)) / sinh(S)) ** 2) > 1e-6).sum()
                ),
            )
        )
    return out


def extra(f, t, prices):
    # A channel tagging two quanta can be invisible to every odd input.
    d = 3 * f.write[:, [t.seams.index(tuple(p)) for p in prices["contacts"]]].T
    power = abs(clock.old.words(*d)) ** 2
    total = power.sum(-1)
    out = []
    for row in prices["rows"]:
        i, j = row["source"] - 1, row["out"] - 1
        a = power[:, :, i]
        p = np.exp(-total)
        one = (p * a * power[:, :, j]).mean(axis=1)
        two = (p * (total + a - 2 * a * total + a * total**2 / 2)).mean(axis=1)
        assert pp(one) == row["observed"]
        out.append(dict(source=i + 1, out=j + 1, ordinary=pp(one), reset=pp(one + two)))
    return out


def run(mounted=False):
    src = clock.src
    t, c, area, _, _, digest = src.chart(1, mounted)
    prev = json.loads(prior.FILE.read_bytes())
    prices = json.loads(clock.FILE.read_bytes())
    for d in (prev, prices):
        assert d["manifest_sha256"] == src.PINS[0] and d["archive_sha256"] == digest
    f = resolve(clock.local.Field(c.toarray(), area, t.seams, 1))
    vectors, order, powers, bright = calibrated_modes(t, f)
    theta = np.array(prices["angles"]) / prices["unit"]
    assert max(abs(theta + f.angles)) < 1e-10
    bank = samples(f, theta, vectors, order)
    counts = costs(MAX_AGE)
    p = 36 * S / odd(1.0)
    offset = sqrt(2 - 2 * sqrt(p))
    launch = odd(1.0) / (8 * exp(S / 2) + exp(2 * S)) ** 2
    e = max(item["upper"] for item in bank) / UNIT + ERR
    checks = local(f, t, prev, bright)
    for entry in checks:
        entry["terms"] = counts[entry["age"]]
    # Dephasing by a permanent line mark leaves every separate count
    # intact. A tag on a single line kills its time interference.
    tags = [
        float(np.sum(abs(amp) ** 4))
        for amp in (f.field[bright] / np.linalg.norm(f.field[bright], axis=1)[:, None])
    ]
    stop = (1 - np.cos(theta)) / 2
    assert max(counts) == 10
    assert max(r["worst"] for r in bank) < 10000
    return dict(
        release=prev["release"],
        archive_sha256=digest,
        manifest_sha256=src.PINS[0],
        prior_sha256=src.digest(prior.FILE),
        clock_sha256=src.digest(clock.FILE),
        design_sha256=src.digest(HERE / "DESIGN.md"),
        unit=UNIT,
        receiver=prev["receiver"],
        contacts=prev["contacts"],
        gain=pp(powers),
        launch=pp(launch),
        conditional=pp(p),
        scale=pp(A),
        attempts=SIZE,
        seed=SEED,
        trials=bank,
        allowance=pp(ERR),
        max_age=MAX_AGE,
        marked=[pp(min(tags)), pp(max(tags))],
        stop=pp(stop.mean()),
        one_mark=pp(1 / 52),
        histogram=np.bincount(counts).tolist(),
        first=counts.index(max(counts)),
        exact=bounds(ERR + 1e-8, offset, max(counts)),
        sample=bounds(e, offset, max(counts)),
        single_launch=pp(exp(-S) * sinh(S)),
        single=pp(S / sinh(S)),
        direct=checks,
        threshold=extra(f, t, prices),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mounted", action="store_true")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    ans = run(args.mounted)
    if args.write:
        FILE.write_text(json.dumps(ans, indent=2) + "\n")
    assert json.loads(FILE.read_bytes()) == ans
    print({k: v for k, v in ans.items() if k not in ("trials", "gain", "direct")})
    print(
        sum(x["flashes"] for x in ans["trials"]), sum(x["dark"] for x in ans["trials"])
    )
    print(ans["direct"][0], ans["direct"][-1])
