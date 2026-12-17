"""A survey that changes the pilot word on a written tick. Holographic World v5."""

import argparse
import json
from hashlib import sha256
from math import sqrt
from pathlib import Path

import numpy as np
from scipy.special import betainc

from ...skywalk import kernel
from .. import experiment, panel

ROOT = Path(__file__).parent
SEED = 202612171543
N = 2**48
M = 8192
X = 32
SHA = "e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a"


def registration():
    path = ROOT / "../../../../../../cloud/receipts/level202-r13952/manifest.json"
    assert (
        sha256(path.read_bytes()).hexdigest()
        == panel.sky.registration()["manifest"]
        == SHA
    )
    record = kernel.HERE / "receipt.json"
    raw = json.loads(record.read_text())
    assert raw["registration"]["manifest"] == SHA
    return sha256(record.read_bytes()).hexdigest()


def coefficients(end):
    # Accumulate with the wider platform type where available.
    k = np.arange(1, end + 1, dtype=np.longdouble)
    return np.r_[np.longdouble(1), np.cumprod((2 * k - 1) / (2 * k))]


def durations(bound):
    # Average survival and terminating events over a fresh radius held until reset.
    c = coefficients(bound)
    J = np.longdouble(1)
    I = []
    for i in range(bound + 1):
        I.append((2 - J) / (2 * i + 3))
        J = (J + I[-1]) / 2
    I = np.array(I)
    survival = 3 * c * I
    mismatch = 3 * c[:-1] * (I[:-1] - I[1:])
    tie = 3 * c[:-1] * I[1:] / np.arange(2, 2 * bound + 1, 2)
    np.testing.assert_allclose(
        mismatch + tie + survival[1:], survival[:-1], atol=1e-15, rtol=0
    )
    return survival, mismatch, tie


def draw(rng):
    live, hits, ties = durations(M)
    # Keep the censored total, plus both terminal causes in dyadic blocks.
    rows = []
    left = N
    cost = 0
    hit = tie = weighted = 0
    for j, (u, h, t) in enumerate(zip(live[:-1], hits, ties, strict=True), 1):
        cost += left
        weighted += left
        a = int(rng.binomial(left, float(h / u)))
        b = int(rng.binomial(left - a, float(t / (u - h))))
        hit += a
        tie += b
        left -= a + b
        if j & (j - 1) == 0:
            rows.append([j, hit, tie, left, weighted])
            hit = tie = weighted = 0
    return {"capped_pairs": cost, "survivors": left, "dyadic": rows}


def interval(data):
    cap = data["capped_pairs"] / N
    error = sqrt(2 * X * 12 * sqrt(M) / N) + 2 * X * M / (3 * N) + 1e-9
    last = float(coefficients(M)[-1])
    high = 6 * last
    low = high * (M + 1) / (M + 1.5) * (1 - 1 / M)
    return [
        1 / (cap + error + high),
        1 / (cap + (low + high) / 2),
        1 / (cap - error + low),
    ]


def direct(rng, rad, cut):
    # Literal independent pairs until disagreement or equal transverse tallies.
    left = np.arange(len(rad))
    gap = np.zeros(len(rad), dtype=int)
    n = 0
    counts = []
    for i in range(cut):
        n += len(left)
        p = (1 + rad[left]) / 2
        signs = rng.random((2, len(left))) < p
        gap[left] += rng.integers(2, size=len(left)) - rng.integers(2, size=len(left))
        left = left[(signs[0] == signs[1]) & (gap[left] != 0)]
        if (i + 1) & (i + 2) == 0:
            counts.append([i + 1, n, len(left)])
        if not len(left):
            break
    return counts


def word_control():
    # Re-use the exact word, sign and clock bank generation from the earlier survey.
    old = np.random.default_rng(kernel.SEED)
    v = kernel.candidates(old, kernel.WORDS)
    _, s = kernel.measured(old, v)
    assert sum(s == 0) == 17
    d = s * s / 2
    horizons = [8, 32, 128, 512, 2048, M]

    def reciprocal(h):
        z = 2 * h * float(coefficients(h)[-1])
        keep = d > 0
        a = np.full(len(d), z)
        a[keep] = betainc(0.5, h, d[keep]) / np.sqrt(d[keep])
        return len(d) / sum(a)

    surv = durations(M)[0]
    return {
        "words": len(d),
        "clipped_zero": int(sum(d == 0)),
        "rows": [[m, float(reciprocal(m)), float(1 / sum(surv[:m]))] for m in horizons],
    }


def run():
    digest = registration()
    rng = np.random.default_rng(SEED)
    tape = draw(rng)
    radius = rng.random((2**18, 3)).max(axis=1)
    return {
        "manifest": SHA,
        "word_receipt_sha256": digest,
        "seed": SEED,
        "cycles": N,
        "dwell": tape,
        "rate": interval(tape),
        "word_check": word_control(),
        "literal_cycles": len(radius),
        "literal": direct(rng, radius, 512),
    }


def main():
    args = argparse.ArgumentParser()
    args.add_argument("--write", action="store_true")
    data = run()
    p = ROOT / "reference.json"
    if args.parse_args().write:
        p.write_text(json.dumps(data, indent=2) + "\n")
    else:
        experiment.replay(data, json.loads(p.read_text()))
    print(data["rate"], data["word_check"], data["literal"])


if __name__ == "__main__":
    main()
