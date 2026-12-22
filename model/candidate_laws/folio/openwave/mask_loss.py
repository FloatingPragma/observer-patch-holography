"""Folio mask-only estimate of the accumulated logarithmic loss, conditional on paid routing."""

import json
from pathlib import Path
from bisect import bisect_left
import numpy as np

from . import balances

FILE = Path(__file__).with_suffix(".json")
H = 1 / balances.law.B
LENGTH = 2048


def kernel(n=LENGTH):
    # Coefficients of f(1/(1-z))/(1-z), indexed by failures before the first yes.
    h = H
    s = h / (1 + h)
    m = np.arange(1, n, dtype=float)
    central = np.r_[1.0, np.cumprod((m - 0.5) / m)]
    shifted = np.r_[1.0, np.cumprod(s * (m - 1.5) / m)] * np.sqrt(1 + h)
    y = np.cumsum(np.convolve(central, shifted)[:n])
    a = 2 * (y - np.cumsum(central)) / h
    z = np.cumsum(np.r_[np.log1p(h), (1 - s**m) / m]) / 2
    mu0 = (1 + np.sqrt(1 + h)) / 2
    deriv = np.cumsum(central * s ** np.arange(n)) / (2 * np.sqrt(1 + h))
    c = np.cumsum(np.r_[np.log(mu0), deriv[:-1] / m])
    return np.array([a, c, y, z])


def moments(tab, limit):
    u = 1 + H * np.arange(limit + 1)
    prob = (1 - 1 / u[:, None]) ** np.arange(tab.shape[1]) / u[:, None]
    assert (1 - 1 / u[-1]) ** (tab.shape[1] - 1) < 1e-35
    mu = (np.sqrt(u + H) + np.sqrt(u)) / 2
    mean = np.array([1 / mu, np.log(mu), np.sqrt(u + H), np.log(u + H) / 2])
    assert np.max(abs(prob @ tab.T - mean.T)) < 2e-10
    var = (prob @ (tab**2).T).T - mean**2
    cov = (prob @ (tab[::2] * tab[1::2]).T).T - mean[::2] * mean[1::2]
    # A first visit has four certain yeses. Subtracting two estimates
    # of the same moment can otherwise give a tiny negative variance.
    assert max(abs(var[:, 0]).max(), abs(cov[:, 0]).max()) < 1e-10
    var[:, 0] = 0
    cov[:, 0] = 0
    return mean, var, cov


def links(pages):
    # Every refusal followed by its own successful word. Only local version numbers
    # identify the previous visit at the receiver, never a global proposal number.
    order = [[] for _ in range(len(pages) * balances.law.M)]
    waits = []
    incoming = []
    ranks = []
    for page in pages:
        sent = iter(page["sent"])
        for t, words in enumerate(page["names"]):
            i = page["home"] * 12 + t
            first = [-1] * 4
            tries = 0
            for mask, _, _, _, j in words:
                e = next(sent)
                assert e[0] == i and e[3] == mask
                for r in range(4):
                    if first[r] < 0 and mask & (1 << r):
                        first[r] = tries
                tries += 1
                if mask != 15:
                    continue
                assert e[4] == j and min(first) >= 0
                ranks.append(len(order[i]))
                order[i].append((e[1], len(waits)))
                waits.append(first)
                incoming.append((j, e[5]))
                first = [-1] * 4
                tries = 0
            assert not tries
        assert next(sent, None) is None
    prev = []
    for j, v in incoming:
        line = order[j]
        pos = bisect_left(line, (v,))
        prev.append(line[pos - 1][1] if pos else len(waits))
    return np.array(waits), np.array(prev), np.array(ranks)


def calculate(w, prev, k):
    table = kernel()
    means, var, cov = moments(table, k.max())
    a, c, y, z = means[:, k]
    va, vc, vy, vz = var[:, k]
    ac, yz = cov[:, k]
    y, z, vy, vz, yz = [
        np.r_[t, zero] for t, zero in [(y, 1), (z, 0), (vy, 0), (vz, 0), (yz, 0)]
    ]

    def paired(index):
        loss = 2 * (a * y[index] + c - z[index] - 1)
        assert min(loss) > -1e-12
        grouped = np.bincount(index, weights=a, minlength=len(y))
        times = np.bincount(index, minlength=len(y))
        variance = 4 * (
            np.sum(va * y[index] ** 2 + vc + 2 * ac * y[index] + va * vy[index])
            + np.sum(grouped**2 * vy + times**2 * vz - 2 * grouped * times * yz)
        )
        hits = []
        for r in (0, 2):
            u, v = table[:2, w[:, r]]
            b, d = table[2:, w[:, r + 1]]
            hits.append(
                float(2 * np.sum(u * np.r_[b, 1][index] + v - np.r_[d, 0][index] - 1))
            )
        return dict(
            rank=float(loss.sum()),
            mask=hits,
            sd=float(np.sqrt(variance)),
            combined=float(np.mean(hits)),
            combined_sd=float(np.sqrt(variance / 2)),
        )

    shifted = np.roll(prev, 1)
    original = paired(prev)
    rotated = paired(shifted)
    # The log terms cancel between the two assignments. Keep both
    # shared endpoint effects and each independent sender/receiver product.
    weights = np.bincount(shifted, weights=a, minlength=len(y)) - np.bincount(
        prev, weights=a, minlength=len(y)
    )
    paired_var = 2 * (
        np.sum(weights**2 * vy)
        + np.sum(
            va
            * (
                (y[shifted] - y[prev]) ** 2
                + (prev != shifted) * (vy[prev] + vy[shifted])
            )
        )
    )
    return dict(
        steps=len(w),
        maximum_rank=int(k.max()),
        maximum_failures=int(w.max()),
        measured=original,
        shifted=rotated,
        change=dict(
            rank=rotated["rank"] - original["rank"],
            mask=rotated["combined"] - original["combined"],
            sd=float(np.sqrt(paired_var)),
        ),
    )


def verify():
    references = json.loads(balances.FILE.read_text())
    board = balances.law.federation(1)
    report = {}
    for seed in balances.OPENINGS:
        pages = balances.law.settle(board, balances.start(seed), seed=seed)
        assert balances.readings.digest(pages) == references[str(seed)]["digest"]
        report[str(seed)] = calculate(*links(pages))
        del pages
    return report


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    observed = verify()
    stored = json.loads(FILE.read_text())

    def match(a, b):
        if isinstance(a, dict):
            assert a.keys() == b.keys()
            for key in a:
                match(a[key], b[key])
        else:
            np.testing.assert_allclose(a, b, rtol=1e-9, atol=1e-9)

    match(observed, stored)
    print(json.dumps(observed, indent=2))
