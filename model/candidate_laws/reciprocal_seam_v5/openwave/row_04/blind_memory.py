"""One holder, unknown start mixture, no phase pulses. Read all settings on fresh copies."""

import json
from hashlib import sha256
from math import log, sqrt
from pathlib import Path

import numpy as np

from . import field_forecast, field_release, field_sites

OUT = Path(__file__).with_suffix(".json")
N, SEED, HELD = 2**22, 202612171609, 8
# Two banks per reader, one contrast and one flip rate, plus every remote prediction.
COMPARISONS = 2 * (33 * (2 + 2 * HELD) + 5 * (2 + 4 * HELD))
EPS = sqrt(log(2 * COMPARISONS / 1e-6) / (2 * N))


def schedule(d):
    n, gaps = {3: (8, (4,)), 5: (16, (1, 3, 5))}[d]
    return n, [(t, t + k) for k in gaps for t in range(n - k)]


def frame(v):
    """Affine part on I/d and response to traceless Hermitian variations."""
    d = v.shape[1]
    e = v[:, :, None].conj() * v[:, None, :]
    diag = abs(v) ** 2
    i, j = np.triu_indices(d, 1)
    a = e[:, i, j]
    return diag.mean(axis=1), np.column_stack(
        (diag[:, :-1] - diag[:, -1:], 2 * a.real, 2 * a.imag)
    )


def calibration(case, x):
    """Depends only on the registered guide and observer, including the fixed exterior."""
    _, _, u = next(field_forecast.panel(case))
    d = len(u)
    n, pairs = schedule(d)
    powers = np.array([np.linalg.matrix_power(u, j) for j in range(n + HELD)])
    v = powers[:, x]
    missed = [v[s] - v[s - t, x] * v[t] for t, s in pairs]
    base, train = frame(np.vstack((v[:n], missed)))
    dest = np.delete(powers[n:], x, axis=1).reshape(-1, d)
    offset, target = frame(dest)
    weights = target @ np.linalg.pinv(train)
    return offset - weights @ base, weights


def predict(case, x, counts):
    offset, w = calibration(case, x)
    p = offset + w @ (np.asarray(counts) / N)
    # Weighted Hoeffding, including a fresh validation bank per position and stop.
    error = EPS * np.sqrt(1 + np.sum(w**2, axis=1)) + 1e-8
    return p, error


def probabilities(case, x, ages):
    """Simulate the stated lottery. Empty ages denotes a uniform sharp placement."""
    u = np.linalg.multi_dot(list(reversed(field_release.gates(case))))
    d = len(u)
    n, pairs = schedule(d)
    if ages:
        launch = field_release.launch(case)
        v = np.column_stack([np.linalg.matrix_power(u, k) @ launch for k in ages])
    else:
        v = np.eye(d, dtype=complex)
    v = v / sqrt(v.shape[1])
    live = []
    for _ in range(n + HELD):
        live.append(v)
        v = u @ v
    p = np.array([np.sum(abs(v) ** 2, axis=1) for v in live])
    train = list(p[:n, x])
    for t, s in pairs:
        miss = live[t].copy()
        miss[x] = 0
        for _ in range(s - t):
            miss = u @ miss
        train.append(np.sum(abs(miss[x]) ** 2))
    # A separate uniform choice of first stop. Compare unconditional events.
    hit = np.zeros_like(live[0])
    rates = []
    for t in range(n - 1):
        hit[x] = live[t][x]
        mid = u @ hit
        yes = np.zeros_like(mid)
        yes[x] = mid[x]
        no = mid - yes
        rates.append(
            (
                np.sum(abs(no) ** 2),
                np.sum(abs((u @ mid)[x]) ** 2),
                np.sum(abs((u @ yes)[x]) ** 2 + abs((u @ no)[x]) ** 2),
            )
        )
    a = np.array(rates)
    return (
        np.asarray(train),
        np.delete(p[n:], x, axis=1).ravel(),
        np.r_[a[:, 0].mean(), a[:-1, 1:].mean(axis=0)],
    )


def report():
    source = json.loads(field_sites.FILE.read_bytes())
    field_sites.verify(source)
    age, train, test, probe = (
        np.random.default_rng(s) for s in np.random.SeedSequence(SEED).spawn(4)
    )
    readers = []
    for case in source["cases"]:
        ages = age.integers(1, 4097, size=3).tolist()
        for x, name in enumerate(case["keys"]):
            banks = []
            for mix in (ages, []):
                early, held, extra = probabilities(case, x, mix)
                observations = train.binomial(N, early)
                p, err = predict(case, x, observations)
                remote = test.binomial(N, held)
                assert np.all(abs(p - remote / N) < err)
                banks.append(
                    {
                        "training": observations.tolist(),
                        "held": remote.tolist(),
                        "motion": probe.binomial(N, extra).tolist(),
                    }
                )
            readers.append({"home": name, "unmasked_ages": ages, "banks": banks})
    return {
        "manifest": source["manifest"],
        "registration": sha256(field_sites.FILE.read_bytes()).hexdigest(),
        "seed": SEED,
        "trials": N,
        "comparisons": COMPARISONS,
        "readers": readers,
    }


def summary(record):
    readers = iter(record["readers"])
    results = []
    for case in field_sites.cases():
        for x, name in enumerate(case["keys"]):
            row = next(readers)
            assert row["home"] == name
            for bank in row["banks"]:
                p, err = predict(case, x, bank["training"])
                delta = abs(p - np.array(bank["held"]) / N)
                flip, skip, middle = np.array(bank["motion"]) / N
                results.append([len(p), delta.max(), err.max(), flip, middle - skip])
    return np.array(results)


if __name__ == "__main__":
    data = report()
    OUT.write_text(json.dumps(data, separators=(",", ":")) + "\n")
    out = summary(data)
    print(int(out[:, 0].sum()), out.max(axis=0), out.min(axis=0), EPS)
