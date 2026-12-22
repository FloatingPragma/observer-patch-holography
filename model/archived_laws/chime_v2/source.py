"""Source projection checks, external calibration controls and exact stopped-log weights."""

from __future__ import annotations

import base64
import hashlib
import json
from math import lgamma, log, log2, sqrt
from pathlib import Path
import zlib

import numpy as np

from ..chime import sphere


def _calibration(d):
    """Find the constrained tilt by bisection, then test correlated competitors."""
    number = np.arange(d)
    cap = 1 - d / (2**d - 1)
    prior = np.exp2(-number / 2)
    prior /= prior.sum()

    def tilt(lam):
        unscaled = prior * np.exp(-lam * number)
        return unscaled / unscaled.sum()

    def fit(bound):
        lo, hi = 0.0, 4.0
        for _ in range(60):
            mid = (lo + hi) / 2
            if tilt(mid) @ number > bound:
                lo = mid
            else:
                hi = mid
        np.testing.assert_allclose(tilt(hi) @ number, bound, atol=1e-12)
        return hi

    hi = fit(cap)
    target = tilt(hi)
    np.testing.assert_allclose(
        target, np.exp2(-number) / (2 - 2.0 ** (1 - d)), rtol=1e-12
    )
    np.testing.assert_allclose(hi, log(2) / 2, atol=1e-12)
    # A diagonal competitor with lower occupation, and a pure entangled competitor
    # sqrt(p0)|00> + ... + sqrt(p_{d-1})|d-1,d-1> with identical local marginals.
    entropy = -target @ np.log(target)
    vacuum_gap = -log(prior[0]) - target @ np.log(target / prior)
    np.testing.assert_allclose(vacuum_gap, -log(target[0]) + hi * cap, atol=1e-12)
    state = np.diag(np.sqrt(target)).ravel()
    marginal = state.reshape(d, d) @ state.reshape(d, d).T
    np.testing.assert_allclose(marginal, np.diag(target), atol=1e-12)
    joint_gap = -(state**2) @ np.log(np.kron(prior, prior)) - 2 * target @ np.log(
        target / prior
    )
    np.testing.assert_allclose(joint_gap, 2 * entropy, atol=1e-12)
    return dict(
        d=d,
        cap=cap,
        prior_mean=float(prior @ number),
        multiplier=float(hi),
        projection_nats=float(target @ np.log(target / prior)),
        vacuum_gap_nats=float(vacuum_gap),
        entangled_gap_nats=float(joint_gap),
        stricter_half_cap_multiplier=fit(cap / 2),
    )


def _check_digits():
    # Four homes and two ranks retained. Every ordered distinct pair extends twice.
    ranks = np.indices((4,) * 4).reshape(4, -1).T
    valid = ranks[(np.diff(np.sort(ranks), axis=1) > 0).all(axis=1)]
    tally = np.bincount(4 * valid[:, 0] + valid[:, 1], minlength=16)
    np.testing.assert_array_equal(tally.reshape(4, 4), 2 * (1 - np.eye(4)))
    # Fair but completely correlated bits look identical on every singleton.
    correlated = np.eye(2) / 2
    np.testing.assert_allclose(correlated.sum(axis=0), [0.5, 0.5])
    np.testing.assert_allclose(correlated.sum(axis=1), [0.5, 0.5])
    load = [0, 1, 1, 1, 1, 1, 2]
    changed = np.array([5, 1, 1, 1, 1, 1, 5]) / 15
    return dict(
        valid_ballots=len(valid),
        reference_ballots=len(ranks),
        correlated_bit_gap_nats=float(
            np.log(4 * correlated.diagonal()) @ correlated.diagonal()
        ),
        balanced_load_prior=np.bincount(load, weights=changed).tolist(),
    )


def audit(log):
    """Check an actual Chime load log, including its seed, at every appointment."""
    sphere.verify(log)
    n = len(log["faces"])
    ranks = log["ballots"]
    seed = log["seed"]
    generator = np.random.Generator(np.random.PCG64(seed))
    labels = generator.integers(7, size=n)
    loads = 1 * (labels > 0) + (labels == 6)
    if (
        loads.tolist() != log["initial_loads"]
        or generator.permutation(n).tolist() != ranks
    ):
        raise ValueError("opening or priority replay failed")
    pairs = [(i, j) for i, row in enumerate(log["neighbors"]) for j in row if i < j]
    pairs.sort(
        key=lambda edge: tuple(sorted((ranks[k] for k in edge), reverse=True)),
        reverse=True,
    )
    u, v = np.array(pairs).T
    slots = np.array([log["partners"][i].index(j) for i, j in pairs])
    raw = zlib.decompress(base64.b64decode(log["records"], validate=True))
    if hashlib.sha256(raw).hexdigest() != log["records_sha256"]:
        raise ValueError("comparison digest mismatch")
    codes = np.frombuffer(raw, np.uint8).reshape(n, log["passes"], 3)
    odd = extra = 0
    for t in range(log["passes"]):
        bits = generator.integers(2, size=len(pairs), dtype=np.uint8)
        code = codes[u, t, slots]
        total = code // 27 + code // 9 % 3
        spare = total % 2
        if not np.array_equal(code // 3 % 3, total // 2 + spare * bits):
            raise ValueError("misplaced spare unit")
        odd += int(spare.sum())
        extra += int((spare * bits).sum())
    singles = int((loads == 1).sum())
    return dict(
        level=log["level"],
        seed=seed,
        records_sha256=log["records_sha256"],
        priorities_checked=n,
        home_label_histogram=np.bincount(labels, minlength=7).tolist(),
        odd_contacts=odd,
        odd_extra_at_lower_address=extra,
        unused_draws_through_stop=len(pairs) * log["passes"] - odd,
        log2_load_probability=singles * log2(5)
        - n * log2(7)
        - lgamma(n + 1) * log2(np.e)
        - odd,
        ideal=dict(prior_mean=1 / (sqrt(2) - 1), mean=1, quadrature_variance=1.5),
        calibrations=[_calibration(d) for d in (2, 4, 16, 64)],
        controls=_check_digits(),
    )


if __name__ == "__main__":
    records = Path(sphere.__file__).parent / "records"
    for level in range(4):
        packet = json.loads((records / str(level) / "home.json").read_text())
        print(json.dumps(audit(packet), allow_nan=False))
