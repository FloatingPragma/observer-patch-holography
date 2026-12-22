"""Classical recovery of a missing meter law, with no generated readings."""

from itertools import combinations
import json
from math import sqrt
import numpy as np
from scipy.stats import norm, pearsonr, chi2
from ...unison_loom import balance
from ...unison_reply import packet
from . import bearing, bearing_runs as runs, remote, remote_score as ds

TARGET = [1, 13]
ALLOWED = [j for j in range(30) if j not in TARGET]


def contrast():
    # Calibration uses measured shifts. The three signs for edge 0
    # in the remote experiment give an independent check of oddness.
    trials = []
    sweep = []
    for name, (_, t, _) in runs.load():
        (sweep if name.startswith("sweep-") else trials).append(bearing.read(t))
    d = (np.array(sweep[1::2]) - np.array(sweep[::2])) / 2
    return d, np.array(trials)


def source(x, cols):
    # Use closes 2..24 and corresponding opening midpoints 3..25.
    return x[:, :23, cols].reshape(len(x), -1)


def goal(x, last):
    return x[:, (-1 if last else 0) :, TARGET].reshape(len(x), -1)


def pairwise(m):
    return np.sum((m[:, None] - m[None, :]) ** 2, axis=2)


def test_channel(means, readings, cols, last):
    a, b = source(means, cols), goal(means, last)
    transform = np.linalg.pinv(a, rcond=1e-8) @ b
    defect = np.max(abs(a @ transform - b))
    norm2 = np.linalg.norm(transform, 2)
    # Positive inputs then negative, for both calibration and certificates.
    pa = pairwise(np.r_[a, -a])
    pb = pairwise(np.r_[b, -b])
    gain = (pb - pa) / 6
    i, j = np.unravel_index(np.argmax(gain), gain.shape)

    def setting(k):
        return [runs.GRID[2 * (int(k) % len(a))][0], 1 if k < len(a) else -1]

    result = dict(
        rank=int(np.linalg.matrix_rank(a, tol=1e-8)),
        error=float(defect),
        slope=float(norm2),
    )
    if gain[i, j] > 1e-8:
        # For the two settings the minimum equal-prior error is
        # Phi(-||delta||/(2 sqrt(3))). A stochastic map cannot reduce it.
        result["obstruction"] = dict(
            pair=[setting(i), setting(j)],
            input_kl=float(pa[i, j] / 6),
            output_kl=float(pb[i, j] / 6),
            error_gap=float(
                norm.cdf(-sqrt(pa[i, j] / 12)) - norm.cdf(-sqrt(pb[i, j] / 12))
            ),
        )
    if defect < 1e-8 and norm2 < 1:
        # A disjoint real target has independent errors. Audit the
        # measured minus linear estimate with PLUS variance. No sampling.
        y = goal(readings, last)
        r = y - source(readings, cols) @ transform
        cov = 3 * (np.eye(b.shape[1]) + transform.T @ transform)
        value = float(np.sum(r * np.linalg.solve(cov, r.T).T))
        result["audit"] = dict(
            chi2=value,
            df=r.size,
            upper_tail=float(chi2.sf(value, r.size)),
            noise_margin=float(1 - norm2**2),
        )
    return result


def subsets(means, last):
    # BB^T <= AA^T is equivalent to B=A R with R a contraction.
    # In this function columns are measurement channels.
    base = source(means, bearing.CHANNELS["local"])
    b = goal(means, last)
    left = base @ base.T - b @ b.T
    optional = [0, 2, 4, 5, 6, 7, 10, 11]
    extra = {}
    for k in optional:
        a = source(means, [k, k + 12])
        extra[k] = a @ a.T
    answers = []
    counts = []
    for count in range(9):
        tried = incompatible = 0
        best_failure = None
        for added in combinations(optional, count):
            tried += 1
            diff = left + sum((extra[k] for k in added), start=np.zeros_like(left))
            distances = np.diag(diff)
            worst_pair = np.min(distances[:, None] + distances[None, :] - 2 * abs(diff))
            incompatible += int(worst_pair < -1e-8)
            smallest = float(np.linalg.eigvalsh(diff)[0])
            if smallest > -1e-8:
                answers.append(list(added))
            else:
                best_failure = (
                    smallest if best_failure is None else max(smallest, best_failure)
                )
        counts.append(
            dict(
                added=count,
                tried=tried,
                pair_obstructions=incompatible,
                best_failed_eigenvalue=best_failure,
            )
        )
        if answers:
            return answers, counts
    raise ValueError("no contraction")


def driven():
    # Two disjoint probes. The direction is calibrated before looking
    # at the noise in the chosen signed arm. No conditioning on release.
    signs = np.random.default_rng([remote.SEED, 2]).choice([-1, 1], remote.N)
    four = [0, 10, 11, 12, 22, 23]

    def project(x, v):
        return float(np.sum(x * v) / sqrt(3 * np.sum(v * v)))

    pairs = []
    for (key, n, _, s), (name, (i, t, _)) in zip(
        remote.cases(), remote.load(), strict=True
    ):
        if key != name:
            raise ValueError("order")
        if s != signs[n]:
            continue
        if not pairs:
            c = balance.loops(i, balance.design(i)[0]).astype(int)
            a = ds.template(i)
            b = bearing.forecasts(c)[1][:, four]
            scale = np.array([np.linalg.norm(v) / sqrt(3) for v in (a, b)])
        pairs.append(
            [
                project(ds.local(t, i["faces"][14]), a),
                project(bearing.read(t)[:, four], b),
            ]
        )

    def stats(x):
        r = pearsonr(*x.T)
        return dict(
            r=float(r.statistic),
            tail=float(r.pvalue),
            fisher=list(r.confidence_interval()),
            mean_product=float(np.mean(np.prod(x, axis=1))),
        )

    x = np.array(pairs)
    return dict(
        n=len(x),
        drive=scale.tolist(),
        product=float(scale.prod()),
        raw=stats(x),
        residual=stats(x - signs[:, None] * scale),
    )


def report():
    means, readings = contrast()
    d = dict(
        receipts=[packet.digest(x.BOOK) for x in (runs, remote)], correlation=driven()
    )
    for last, label in ((True, "last"), (False, "stream")):
        d[label] = {
            k: test_channel(means, readings, cols, last)
            for k, cols in (
                ("local", bearing.CHANNELS["local"]),
                ("two", bearing.CHANNELS["two"]),
                ("others", ALLOWED),
            )
        }
        answers, counts = subsets(means, last)
        d[label]["counts"] = counts
        d[label]["minimal"] = answers
        cols = bearing.CHANNELS["local"] + [j for i in answers[0] for j in (i, i + 12)]
        d[label]["first_minimal"] = test_channel(means, readings, cols, last)
    return d


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
