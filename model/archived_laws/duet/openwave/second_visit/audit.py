"""Locate the tag-count discrepancy in the two frozen sets of launches."""

import json

import numpy as np
from scipy.stats import binom


from . import confirm, echo, sample


def stage_counts(initial, subsequent):
    counts = []
    for sign in (1, -1):
        s, n, t, m, b, u, r, w = np.array(initial["rows"]).T
        first = (s == sign) & np.isin(t, [0, 3])
        both = first & (b == 0) & np.isin(u, [0, 3])
        counts.append(
            [
                int(w[mask].sum())
                for mask in (
                    (s == sign) & (t >= 0),
                    first,
                    first & (b >= 0) & (b < 3),
                    first & (b == 0),
                    both,
                    both & (u == t),
                )
            ]
        )
    following = np.array([subsequent["stages"][s] for s in ("1", "-1")]).sum(axis=1)
    return np.array(counts), following


def prediction(panel):
    x = panel["all_marks"]
    tag = x["refund_tags"]["0"]
    p0 = x["weight_per_launch"]
    p1 = 2 * p0 * tag["tag_probability"]
    p2 = p1 * tag["shared_total"]
    p3 = p1 * tag["shared_move"]
    p4 = x["informative_per_launch"]
    return np.array([p0, p1 / p0, p2 / p1, p3 / p2, p4 / p3, x["agreement"]])


def tail(n, p, k):
    # Exact finite mixture of the two signs, evaluated numerically.
    # The informative count is in the lower tail in both archives.
    x = np.arange(k + 1)
    return float(np.dot(binom.pmf(x, n, p[0]), binom.cdf(k - x, n, p[1])))


def audit(initial, subsequent, analytic):
    one, two = stage_counts(initial, subsequent)
    prob = np.array([prediction(x) for x in analytic["panels"]])
    # Condition on the six equally likely load settings at approval.
    # H holds before refund has probability 5 / 6**(H+1) given refund.
    z = np.exp(1j * np.pi / 6)
    tag = (1 + 1 / np.sqrt(5)) * (1 - (5 / (z * (6 - z))).real) / 4
    np.testing.assert_allclose(prob[:, 0], 1 / 5, atol=1e-12, rtol=0)
    np.testing.assert_allclose(prob[:, 1], tag, atol=1e-12, rtol=0)
    streams = [
        np.random.default_rng([seed, bit]).bit_generator.state["state"]
        for seed in [sample.SEED, *confirm.SEEDS] for bit in (0, 1)
    ]
    for key in ("state", "inc"):
        assert len({x[key] for x in streams}) == len(streams)
    results = {}
    for label, counts, seeds in (
        ("first", one, 1),
        ("confirmation", two, 4),
        ("combined", one + two, 5),
    ):
        n = seeds * sample.N
        sizes = np.column_stack([[n, n], counts[:, :-1]])
        expected = (prob * sizes).sum(axis=0)
        sd = np.sqrt((sizes * prob * (1 - prob)).sum(axis=0))
        draws = counts.sum(axis=0)
        exposure = prob[:, :5].prod(axis=1)
        results[label] = dict(
            per_sign=counts.tolist(),
            observed=draws.tolist(),
            expected_given_previous=expected.tolist(),
            standardized=((draws - expected) / sd).tolist(),
            informative_expected=float(n * exposure.sum()),
            lower_tail=tail(n, exposure, int(draws[4])),
            refund_tail=float(binom.cdf(draws[0], 2 * n, 1 / 5)),
            first_tag_tail=float(binom.cdf(draws[1], draws[0], tag)),
        )
    return results


def collect():
    def get(mod):
        return json.loads(mod.OUT.read_text())

    return audit(get(sample), get(confirm), get(echo))


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2))
