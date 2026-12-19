"""Verify the L3 sign and coexistence comparisons at receiver 1279."""

from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import sys

import numpy as np
from scipy.stats import ncx2, norm

from .audit_l3 import HERE, delivered

V = 97 / 300
ALPHA = 0.01 / 144
LIMIT = np.log(58800)


def topology(faces, counts):
    # Follow the directed sides of the oriented triangles. Opposite use of
    # each side gives opposite signs to a change of the shared link.
    adj = [set() for _ in range(642)]
    for a, b, c in faces:
        for u, v in ((a, b), (b, c), (c, a)):
            assert 0 <= u < 642 and 0 <= v < 642 and u != v and v not in adj[u]
            adj[u].add(v)
    assert all(i in adj[j] for i, row in enumerate(adj) for j in row)
    assert np.bincount(list(map(len, adj))).tolist() == counts == [0] * 5 + [12, 630]
    seen = {0}
    queue = [0]
    for i in queue:
        queue.extend(adj[i] - seen)
        seen.update(adj[i])
    assert len(seen) == 642 and 641**2 * 5 > 641 * 3000


def samples(rate):
    assert rate.shape == (4388, 642, 4)
    k = (4 * rate[..., 0] + 9 * rate[..., 2]) / 30
    yield dict(tail="all", labels=4388, width=642), k
    for first, radius in product((6, 7), (1, 5)):
        t = np.arange(first, 4384, 2) - 1
        offsets = np.arange(-radius, radius + 1, 2)
        assert np.all(offsets % 2 == 1) and len(t) == 2189
        means = k[t[:, None] + offsets].mean(axis=1)
        ids = np.broadcast_to(np.arange(642), means.shape)
        order = np.lexsort((ids, means), axis=1)
        for width, tail, shift in product((16, 64, 160), ("low", "high"), (0, 321)):
            # Rotate the scored detector array, keeping the ordering fixed.
            ix = order[:, :width] if tail == "low" else order[:, -width:]
            selected = np.take_along_axis(np.roll(k[t], -shift, axis=1), ix, axis=1)
            yield (
                dict(
                    start=first,
                    labels=len(t),
                    radius=radius,
                    width=width,
                    tail=tail,
                    shift=shift,
                ),
                selected,
            )


def moments(y, row):
    n, m = y.shape
    N = n * m
    np.testing.assert_allclose(row["mean"], y.mean(), atol=1e-12)
    # Check both bounds in the direction of the sampling distribution.
    z = row["error"] * np.sqrt(N / V)
    tail = ncx2.sf(np.sum(y**2) / V, N, N * row["second"] / V)
    np.testing.assert_allclose([norm.sf(z), tail], ALPHA, rtol=1e-7)
    for name, direction in (("negative", -1), ("positive", 1)):
        s = direction * y.sum() - row["error"] * N
        lower = max(0, s, (row["second"] * N + s) / 2)
        x = row[name]["count"]
        h = row[name]["paired"]
        assert x - 1 < lower <= x
        # At most one occurrence outside each of the h paired writes.
        assert 0 <= h <= n and n + (m - 1) * h >= x
        assert h == 0 or n + (m - 1) * (h - 1) < x


def signs(y, row):
    tests = {(r["w"], r["a"], r["b"]): r for r in row["tests"]}
    assert len(tests) == len(row["tests"]) == 12
    best = 0
    for w in (1, 1.5):
        angle = w * (y + 0.002)
        sine = np.sin(angle)
        q = np.exp(w * w * V / 2)
        r = np.exp(2 * w * w * V)
        assert 0.2 * (q + (r + 1) / 2) < 1 and 1.002 * w < np.pi
        for a in (0.4, 0.6):
            # Equivalent product form of the deconvolved statistic.
            h = sine * (q - r * np.cos(angle - w * a)) + (r - 1) * np.sin(w * a) / 2
            for b in (0.025, 0.1, 0.2):
                trial = tests[w, a, b]
                log = np.log(1 - b * h).sum()
                np.testing.assert_allclose(log, trial["log"], atol=1e-8, rtol=1e-11)
                # The reported count is the first M whose Markov upper
                # bound on the tail probability reaches the allocated size.
                c = trial["count"]
                growth = np.log(1 + 2 * b)
                assert 0 <= c <= y.size and log <= LIMIT + c * growth
                assert c == 0 or log > LIMIT + (c - 1) * growth
                best = max(best, c)
    assert best == row["negative"]
    assert row["labels_lower"] == (best + y.shape[1] - 1) // y.shape[1]


def restricted(y, certain, w, row):
    phase = (y + 0.002) * w
    q = np.exp(w * w * V / 2)
    h = np.sin(phase) * (q - q**4 * np.cos(phase - 0.6 * w))
    h += (q**4 - 1) * np.sin(0.6 * w) / 2
    logs = np.log(1 - h / 40).sum(axis=1)
    # Minimise over all completions of the unresolved labels.
    least = logs.sum() - np.maximum(0, logs[~certain]).sum()
    np.testing.assert_allclose(
        [least, logs.sum()], [row["guaranteed"], row["full"]], atol=1e-9
    )
    c = row["count"]
    assert 0 <= c <= y.size and least <= np.log(600) + c * np.log(1.05)
    assert c == 0 or least > np.log(600) + (c - 1) * np.log(1.05)
    assert row["labels"] == (c + y.shape[1] - 1) // y.shape[1]
    return logs


def mixed(spatial, negative, report):
    row = report["reading"]
    assert report["threshold"] == np.log(588000000)
    positive = (spatial - 1) / np.sqrt(642 * V) - 0.5
    # Under the union null on each label, at least one component bounds
    # the minimum in expectation after exponentiation. The cap holds always.
    full = np.column_stack((negative, positive, np.ones(len(spatial))))
    winners = np.argmin(full, axis=1)
    np.testing.assert_array_equal(
        np.bincount(winners, minlength=3),
        [row[key] for key in ("negative", "positive", "ceiling")],
    )
    score = full[np.arange(len(spatial)), winners].sum()
    np.testing.assert_allclose(score, row["score"], atol=1e-9)
    c = row["labels"]
    assert 0 <= c <= len(spatial) and score <= c + np.log(588000000)
    assert c == 0 or score > c - 1 + np.log(588000000)
    # With M true mixed writes, deleting the M largest log factors gives
    # a sum no larger than the sum on the fixed set of all nonmixed writes.
    # Each earlier deletion removes at least as much as the crossing term.
    uncapped = np.minimum(negative, positive)
    n = len(spatial) - row["trimmed_labels"]
    assert uncapped.sum() > report["threshold"] and 0 <= n < len(spatial)
    partition = np.partition(uncapped, n)
    retained = partition[:n].sum()
    excluded = retained + partition[n]
    assert retained <= report["threshold"] < excluded
    np.testing.assert_allclose(
        [retained, excluded], [row["first_retained"], row["last_excluded"]], atol=1e-9
    )


def powers(k, report):
    assert report["alpha"] == 0.01 / 30
    panels = ((d, i) for d in (1, 2, 4, 8) for i in range(d))
    for (d, i), row in zip(panels, report["results"], strict=True):
        a, b = np.linspace(0, len(k), d + 1, dtype=int)[i : i + 2]
        assert (row["parts"], row["first"], row["last"]) == (d, a + 1, b)
        y = k[a:b]
        n, m = y.shape
        # Project onto the normalized constant vector in the corner axis.
        # Both observations then have variance V per coordinate.
        x = y @ (np.ones(m) / np.sqrt(m))
        lower, upper = row["second"], row["rms"]
        q_tail = ncx2.sf(np.sum(y**2) / V, y.size, y.size * lower / V)
        s_tail = ncx2.cdf(x @ x / V, n, y.size * upper**2 / V)
        np.testing.assert_allclose([q_tail, s_tail], report["alpha"], rtol=1e-7)
        # Each exceptional label permits m instead of 2 in the bound on
        # sum(k^2)-abs(sum(k)). Search for the first feasible count.
        required = y.size * (lower - upper)
        assert row["labels"] == next(
            c for c in range(n + 1) if (n - c) * 2 + c * m >= required
        )


def audit(root):
    info, tape, _ = delivered(root)
    manifest = sha256((root / "manifest.json").read_bytes()).hexdigest()

    def read(name):
        result = json.loads((HERE / f"{name}.json").read_bytes())
        assert result["manifest"] == manifest
        plan = (HERE / f"{name.upper()}_PLAN.md").read_bytes()
        assert result["plan"] == sha256(plan).hexdigest()
        return result

    sign, neighbor = read("sign"), read("neighbor")
    both = read("both")["reading"]
    assert sign["threshold"] == LIMIT and neighbor["alpha"] == ALPHA
    topology(info["faces"], sign["degrees"])
    tests = sign["results"]
    limits = [None] + neighbor["results"]
    assert len(tests) == len(limits) == 49
    for (fields, y), score, bound in zip(
        samples(tape["rate"]), tests, limits, strict=True
    ):
        for name, value in fields.items():
            assert score[name] == value and (bound is None or bound[name] == value)
        if bound is not None:
            moments(y, bound)
        signs(y, score)
        if fields["tail"] == "all":
            powers(y, read("power"))
            error = both["sum_error"]
            np.testing.assert_allclose(norm.sf(error / np.sqrt(642 * V)), 0.005 / 4388)
            spatial = y.sum(axis=1)
            certain = spatial > 1 + error
            assert certain.sum() == both["certified"]
            np.testing.assert_allclose(spatial.min() - error, both["minimum_lower"])
            logs = restricted(y, certain, 1, both["all"])
            mixed(spatial, logs, read("mixed"))
        elif (fields["tail"], fields["radius"], fields["width"], fields["shift"]) == (
            "low",
            1,
            16,
            0,
        ):
            first = fields["start"]
            restricted(
                y,
                certain[first - 1 : 4383 : 2],
                1.5,
                both["even" if first == 6 else "odd"],
            )
    print(
        "Receiver 1279 matched 48 moment comparisons, 588 sign scores, "
        "3 restricted scores, 15 power panels and the mixed score",
        manifest,
    )


if __name__ == "__main__":
    audit(Path(sys.argv[1]))
