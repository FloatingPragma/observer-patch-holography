"""Closed thresholds, terminal charge and three-pair comparisons."""

import numpy as np

from .lines import UNIT, Target, receiver, WORDS


def tag(target, amplitudes):
    """Three consecutive triples, with one weak and two colours each."""
    assert target.n == 9
    weak = np.array(target.sites) != 1
    correct = np.all(weak.reshape(-1, 3, 3).sum(axis=2) == 1, axis=1)
    q = np.diff(target.flux, axis=1, prepend=0)
    charges = q.reshape(-1, 3, 3).sum(axis=2)
    assert np.all(
        np.sort(charges[correct], axis=1) == ([-1, 2, 2] if target.p else [-1, -1, 2])
    )
    prob = np.sum(amplitudes**2, axis=1)
    state = amplitudes.copy()
    for i in [0, 2, 4]:
        mapping = [WORDS.index(w[:i] + (w[i + 1], w[i]) + w[i + 2 :]) for w in WORDS]
        state = (state - state[:, mapping]) / 2
    tagged = np.sum(state**2, axis=1) * correct
    shells = np.column_stack(
        [q[:, 4]] + [q[:, 4 - j] + q[:, 4 + j] for j in range(1, 5)]
    )
    out = {}
    for name, weights in [("all", prob), ("joint", tagged)]:
        shell = (weights @ shells) / (weights.sum() * 3)
        assert abs(sum(shell) - target.p) < 1e-10
        out[name] = dict(
            rate=float(weights.sum()),
            shells=shell.tolist(),
            signed_moment=float(shell @ (np.arange(5) ** 2)),
        )
    out["three_charges"] = float(prob[correct].sum())
    out["odd_conditional"] = out["joint"]["rate"] / out["three_charges"]
    return out


def sector(n, p, held=False):
    t = Target(n, p)
    records = []
    for b in range(-p, 5 - p):
        a, e, u = t.lowest(b, held=held)
        h, g, v = receiver(n, p, b)
        whole = [x + y for x, y in zip(a, h)]
        assert whole[0] <= (e + g) * UNIT <= whole[1]
        r = dict(
            winding=b,
            reflection=-3 * p - b,
            target=a,
            exterior=h,
            whole=whole,
            crossing_x18=(b + 3 * p) ** 2 + b**2,
            receiver_prob=(v**2).tolist(),
        )
        if b == -p:
            ground = (t, u, e + g, b)
            if n == 9:
                r["charge"] = tag(t, u)
                r["full_mean"] = (
                    e + g + (0 if held else (u**2).sum(axis=1) @ t.boundary() / 2)
                )
        records.append(r)
    assert max(r["whole"][1] - r["whole"][0] for r in records) < 10000
    assert all(records[0]["whole"][1] < r["whole"][0] for r in records[1:])
    # N: b>=5 gives 50. P: b>=4 gives 65. Include reflected sectors.
    assert 18 * records[0]["whole"][1] < 50 * UNIT
    return records, ground


def release(neutral, positive):
    return [neutral[0] - positive[1], neutral[1] - positive[0]]


def compare(n, held=False):
    a, ni = sector(n, 0, held)
    b, po = sector(n, 1, held)
    table = dict(
        neutral=a,
        positive=b,
        whole_release=release(a[0]["whole"], b[0]["whole"]),
        weak_only=release(a[0]["whole"], b[1]["whole"]),
        biased=release(a[1]["whole"], b[0]["whole"]),
        target_release=release(a[0]["target"], b[0]["target"]),
    )
    if not held:
        dark = [t.lowest(0, electric=False)[0] for t in (ni[0], po[0])]
        table["no_electric"] = release(*dark)
        assert table["no_electric"][0] <= 0 <= table["no_electric"][1]
    return table, ni, po


def all_contacts(open_table, full_table):
    positive, _ = sector(9, 1, 55)
    # For b >= 6 every possible neutral prefix plus b is nonnegative.
    # Check b=5 separately. Opposite windings reflect the open path.
    target = Target(9, 0)
    prefixes = target.flux[:, :-1]
    assert (prefixes + 6).min() >= 0
    tails = [int(((prefixes + b) ** 2).sum(axis=1).min()) for b in (5, 6)]
    floor = min(
        *(z["target"][0] for z in open_table["neutral"]),
        *(f * UNIT // 18 for f in tails),
    )
    m = full_table["positive"][0]["whole"][1]
    higher = positive[0]["whole"][0]
    minimum_slope = 54 * (higher - m)
    # E(t)-tD(t) is nondecreasing, and E(1)-D(1)
    # lies below the secant upper bound using 55/54.
    upper = m - minimum_slope - 5 * UNIT // 18
    return dict(
        neutral_tail_min_squares=tails,
        neutral_floor=floor,
        higher_exposure_55_over_54=positive,
        minimum_positive_slope_at_one=minimum_slope,
        positive_ceiling=upper,
        minimum_target_difference=floor - upper,
    )
