"""Conditional entropy of all active signs on the eight measured protocols."""

from itertools import product
import json
from math import log2

import numpy as np
from scipy.special import entr

from ..reader import arrangements, field, layers, ports, sphere, STEP
from ..seat_joint import run
from .matched import deliveries


def predict(head, tape):
    mesh, left, right, a, b, x = arrangements(head, tape["lab"])
    n = head["passes"]
    code = sphere._codes(head).reshape(mesh.n, n, 3).transpose(1, 0, 2)
    prob = np.full((n, mesh.n), -1.0)
    hand = np.tile(field.RESET, (mesh.n, 1))
    for t in range(n):
        phase = (tape["lo"][t] - tape["hi"][t]) / np.sqrt(12)
        turn = field.pulses(ports.H[mesh.port], phase)
        if not t:
            link = turn.copy()
            electric = np.zeros_like(link)
        hand = hand @ STEP.T
        gain = x[t] - a[t]
        moving = ((a[t] + b[t]) % 2 == 1) & (gain != 0)
        for e in layers(mesh, left[t], right[t]):
            i, j = mesh.pair[e].T
            hand[i] = (turn[e] @ hand[i, :, None])[..., 0]
            hand[j] = (field.adjoint(turn[e]) @ hand[j, :, None])[..., 0]
            swap = e[moving[e]]
            lo, hi = mesh.pair[swap].T
            hand[lo], hand[hi] = (
                (field.adjoint(link[swap]) @ hand[hi, :, None])[..., 0],
                (link[swap] @ hand[lo, :, None])[..., 0],
            )
        fire = ((code[t] // 27 != code[t] // 3 % 3).any(1)) & (
            code[t, :, 2] // 3 % 3 == 1
        )
        view = hand[:, 0] + np.where(np.arange(mesh.n) % 2, -1j, 1) * hand[:, 3]
        prob[t, fire] = abs(view[fire]) ** 2 / 2
        hand[fire] = field.RESET
        _, grad = field.loops_and_gradient(mesh, link)
        electric += gain[:, None, None] * field.Y - field.H * grad
        link = link @ field.drift(electric)
    if np.any(prob > 1 + 1e-10) or not np.isfinite(prob).all():
        raise ValueError("unphysical probability")
    return np.minimum(prob, 1.0), int(code[2, 105, 2])


def verify_signs(key, p):
    # Post-prediction only. Neither the random stream nor outcomes enter predict.
    with run.opening(("mask", key)):
        sample = run.s.law.simulate(2, run.SEED, late=True)
    case = json.loads((run.VIEW / "manifest.json").read_bytes())["cases"][f"{key:03}"]
    if run.old.feedback.full_digest(sample) != case["full"]:
        raise ValueError("different tape")
    _, _, signs, seal = run.s.law.deliver(*sample, 0)
    if seal != case["seals"][0]:
        raise ValueError("receiver")
    active = p >= 0
    expected = np.zeros_like(signs)
    expected[active] = np.where(
        np.random.default_rng([run.SEED, 638]).random(active.sum()) < p[active], 1, -1
    )
    np.testing.assert_array_equal(expected, signs)
    return signs


def entropy(q):
    return float(entr(q).sum() / np.log(2))


def word_cost(q):
    if not np.all((q >= 0) == (q[0] >= 0)):
        raise ValueError("trigger has winner information")
    active = q[0] >= 0
    diff = np.ptp(q, axis=0) > 1e-10
    count = int(diff.sum())
    if count > 2:
        raise ValueError("unexpected extra destinations")
    common = q[0, active & ~diff]
    if count == 0:
        return entropy(common) + entropy(1 - common)
    # Average products. Averaging marginals would discard a correlation.
    variable = q[:, diff]
    joint = np.array(
        [
            np.prod(np.where(bits, variable, 1 - variable), axis=1).mean()
            for bits in product((0, 1), repeat=count)
        ]
    )
    return entropy(common) + entropy(1 - common) + entropy(joint)


def report():
    pairs = [predict(h, t) for h, t, _ in deliveries()]
    prob = np.stack([p for p, _ in pairs])
    signs = np.stack([verify_signs(i, p) for i, p in enumerate(prob)])
    words = np.array([w for _, w in pairs])
    classes = [0, 40, 10, 30, 12, 28]
    groups = [np.flatnonzero(words == w) for w in classes]
    rows = []
    for stop in range(3, prob.shape[1] + 1):
        costs = np.array([word_cost(prob[g, :stop]) for g in groups])
        extra = float(costs[2:].mean() - costs[:2].mean())
        # With the actual hand stream fixed, only the two duplicated
        # words can split. Keep the senders and the nulls.
        splits = sum(
            len(set(signs[i, :stop].tobytes() for i in g)) == 2 for g in groups[:2]
        )
        rows.append(
            dict(
                stop=stop,
                measured_splits=splits,
                empirical_slope_bits=-1 + splits / 2,
                conditional_bits=costs.tolist(),
                extra_bits=extra,
                model_slope_bits=-1 - extra,
                necessary_sign_and_size=extra >= 1,
            )
        )
    return dict(
        words=classes,
        checked=int(np.count_nonzero(signs)),
        prefixes=rows,
        conditional_limit_bits=log2(2),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
