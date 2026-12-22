"""Recover input moments from free trajectories, once with real terminal readings."""

import json
from math import log, sqrt
import numpy as np
from flint import arb, acb_mat, ctx
from ..frames import launch
from . import after_pair, conjugate_check, conjugates, fresh, registration, tetrahedron


def axis(word, types, pulses):
    u = acb_mat([[1, 0], [0, 1]])
    for e, s in word:
        u = pulses[types[e], s] * u
    z = u.conjugate().transpose() * acb_mat([[-1, 0], [0, 1]]) * u
    real = [z[1, 0].real, z[1, 0].imag, (z[0, 0] - z[1, 1]).real / 2]
    vals = list(map(float, real))
    assert all(abs(r - x) < arb("1e-12") for r, x in zip(real, vals, strict=True))
    return vals


def panel(path, digest, types):
    _, samples, tags, audit, sha = registration.extract(path, list(range(20)))
    assert digest == sha
    with ctx.workprec(160):
        pulses = conjugate_check.pulses()
        rows = np.array([axis(word, types, pulses) for word, *_ in samples])
    singles = rows[::2], rows[1::2]
    pairs = np.einsum("ia,ib->iab", *singles).reshape(-1, 9)
    values = (2 * tags - 1).reshape(-1, 2)
    return (*singles, pairs), np.column_stack([values, values.prod(axis=1)]), audit


def inverse(a):
    pinv = np.linalg.pinv(a)
    gain = np.linalg.norm(pinv, np.inf)
    residual = np.linalg.norm(pinv @ a - np.eye(a.shape[1]), np.inf)
    assert residual < 1e-11
    return pinv, dict(
        minimum=float(np.linalg.svd(a, compute_uv=False)[-1]),
        gain=float(gain),
        width=float(sqrt(2 * log(30 / 0.05)) * np.max(np.linalg.norm(pinv, axis=1))),
    )


def losses(target, guess):
    return np.mean((target - guess) ** 2, axis=0).tolist()


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    types = conjugates.dictionary(registration.frame())
    earlier = panel(
        launch.OUT,
        "3e662e452abf572dac6dc70e327d92c79f240586d53d0a1ed287a11b2da2de09",
        types,
    )
    later = panel(
        launch.SECOND,
        "d39d5d0c0ba30746d5ce0d83288fc4a60de966b1735636b9ec5aef5583555063",
        types,
    )
    new = panel(fresh.OUT, conjugate_check.DIGEST, types)
    train = [np.vstack([u, v]) for u, v in zip(earlier[0], later[0], strict=True)]
    observed = np.vstack([earlier[1], later[1]])
    assert observed.shape == (144, 3) and new[1].shape == (192, 3)
    info = []
    fit = []
    for a, y in zip(train, observed.T, strict=True):
        pinv, stats = inverse(a)
        fit.append(pinv @ y)
        info.append(stats)
    pred = np.column_stack([a @ x for a, x in zip(new[0], fit, strict=True)])
    independent = pred.copy()
    independent[:, 2] = pred[:, 0] * pred[:, 1]
    product = independent.copy()
    for j in (0, 1):
        product[:, j] /= max(1, np.linalg.norm(fit[j]))
    product[:, 2] = product[:, 0] * product[:, 1]
    flat = observed.mean(axis=0)
    # Unblind the supplied preparations and stored simulator test values only now.
    z = np.array([0.0, 0.0, -1.0])
    ref = [z, z, np.outer(z, z).ravel()]
    for mats, _, audit in (earlier, later, new):
        sharp = np.column_stack([a @ x for a, x in zip(mats, ref, strict=True)])
        tetrahedron.check((1 + sharp[:, :2].ravel()) / 2, audit)
    scores = {
        key: losses(new[1], v)
        for key, v in (
            ("flat", flat),
            ("linear", pred),
            ("independent", independent),
            ("product", product),
            ("opening", sharp),
        )
    }
    late = [inverse(mat)[1] for mat in new[0]]
    _, error = after_pair.stopped_bound()
    # Repeat the clock decision with twice as many ready marks.
    assert after_pair.TICKS == 6144
    bounds = [
        (4 if i < 2 else 24) * error**2 * stat["gain"] + 1e-9
        for i, stat in enumerate(late)
    ]
    return dict(
        earlier=info,
        fit=[a.tolist() for a in fit],
        max_error=float(np.max(abs(np.concatenate(fit) - np.concatenate(ref)))),
        pooled_mean=flat.tolist(),
        scores=scores,
        late=late,
        bias=bounds,
        max_contrast=float(np.max(abs(pred))),
    )


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
