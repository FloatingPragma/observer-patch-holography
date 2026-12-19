"""One step ahead on every still common flow, starting with the first pp close."""

import numpy as np

from ...pair_motion import forecast
from ..read import peak


def compare(keys, data, f, window, tolerance=1e-7):
    n, _, steps, _ = f.shape
    labels = data["lab"].reshape(n, 4, steps, 80, 3).astype(int)
    words = data["words"].reshape(n, 4, steps, 80, 3)
    wins = data["wins"].reshape(f.shape)
    closes = data["close"].reshape(n, 4, steps - 1, 120)
    homes = np.arange(80)[:, None]
    index = np.full((80, 80), -1, int)
    a, b = forecast.PAIRS.T
    index[a, b] = index[b, a] = np.arange(len(a))
    peers = labels[:, 0, 0]
    slots = index[homes, peers]
    if np.any(slots < 0) or np.any(peers[:, None] != labels[:, :, 0]):
        raise ValueError("wrong ballot slots")
    orientation = np.where(homes < peers, 1, -1)
    delta = f[:, :, 0] - f[:, :1, 0]
    same = np.ones(n, bool)
    order = same.copy()
    reports = []
    for t in range(1, steps):
        valid = window > t
        eligible = same & valid
        if np.any((wins[:, 0:1, t] != wins[:, :, t])[valid]):
            raise ValueError("different offers")
        q = words[:, :, t - 1, :, -1].astype(int) // 3 % 3
        np.testing.assert_array_equal(
            q[eligible], np.repeat(q[eligible, :1], 4, axis=1)
        )
        load = q[:, 0]
        difference = load[:, :, None] - load[np.arange(n)[:, None, None], peers]
        pred = closes[:, :1, t - 1] + delta
        error = peak((pred - closes[:, :, t - 1])[eligible])
        if error > tolerance:
            raise ArithmeticError("different closing offset")
        margin = np.inf
        for arm in range(4):
            meter = pred[:, arm][np.arange(n)[:, None, None], slots]
            cost = difference * orientation * meter - abs(difference) / 2
            for i, j in ((0, 1), (0, 2), (1, 2)):
                active = eligible[:, None] & (
                    (difference[:, :, i] != 0) | (difference[:, :, j] != 0)
                )
                margin = min(
                    margin,
                    np.min(abs(cost[:, :, i] - cost[:, :, j])[active], initial=np.inf),
                )
            order_idx = np.argsort(-cost, axis=-1, kind="stable")
            expected = np.take_along_axis(peers, order_idx, axis=-1)
            np.testing.assert_array_equal(expected[eligible], labels[eligible, arm, t])
        if margin <= 4 * tolerance:
            raise ArithmeticError("unresolved ordering")
        order &= valid & (labels[:, 0:1, t] == labels[:, :, t]).all((1, 2, 3))
        same &= valid & (f[:, 0:1, t] == f[:, :, t]).all((1, 2))
        if np.any(order & ~same):
            raise ValueError("different gain despite common appointment and sign")
        reports.append(
            dict(
                write=t + 1,
                eligible=int(eligible.sum()),
                agreed_through=[k for k, b in zip(keys, order, strict=True) if b],
                same_gains=int(same.sum()),
                common_gains_changed_order=int((same & ~order).sum()),
                closing_error=error,
                minimum_gap=float(margin),
            )
        )
    return reports
