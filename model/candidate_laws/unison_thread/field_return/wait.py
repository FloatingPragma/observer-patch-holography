"""Read the wider aperture once per independent delivered component."""

import json
import numpy as np
from . import packet, read, run


def at_origin(chart, data):
    c, e = packet.aperture(chart)
    return np.column_stack((data[0][:, c].reshape(run.LAST, -1), data[1][:, e]))


def observed(tape):
    return np.column_stack(
        (
            tape["local_rate"].reshape(run.LAST, -1),
            (tape["local_lo"] + tape["local_hi"]) / 2,
        )
    )


def compare(pred, y, a, b):
    m, n = pred[a, read.F :], pred[b, read.F :]
    size = np.linalg.norm(m - n, axis=1)
    hits = np.flatnonzero(size > 1e-11)
    if not len(hits):
        raise ValueError("unresolved conditional alternatives")
    scores = [read.statistic(y[k, read.F :], m, n) for k in (a, b)]
    return dict(
        first_possible_numerical=int(hits[0] + read.F + 1),
        first_separation=read.dimension((m - n)[hits[0]]) / 2,
        expected=read.dimension(m - n) / 2,
        scores=scores,
        correct_beyond_five=scores[0] > 5 and scores[1] < -5,
    )


def panel(pred, y):
    result = read.separate(pred[:2, read.F :], y[:4, read.F :])
    return dict(
        outlet=result,
        wait_at_134=compare(pred, y, 0, 4),
        wait_at_61=compare(pred, y, 1, 5),
        absolute={
            key: read.residual(x[read.F :], p[read.F :])
            for key, x, p in zip(run.FRESH, y, pred, strict=True)
        },
    )


def report():
    samples = [packet.receive(k) for k in run.FRESH]
    roots = [read.source(info, tape) for info, tape, _ in samples]
    chart = roots[0][0]
    for index in (1, 3, 4, 5):
        a, b = roots[index], roots[2 if index == 3 else 0]
        if a[0] != b[0]:
            raise ValueError("different layout")
        for x, y in zip(a[1:], b[1:], strict=True):
            np.testing.assert_array_equal(x, y)
    # Only the supplied preparation, prefix gains, first contrasts and
    # two alternative responses ever enter each candidate prediction.
    pred = []
    error = []
    for i, e, w in [
        (0, 222, 0),
        (0, 224, 0),
        (2, 224, 0),
        (2, 224, 0),
        (0, 222, 1),
        (0, 224, 1),
    ]:
        m = at_origin(chart, read.predict(*roots[i], e, wait=w))
        check = at_origin(chart, read.predict(*roots[i], e, wait=w, direct=True))
        error.append(float(np.max(abs(m - check))))
        pred.append(m)
    pred = np.stack(pred)
    y = np.stack([observed(tape) for _, tape, _ in samples])
    c, e = packet.aperture(chart)
    c0, e0 = packet.aperture(chart, [read.SENDER])
    sender = np.r_[np.repeat(np.isin(c, c0), 4), np.isin(e, e0)]
    full = panel(pred, y)
    answered = (
        full["outlet"]["correct_beyond_five"] and abs(full["outlet"]["control"]) < 5
    )
    wait = all(full[k]["correct_beyond_five"] for k in ("wait_at_134", "wait_at_61"))
    return dict(
        full=run.digest(packet.FRESH / "manifest.json"),
        packet=run.digest(packet.FRESH / "hashes.json"),
        corners=c.tolist(),
        edges=e.tolist(),
        maximum_reader_difference=max(error),
        aperture=full,
        outlet_supported=bool(answered and max(error) < 1e-6),
        dwell_supported=bool(wait and max(error) < 1e-6),
        sender_only=panel(pred[:, :, sender], y[:, :, sender]),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
