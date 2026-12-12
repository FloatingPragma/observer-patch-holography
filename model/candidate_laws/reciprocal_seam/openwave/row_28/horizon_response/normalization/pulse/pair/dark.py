"""Optimal recovery on a single launch with no balanced return on a blank."""

from hashlib import sha256
import json
from math import log, sqrt

import numpy as np

from . import read as r


def blocks(p, restore):
    """Restrict the accessible mode to the exact span of both preparations."""
    blank = np.array([1.0, 0])
    residual = np.array([0.0, 1.0])
    live = np.array([sqrt(1 - p), sqrt(p)])
    keep = np.outer(live if restore else residual, residual)
    reject = np.outer(blank, blank)
    np.testing.assert_allclose(keep.T @ keep + reject.T @ reject, np.eye(2), atol=1e-14)
    assert np.linalg.norm(keep @ blank) == 0
    q = np.stack([live, keep @ live]) / sqrt(2)
    middle = q @ q.T
    np.testing.assert_allclose(np.diag(middle), [0.5, p / 2], atol=1e-14)
    assert abs(np.linalg.det(middle) - (0 if restore else p * (1 - p) / 4)) < 1e-14
    # Same meter, with the tested order reversed.
    end = np.stack([keep @ q[0], q[1]])
    np.testing.assert_allclose(end @ end.T, p * np.ones((2, 2)) / 2, rtol=0, atol=1e-14)
    return middle, end @ end.T


def read():
    src = r.first.HERE / "record.json"
    trial = json.loads(src.read_bytes())
    assert trial == r.first.record()
    rows = []
    for station in trial["receivers"]:
        lower, upper = station["ideal_click_interval"]
        for p in (lower, upper):
            for restore in (False, True):
                blocks(p, restore)
        rows.append(
            dict(
                owner=station["owner"],
                edge=station["seam"],
                first=station["first_possible_dark"],
                balanced_return=[lower, upper],
                sign=[r.f((1 - p) / (1 + p)) for p in (upper, lower)],
                log_interval=[r.f(-log(p)) for p in (upper, lower)],
            )
        )
    a, b = [v["log_interval"] for v in rows]
    return dict(
        release=trial["release"],
        manifest=trial["manifest_sha256"],
        receipt_sha256=sha256(src.read_bytes()).hexdigest(),
        receivers=rows,
        far_over_near=[r.f(b[0] / a[1]), r.f(b[1] / a[0])],
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
