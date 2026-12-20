"""Surface versus auxiliary path on the same held preparation, after settlement."""

import json
import numpy as np
from ...unison_loom import balance
from ...unison_reply import packet
from ..echo import clock
from . import remote, remote_score as detector

M = np.array([[6, -2, 0], [-1, 4, -1], [0, -2, 6]])
B = np.zeros((12, 3), dtype=int)
B[[0, 1], 0] = 1
B[[8, 9, 10, 11], 1] = [1, -1, -1, 1]
B[[2, 3], 2] = -1
OUT = np.array([[0, 1, -1], [0, -1, 1], [0, 0, 0]])
ROOT = np.diag(np.sqrt(np.diag(B.T @ B)))
VALUES, BASIS = np.linalg.eigh(ROOT @ M @ np.linalg.inv(ROOT))


def check_mesh(info):
    c = balance.loops(info, balance.design(info)[0])
    np.testing.assert_array_equal(c.T @ c @ B, B @ M)
    np.testing.assert_array_equal(c[0], B[:, 0])
    np.testing.assert_array_equal(info["faces"][14], [3, 8, 9])
    np.testing.assert_array_equal(
        c[detector.EDGES] @ B * np.array(detector.OUT)[:, None], OUT
    )
    np.testing.assert_array_equal(B.T @ B @ M, M.T @ B.T @ B)


def path(law="exact"):
    """Means on the three local probes for one positive unit impulse."""
    if law not in ("exact", "linear", "two"):
        raise ValueError(law)
    low = BASIS[:, :2]
    project = np.linalg.solve(ROOT, low @ low.T @ ROOT) if law == "two" else np.eye(3)
    prev = np.zeros(3)
    x = project[:, 0] / 3
    e = np.zeros(3)
    forecast = []
    for _ in range(2, remote.WAIT + 1):
        v = np.array([-x[2], x[1], -x[1]])
        g = 0.48 * (np.sin(x / 3) + np.sin(x / 2))
        if law != "exact":
            g = 0.4 * x
        e -= OUT @ g
        forecast.append(np.r_[3 * np.sin(v / 3), -2 * np.sin(v / 2), e, e])
        prev, x = x, 2 * x - prev - M @ g / 3
    return np.array(forecast)


def report():
    moments = [int(np.linalg.matrix_power(M, j)[2, 0]) for j in range(5)]
    hankel = np.array([moments[j : j + 3] for j in range(3)])
    freq2 = (2 * np.arcsin(np.sqrt(VALUES / 30))) ** 2
    speed2 = (freq2[1] - freq2[0]) / 4
    mass2 = freq2[0] - 2 * speed2
    target = path()
    rivals = {k: path(k) for k in ("linear", "two")}
    signs = np.random.default_rng([remote.SEED, 2]).choice([-1, 1], remote.N)
    meta = json.loads(remote.BOOK.read_bytes())["cases"]
    observations = []
    err = coupled = 0.0
    for (name, n, _, s), (key, (info, tape, h)) in zip(
        remote.cases(), remote.load(), strict=True
    ):
        if (
            name != key
            or clock.commitment(info, tape, h)
            != meta[key]["seals"][14]["active_sha256"]
        ):
            raise ValueError("wrong delivery")
        check_mesh(info)
        if n == 0 and s == -1:
            err = np.max(abs(target - detector.template(info)))
        x = detector.local(tape, info["faces"][14])
        if s == -1:
            arms = {}
        arms[s] = x
        if s == signs[n]:
            observations.append(s * x)
        if s == 1:
            for polarity in (1, -1):
                coupled = max(
                    coupled,
                    float(np.max(abs(arms[polarity] - arms[0] - polarity * target))),
                )
    readings = np.array(observations)

    def trial(mu):
        return dict(
            correct=int(np.sum(np.sum(readings * mu, axis=(1, 2)) > 0)),
            max_mean_error=float(np.max(abs(target - mu))),
            expected_log_ratio=float(remote.N * np.sum((target - mu) ** 2) / 6),
            observed_log_ratio=float(
                np.sum((readings - mu) ** 2 - (readings - target) ** 2) / 6
            ),
        )

    return dict(
        receipt=packet.digest(remote.BOOK),
        matrix=M.tolist(),
        moments=moments,
        determinant=round(np.linalg.det(hankel)),
        spectrum=VALUES.tolist(),
        frequency_squared=freq2.tolist(),
        speed_squared=speed2,
        mass_squared=mass2,
        third_round=mass2 + 12 * speed2,
        surface_error=float(err),
        paired_error=coupled,
        n=len(readings),
        exact=trial(target),
        controls={k: trial(v) for k, v in rivals.items()},
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
