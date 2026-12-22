"""Paired loop responses measured on the deliveries to home 0."""

import json
from math import sqrt

import numpy as np

from . import settle as s


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def delivered(view, replay):
    pairs = {}
    counts = {}
    for setting, packet, row in s.load(view, replay):
        level, arm, power, side = setting
        head = json.loads(packet["header"].item())
        n = 20 * 4**level
        require(
            head["level"] == level and "seed" not in head and head["passes"] == 8,
            "prefix",
        )
        require(row["writes"] > 8 and row["strict"] == 1, "settlement")
        a, b = row["seals"]
        require(
            a["receiver"] == 0
            and b["receiver"] == n - 1
            and a["active_sha256"] == b["active_sha256"],
            "agreement",
        )
        for seal in (a, b):
            require(
                seal["first"] == 0
                and seal["last_repair"]
                == row["writes"]
                < seal["last_receipt"]
                == seal["seal"] - 1,
                "seal",
            )
        mesh = s.reader.field.layout(head)
        expected = np.ones(n, int)
        expected[0], expected[1] = 2, 0
        w = s.reader.sphere._codes(head).reshape(n, 8, 3).transpose(1, 0, 2)
        lab = packet["lab"]
        require(
            np.array_equal(head["initial_loads"], expected)
            and not np.any(packet["hands"]),
            "preparation",
        )
        require(np.all(np.sort(lab) == np.sort(head["neighbors"])), "appointments")
        require(
            np.all(w == 30 * expected[None, :, None] + 10 * expected[lab]),
            "gain or input changed",
        )
        rates = packet["rates"]
        require(
            rates.shape == (8, mesh.corners, 4) and np.isfinite(rates).all(),
            "loop meter",
        )
        counts.setdefault(level, []).append(row["writes"])
        pairs[setting] = (head, packet)
    return pairs, counts


def oscillator(s):
    r = [1.0, 1.0 - s]
    while len(r) < 8:
        r.append((2 - s) * r[-1] - r[-2])
    return np.array(r)


def variance(r):
    return float(r[2] - r[1] ** 2 - r[1] + 1.0)


def summary(r, target):
    one = oscillator(1 - r[1])
    return dict(
        response=r.tolist(),
        D=variance(r),
        surface_error=float(np.max(abs(r - target))),
        forecast_error_4_to_8=float(np.max(abs(r[3:] - target[3:]))),
        one_frequency_error_3_to_8=float(np.max(abs(r[2:] - one[2:]))),
    )


def analyze(pairs, level, arm):
    head = pairs[(level, arm, 5, -1)][0]
    mesh = s.reader.field.layout(head)
    c = s.circuits(mesh)[1]
    root, v, p, lambdas = s.mode(c, arm)
    detector = v * root
    noise = sqrt(78 / 25) * np.linalg.norm(detector)
    target = np.mean([oscillator(value / 9) for value in lambdas], axis=0)
    expected = float(np.var(np.array(lambdas) / 9))
    rows = []
    for power in s.POWERS:
        left, right = (pairs[(level, arm, power, side)][1] for side in (-1, 1))
        eps = 2.0 ** (-power)
        x, y = [(q["lo"] - q["hi"]) / sqrt(12) for q in (left, right)]
        np.testing.assert_allclose((y - x) / (2 * eps), p, atol=1e-9, rtol=0)
        np.testing.assert_allclose((x + y) / (4 * eps), np.sign(x), atol=1e-9, rtol=0)
        np.testing.assert_allclose(
            left["lo"] + left["hi"], right["lo"] + right["hi"], atol=1e-12, rtol=0
        )
        # The only readings here are imaginary parts of the loop reports.
        delta = right["rates"] - left["rates"]
        first = delta[:, :, 1] @ detector
        second = delta[:, :, 3] @ detector
        observed = (2 * first - 3 * second) / 5
        scale = float(observed[0])
        require(scale > 0, "first response")
        estimate = summary(observed / scale, target)
        rows.append(
            dict(
                power=power,
                initial=scale,
                expected_initial=float(2 * eps * (detector @ (c @ p))),
                independent_sigma=float(noise),
                initial_over_sigma=float(scale / noise),
                triplet=(first / scale).tolist(),
                doublet=(second / scale).tolist(),
                sum_error=float(np.max(abs(first + second)) / scale),
                **estimate,
            )
        )
    mid, weak = [np.array(row["response"]) for row in rows[-2:]]
    extrap = summary((64 * weak - mid) / 63, target)
    passed = (
        abs(rows[-1]["D"] - expected) < 0.001
        and abs(extrap["D"] - expected) < 1e-6
        and extrap["surface_error"] < 1.0e-6
    )
    if arm == "mixed":
        passed = passed and rows[-1]["D"] > 0.01 and extrap["D"] > 0.01
    return dict(
        eigenvalues=lambdas,
        predicted_response=target.tolist(),
        predicted_D=expected,
        drives=rows,
        extrapolated=extrap,
        passed=passed,
    )


def report(view=s.VIEW, replay=False):
    pairs, counts = delivered(view, replay)
    return {
        str(level): dict(
            writes=counts[level],
            arms={arm: analyze(pairs, level, arm) for arm in s.ARMS},
        )
        for level in s.SEEDS
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
