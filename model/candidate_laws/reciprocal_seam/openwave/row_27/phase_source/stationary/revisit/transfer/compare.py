"""Compare exterior propagation without fitting either exchange or its time."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def fit(x, y, error):
    """Allow an independent gain and one step of causal delay at port 155."""
    A = np.column_stack((x, np.r_[0.0, x[:-1]]))
    # Choose two samples using the reference alone. Hold every other one.
    det = np.abs(np.outer(A[:, 0], A[:, 1]) - np.outer(A[:, 1], A[:, 0]))
    i, j = np.unravel_index(det.argmax(), det.shape)
    assert i != j
    K = np.linalg.inv(A[[i, j]])
    gain = np.linalg.norm(K, ord=np.inf)
    a, b = K @ y[[i, j]]
    residual = max(abs(A @ [a, b] - y))
    # Each row in A has error <=2*error in its l1 norm, the target <=error.
    # If coefficients exist, bound their difference from the recorded solve.
    assert 2 * error * gain < 1
    radius = error * gain * (1 + 2 * max(abs(a), abs(b))) / (1 - 2 * error * gain)
    return dict(
        samples=[int(i), int(j)],
        a=float(a),
        b=float(b),
        radius=float(radius),
        held_max=float(residual),
    )


def compare():
    raw = (HERE.parent / "readings.json").read_bytes()
    d = json.loads(raw)
    assert (
        d["run"]["manifest_sha256"]
        == "dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a"
    )
    assert d["receiver"] == [5, 155]
    g = np.array(d["pilot"])
    scale = d["scale"]
    cases = {}
    for key, block in d["records"]["(8, 16)"].items():
        fields = np.array(block["bins"])
        for name, row in zip(d["order"][1:], fields[1:]):
            delta = (row - fields[0]) / scale
            n = delta.shape[1]
            x, y = [np.convolve(delta[i], g[1 - i])[:n] for i in range(2)]
            # Ten significant digits for pilots (<1) and one bin on differences.
            dg = 5e-11
            error = max(
                np.sum(abs(g[1 - i])) / scale + dg * (np.sum(abs(delta[i])) + n / scale)
                for i in range(2)
            )
            assert np.max(abs(x - y)) < 2 * error
            same = fit(x, y, error)
            control = fit(x, 0.75 * y + 0.25 * np.r_[0.0, y[:-1]], error)
            # An additional source current (delayed and inverted) cancels
            # in the same comparison for arbitrary signs of the two gates.
            extra = np.zeros(n)
            extra[[1, 19, 21]] = [2, -1, 0.5]
            shifted = [delta[i] + np.convolve(g[i], extra)[:n] for i in range(2)]
            blank = (
                np.convolve(shifted[0], g[1])[:n] - np.convolve(shifted[1], g[0])[:n]
            )
            assert max(abs(blank)) < 2 * error
            for result, b in [(same, 0), (control, 0.25)]:
                assert (
                    max(abs(result["a"] + b - 1), abs(result["b"] - b))
                    < result["radius"]
                )
            cases[key + "_" + name] = dict(
                first=[int(np.flatnonzero(abs(r) > 1.1 / scale)[0]) for r in delta],
                peak=float(max(abs(x))),
                error=float(error),
                disagreement=float(max(abs(x - y))),
                unaltered=same,
                delayed=control,
            )
    return dict(sha256=sha256(raw).hexdigest(), cases=cases)


if __name__ == "__main__":
    print(json.dumps(compare(), indent=2))
