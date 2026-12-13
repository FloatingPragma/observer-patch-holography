"""A supplied coherent readout joining the two signs of one circulation."""

from math import pi
import json
from pathlib import Path

import numpy as np

from . import induced
from ...runner import check


def branch(left_sign, r, n, g, chi, kind):
    delta = np.array([left_sign, 0, r])
    circulation = induced.threshold.BALANCE + delta
    s, _, at = induced.threshold.setup(circulation)
    # Exclude each loop's first edge. The active generator already pays for it.
    paid = sum(
        (len(p) - 2) * a * a
        for p, a in zip(induced.response.LOOPS, circulation, strict=True)
    )
    rates, w = induced.predict(delta, g, chi)
    extra = 0.0
    if kind == "park":
        v = s.launch() * np.exp(-2j * n * s.electric[0])
    else:
        v0 = w[:, 0]
        v0 = v0 * np.exp(-1j * np.angle(v0[0]))
        v = s.evolve(2 * n, v0[at])
        if kind == "offset":
            extra = rates.mean() - rates[0] - 3 * pi / 8
    return v[np.argsort(at)] * np.exp(-1j * n * (2 * chi * paid + extra))


def output(z):
    return [float(z.real), float(z.imag)]


def pair(r, n, g, chi, kind, drift=None):
    left = branch(-1, r, n, g, chi, kind)
    right = branch(1, r, n, g, chi, kind)
    if drift is not None:
        right *= np.exp(-1j * drift[r] * n)
    p = [float(np.linalg.norm(left + phase * right) ** 2 / 4) for phase in (1, -1j)]
    z = 2 * complex(*p) - (1 + 1j)
    assert abs(z) > 0.9
    return p, z


def meter(n, g, chi, kind, drift=None):
    rows = []
    for r in [1, -1]:
        data = [pair(r, count, g, chi, kind, drift) for count in [0, n]]
        rows.append((data[0][0] + data[1][0], data[1][1] / data[0][1]))
    z = rows[0][1] / rows[1][1]
    assert abs(abs(z) - 1) < 1e-12
    return dict(
        positive=rows[0][0],
        negative=rows[1][0],
        cross=output(z),
        rate=float(-np.angle(z) / n),
    )


def read():
    result = json.loads(Path(induced.__file__).with_suffix(".json").read_bytes())
    expected = result["outer_mixed"]
    g, chi, _ = induced.calibration()
    a = result["cases"]["outer"]
    b = result["cases"]["middle"]
    drift = {
        1: b["negative"]["centered_shift"] - a["positive"]["centered_shift"],
        -1: a["negative"]["centered_shift"] - b["positive"]["centered_shift"],
    }
    out = {}
    for n in [1, 16]:
        data = {k: meter(n, g, chi, k) for k in ["registered", "offset", "park"]}
        assert abs(data["registered"]["rate"] - expected) < 1e-11
        assert abs(data["offset"]["rate"]) < 1e-11
        assert abs(data["park"]["rate"]) < 1e-11
        # A correlated extra analyser phase equal to the missing mixed signal
        # spoofs the cross comparison. The parked control sees the same phase.
        data["spoof"] = meter(n, g, chi, "offset", drift)
        data["park_spoof"] = meter(n, g, chi, "park", drift)
        assert abs(data["spoof"]["rate"] - expected) < 1e-11
        assert abs(data["park_spoof"]["rate"] - expected) < 1e-11
        for key in ["positive", "negative"]:
            np.testing.assert_allclose(
                data["registered"][key], data["spoof"][key], atol=1e-11, rtol=0
            )
        out[str(n)] = data
    return dict(
        manifest_sha256=result["chart"]["manifest_sha256"],
        expected=expected,
        meters=out,
    )


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    if not __debug__:
        parser.error("Enable assertions")
    path = Path(__file__).with_suffix(".json")
    obs = read()
    if parser.parse_args().write:
        path.write_text(json.dumps(obs, allow_nan=False, indent=2) + "\n")
    check(obs, json.loads(path.read_bytes()))
    print("Mixed phase and circuit controls verified")
