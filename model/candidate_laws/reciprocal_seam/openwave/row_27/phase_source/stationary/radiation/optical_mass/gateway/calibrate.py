"""Local colour-tomography receipts on the measured standing ensemble."""

import argparse
import json
from pathlib import Path
import numpy as np
from science.gateway_clock import forecast as blind
from . import read as r

HERE = Path(__file__).parent


def records():
    size = 568
    i, j = np.mgrid[-size // 2 : size // 2, -size // 2 : size // 2]
    include = (abs(j) <= 64) & (abs(2 * i + j - 64) < 128)
    v = r.t.variance(size)[include]
    # Condition on a single local hit. The target ensemble includes
    # all the idle and other-gateway outcomes as well.
    z = np.concatenate([r.gate.observe(a, r.V)[0] for a in np.array_split(v, 64)])
    blank = r.gate.observe(0, r.V)[0]
    return dict(
        hand=r.H,
        charge=4,
        blank=[(1 + blank.real) / 2, (1 + blank.imag) / 2],
        clocks=[
            [int(x), int(y), float((1 + a.real) / 2), float((1 + a.imag) / 2)]
            for x, y, a in zip(i[include], j[include], z, strict=True)
        ],
    )


def check(data):
    observed = json.loads((HERE / "readings.json").read_text())
    x = blind.forecast(data)
    err = abs(
        np.array(x["release"]) - np.array([a["release"] for a in observed["marker"]])
    )
    dt, da = [], []
    for a, b in zip(x["optical"], observed["optical"], strict=True):
        assert a["radius"] == b["radius"]
        for u, v in zip(a["timing"], b["timing"], strict=True):
            assert u["width"] == v["width"]
            dt.append(abs(u["endpoint"] - v["endpoint"]))
            da.append(abs(u["bearing"] - v["bearing"]))
    assert err.max() < 5e-15 and max(dt) < 1e-9 and max(da) < 1e-11
    print(
        "Maximum absolute release, endpoint and bearing errors:",
        err.max(),
        max(dt),
        max(da),
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions required")
    path = HERE / "clocks.json"
    measured = records()
    if args.verify:
        saved = json.loads(path.read_text())
        for k in measured:
            np.testing.assert_allclose(saved[k], measured[k], rtol=0, atol=1e-14)
        check(saved)
    else:
        check(measured)
        lines = [json.dumps(row, allow_nan=False) for row in measured.pop("clocks")]
        path.write_text(
            json.dumps(measured)[:-1] + ', "clocks": [\n' + ",\n".join(lines) + "\n]}\n"
        )
