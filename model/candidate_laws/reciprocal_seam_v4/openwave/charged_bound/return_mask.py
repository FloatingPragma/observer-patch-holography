"""Compare exact charge returns after two local phase settings or binary reports."""

import argparse
import json
from pathlib import Path
import numpy as np

from . import bound as b

SOURCE = np.array([1023, 1024, 1027, 1028])
NEGATIVE = 1
BITS = np.array([[0, 0], [0, 1], [1, 0], [1, 1]])
STOPS = (14, 21, 28)
EPS = 1e-5


def settings(arm):
    """Amplitudes of a single signed endpoint, in the four flag sectors."""
    z = np.exp(2j * np.pi * np.arange(5) / 5)
    t = np.exp(2j * np.pi * np.arange(3) / 3)
    line = abs(z[:, None] ** BITS.sum(axis=1) @ arm) ** 2
    grid = (
        abs(t[:, None] ** BITS[:, 0] @ np.diag(arm) @ (t[None, :] ** BITS[:, 1, None]))
        ** 2
    )
    four = abs(np.array([1, 1j, -1, -1j])[:, None] ** BITS.sum(axis=1) @ arm) ** 2
    minus_real = (four[1] + four[3] - four[0] - four[2]) / 8
    f = np.vdot(z**2, line) / 5
    assert abs(minus_real + f.real) < 1e-14
    h = np.vdot(np.outer(t, t), grid) / 9
    q = abs(arm) ** 2
    assert abs(f - h) < 1e-14 and abs(f - np.conj(arm[0]) * arm[3]) < 1e-14
    assert abs(np.mean(grid) - sum(q)) < 1e-14
    limit = np.sqrt(q[1] * q[2])
    robust = abs(f) - EPS - np.sqrt((q[1] + EPS) * (q[2] + EPS))
    return dict(
        recorded_joint=q.tolist(),
        no_mask=float(line[0]),
        four=four.tolist(),
        minus_real=float(minus_real),
        real_gap_with_error=float(
            minus_real - EPS / 2 - np.sqrt((q[1] + EPS) * (q[2] + EPS))
        ),
        five=line.tolist(),
        nine=grid.tolist(),
        coefficient=[float(f.real), float(f.imag)],
        independent_limit=float(limit),
        gap=float(abs(f) - limit),
        gap_with_error=float(robust),
    )


def flight(layers, electric):
    lo, hi = int(SOURCE.min()), int(SOURCE.max())
    space = b.Space(*b.cone(lo, hi, layers * 4))
    plans = b.layers_for(space, layers)
    if not electric:
        free = b.turn(0)
        plans = [
            [(i, j, free.reshape(2, 2, *([1] * (u.ndim - 2)))) for i, j, u in plan]
            for plan in plans
        ]
    phase = np.exp((-1j / b.DEN) * space.cost * int(electric))
    flags = 2 * (space.x[0] < lo) + (space.x[-1] > hi)
    x = b.indices(SOURCE - space.lo)
    v = np.zeros((space.size, 4, 4), complex)
    v[x, NEGATIVE, 0] = 1
    reports = {}
    for stop in range(1, STOPS[-1] + 1):
        b.step(v, plans[(stop - 1) % 7], phase, 1)
        if stop == 7:
            assert b.cone(lo, hi, layers) == (1022, 1029)
            for k in (3, 2, 1):
                v[flags == k, :, k] = v[flags == k, :, 0]
            v[flags != 0, :, 0] = 0
            totals = (abs(v) ** 2).sum(axis=(0, 1))
        if stop in STOPS:
            np.testing.assert_allclose(
                (abs(v) ** 2).sum(axis=(0, 1)), totals, rtol=0, atol=1e-13
            )
            reports[str(stop)] = settings(v[x, NEGATIVE])
    assert abs(sum(totals) - 1) < 1e-13
    return dict(flags=totals.tolist(), reports=reports)


def run():
    data, _, layers, _ = b.setup()
    assert len(layers) == 7
    registered = flight(layers, True)
    control = flight(layers, False)
    blocked = flight([[x for x in layer if x != 1025] for layer in layers], True)
    for report in blocked["reports"].values():
        assert abs(report["gap"]) < 1e-14
        assert abs(complex(*report["coefficient"])) > 1e-6
    for n in ("21", "28"):
        assert control["reports"][n]["gap_with_error"] > 1e-5
        assert (
            abs(registered["reports"][n]["no_mask"] - control["reports"][n]["no_mask"])
            > 8 * EPS
        )
    assert registered["reports"]["28"]["real_gap_with_error"] > 3e-5
    assert control["reports"]["28"]["minus_real"] < -2e-5
    assert abs(registered["reports"]["14"]["gap"]) < 1e-14
    assert all(registered["reports"][n]["gap_with_error"] > 1e-5 for n in ("21", "28"))
    return dict(
        manifest_sha256=data["manifest_sha256"],
        guide_sha256=b.GUIDE_SHA,
        holders_1022_1029=data["source_offsets"][1022:1030],
        error=EPS,
        registered=registered,
        no_electric=control,
        blocked=blocked,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("checks required")
    result = run()
    path = Path(__file__).with_suffix(".json")
    if args.write:
        path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    b.check(result, json.loads(path.read_bytes()))
    print("Verified", path)
