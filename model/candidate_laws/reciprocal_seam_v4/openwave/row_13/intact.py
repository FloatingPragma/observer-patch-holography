"""Vacancy support and coherent first-split comparisons on the signed ten."""

from copy import deepcopy
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigvalsh

from . import escape as e
from ..row_14 import class_charge, fragment_shape
from ...research.repair_geometry import colour
from ...runner import check

STOPS = (8, 12, 16, 20, 24, 48, 52, 56, 60, 64, 68, 72, 76)


def reach(layers):
    # A vacancy is internal if at least four occupied sites lie on each side.
    # This also covers earlier separations with either or both U in the gap.
    paths = {(0, 11, 0)}
    schedule = []
    for t in range(1, 25):
        for k in layers[(t - 1) % 4]:

            def flip(x):
                return x + (x == k) - (x == k + 1)

            paths |= {(*sorted([flip(a), flip(b)]), mark) for a, b, mark in paths}
        history = set()
        for a, b, mark in paths:
            if 4 <= a <= 6 or 5 <= b <= 7:
                mark |= 1
            if 4 <= a and b <= 7:
                mark |= 2
                if b == a + 1:
                    mark |= 4
            history.add((a, b, mark))
        paths = history
        if t >= 8:
            schedule.append(
                dict(
                    count=t,
                    possible=sorted(
                        set(
                            m
                            for a, b, m in paths
                            if a not in range(2, 10) and b not in range(2, 10)
                        )
                    ),
                )
            )
    return schedule


def signal():
    # Inside the singlet the six sharp doublets have the same row.
    labels, b = colour.products()
    z = b @ colour.reduced()[0] / 12
    pairs = np.array([w[::2] == w[1::2] for w in labels])
    np.testing.assert_allclose(
        z[pairs], np.tile(z[pairs][0], (6, 1)), atol=2e-14, rtol=0
    )
    return np.sqrt(18) * z[pairs][0]


def gram(x):
    y = x.reshape(-1, x.shape[-1])
    return y.conj().T @ y


def ends(x, h=None):
    return eigvalsh(x, h)[[0, -1]].tolist()


def read(mounted=False):
    chart = e.m.route(12, mounted)
    manifest = e.m.source(mounted)[0]["manifest_sha256"]
    raw = Path(class_charge.__file__).with_suffix(".json").read_bytes()
    receipt = json.loads(raw)
    assert manifest == receipt["manifest"] and all(
        receipt[k] == v for k, v in chart.items()
    )
    data, spaces, ids = e.m.sector(12)
    w, _, _, cuts = data
    start, cost, _, _ = e.setup(data, spaces, ids)
    v = np.concatenate([start, start], axis=2)
    swaps, d = e.projection()
    turns = [(np.eye(5) + s - 1j * (np.eye(5) - s)) / 2 for s in swaps]
    gates = [e.m.gate(k, data, turns) for k in range(11)]
    phase = np.exp(-1j * cost / 108)[:, None, None]
    vacancy = np.nonzero(w == 0)[1].reshape(-1, 2)
    a, b = vacancy.T
    split = (b == a + 1) & (a >= 4) & (a <= 6) & (cuts[np.arange(len(a)), a] == 0)
    assert split.sum() == 880
    floor = (cost == 12) & (cuts[:, 5] == 0) & (w[:, 5] == 1) & (w[:, 6] == 1)
    assert floor.sum() == 24
    sites = np.nonzero(w == 1)[1].reshape(-1, 6)
    close = (sites[:, 5] - sites[:, 0] <= 8) & (sites[:, 3] - sites[:, 2] == 1)
    charge = (cuts[:, 8] - cuts[:, 2]) / 3
    s = signal()
    results = {}
    earlier = np.zeros((6, 6), complex)
    for t in range(1, max(STOPS) + 1):
        v *= phase
        for k in chart["layers"][(t - 1) % 4]:
            gates[k](v)
        x, y = v[:, :, :6], v[:, :, 6:]
        earlier += gram(y[split])
        y[split] = 0
        if t not in STOPS:
            continue
        np.testing.assert_allclose(gram(y) + earlier, np.eye(6), atol=4e-12, rtol=0)
        # Phase of the common colour row is immaterial.
        f, g = s @ x[floor], s @ y[floor]
        clean = gram(f)
        per_arm = gram(g)
        full = v[close]
        h = gram(full) - gram(d @ full)
        joint = h[:6, :6]
        quiet = h[6:, 6:]
        diff = joint + quiet - h[:6, 6:] - h[6:, :6]
        z = gram(y)
        charge_form = np.einsum("njk,n,njl->kl", v.conj(), charge, v, optimize=True)
        if str(t) in receipt["series"]:
            bank = receipt["series"][str(t)]["banks"]["fixed"]
            assert (
                max(abs(np.subtract(fragment_shape.measure(charge_form[:6, :6]), bank)))
                <= 1
            )
        score = charge_form[6:, 6:] - 0.15 * z
        # A calibrated terminal null test removes the coherent sum over all
        # first-split times. Each of these columns retains the later release.
        u = np.column_stack([f, f - g])
        if t >= 48:
            residual = f - (f - g) @ np.linalg.pinv(f - g) @ f
            downstream = ends(gram(residual))
        else:
            downstream = None
        summary = dict(
            survival=ends(z),
            floor=ends(clean),
            quiet_floor=ends(per_arm),
            compact=ends(joint),
            quiet_compact=ends(quiet),
            compact_ratio=ends(diff, joint),
            score_N=ends(score[:3, :3]),
            score_P=ends(score[3:, 3:]),
            filter=downstream,
        )
        banks = dict(
            survival=e.tomography(y.reshape(-1, 6)),
            quiet_compact=e.tomography(
                (
                    full[:, :, 6:] - d[None, :, None] * (d @ full[:, :, 6:])[:, None, :]
                ).reshape(-1, 6)
            ),
            fixed=fragment_shape.measure(score),
            floor=e.tomography(f),
        )
        if t >= 48:
            banks["multiple"] = e.matrices(
                np.rint(u.real * 10**11) + 1j * np.rint(u.imag * 10**11)
            )
        results[str(t)] = dict(bounds=summary, banks=banks)
    return dict(
        manifest=manifest,
        **chart,
        class_charge_sha256=sha256(raw).hexdigest(),
        support=reach(chart["layers"]),
        series=results,
    )


def check_replay(actual, expected):
    """Compare rounded model probabilities separately from integer observations."""
    # These three banks encode ideal probabilities to the nearest trillionth.
    # At a half unit two reductions can round to adjacent integers. Keep the
    # archived integer certificate and all other fields under their usual checks.
    a, b = deepcopy(actual), deepcopy(expected)
    for stop in STOPS:
        for name in ("quiet_compact", "survival", "floor"):
            x, y = [r["series"][str(stop)]["banks"].pop(name) for r in (a, b)]
            if not all(type(z) is list and len(z) == 36 for z in (x, y)):
                raise ValueError(f"Incomplete {name} at {stop}")
            for j, (u, w) in enumerate(zip(x, y, strict=True)):
                if not (
                    type(u) is type(w) is int
                    and 0 <= u <= 10**12
                    and 0 <= w <= 10**12
                    and abs(u - w) <= 1
                ):
                    raise ValueError(f"Changed {name}[{j}] at {stop}")
    check(a, b)


if __name__ == "__main__":
    e.cli(read, __file__, verify=check_replay)
