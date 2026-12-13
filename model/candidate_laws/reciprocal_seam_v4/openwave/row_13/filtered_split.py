"""Same low preparation, followed by three or four coherent sweep filters."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import protected_split as p

ANGLE = 1.82
PASSES = 3
# Bounds in millionths, with the same directions as protected_split.
LIMITS = dict(
    static=81000,
    visited=86000,
    all_even=797000,
    adjacent_even=82000,
    return_after_even=301000,
    return_after_adjacent_even=5200,
    determinants=2300,
    nine_seats_even=7000,
)


FOURTH = dict(
    LIMITS,
    static=80750,
    visited=85700,
    all_even=800000,
    adjacent_even=82700,
    return_after_even=305000,
    nine_seats_even=7300,
)


def filtered(data, frame):
    """Unnormalised columns after retaining the common yes flag three times."""
    step = p.advance(data)
    v = frame.copy()
    for _ in range(PASSES):
        w = v.copy()
        for j in range(4):
            step(w, j)
        v = (v + np.exp(1j * ANGLE) * w) / 2
    return v


def polar(v):
    weights, basis = np.linalg.eigh(v.conj().T @ v)
    assert weights[0] > 0
    out = v @ ((basis / np.sqrt(weights)) @ basis.conj().T)
    np.testing.assert_allclose(out.conj().T @ out, np.eye(6), atol=1e-13, rtol=0)
    return out


def filter_frame(data, frame):
    return polar(filtered(data, frame))


def fourth_bank(data, frame):
    """One additional unnormalised pass on the three-filter frame."""
    step = p.advance(data)
    v = frame.copy()
    for j in range(4):
        step(v, j)
    return (frame + np.exp(1j * ANGLE) * v) / 2


def fourth_frame(data, frame):
    return polar(fourth_bank(data, frame))


def read(mounted=False):
    chart = p.e.m.route(12, mounted)
    raw = Path(p.__file__).with_suffix(".json").read_bytes()
    previous = json.loads(raw)
    assert all(previous[k] == value for k, value in chart.items())
    assert previous["manifest"] == p.e.m.source(mounted)[0]["manifest_sha256"]
    data, launch = p.layout()
    prices = tuple(p.costs(data))
    old = p.prepare(data, launch, prices)[0]
    bank = filtered(data, old)
    second = fourth_bank(data, polar(bank))
    return dict(
        manifest=previous["manifest"],
        protected_sha256=sha256(raw).hexdigest(),
        angle=ANGLE,
        passes=PASSES,
        unit=p.UNIT,
        **trial(data, launch, prices, bank, LIMITS, 930000),
        fourth=trial(data, launch, prices, second, FOURTH, 980000),
    )


def trial(data, launch, prices, bank, limits, bound):
    frame = polar(bank)
    step = p.advance(data)
    swaps, det = p.e.projection()
    t = np.eye(5)
    for j in (0, 2, 4):
        t = t @ (np.eye(5) + swaps[j]) / 2
    v = frame.copy()
    sites = np.where(data[0] == 1)[1].reshape(-1, 6)
    adjacent = (sites[:, 1::2] - sites[:, ::2] == 1).all(axis=1)
    near = sites[:, -1] - sites[:, 0] <= 8
    h = sum(prices)

    def gram(x):
        return x.conj().T @ x

    yes = np.rint(p.measure(gram(bank)[None])[0] * p.UNIT).astype(np.int64)
    p.verify(yes, False, bound)
    worst = {}
    nearby = frame.reshape(-1, 5, 6)[adjacent].reshape(-1, 6)
    for n in range(81):
        assert np.linalg.norm(gram(v) - np.eye(6)) < 1e-11
        a = v.reshape(-1, 5, 6)
        tag = t @ a
        hit = frame.conj().T @ tag.reshape(-1, 6)
        close = tag[adjacent].reshape(-1, 6)
        effects = {
            "static": v.conj().T @ (h @ v) / 32,
            "all_even": gram(tag.reshape(-1, 6)),
            "adjacent_even": gram(close),
            "return_after_even": gram(hit),
            "return_after_adjacent_even": gram(nearby.conj().T @ close),
            "determinants": gram(det @ a),
            "nine_seats_even": gram(tag[near].reshape(-1, 6)),
        }
        if n % 4 == 0:
            visited = 0
        if n < 80:
            visited = visited + v.conj().T @ (prices[n % 4] @ v)
            if n % 4 == 3:
                effects["visited"] = visited / 32
        for key, op in effects.items():
            upper = p.LIMITS[key][0]
            rates = np.rint(p.measure(op[None])[0] * p.UNIT).astype(np.int64)
            p.verify(rates, upper, limits[key])
            value = float(np.linalg.eigvalsh(op)[-1 if upper else 0])
            if (
                key not in worst
                or (value - worst[key]["rate"]) * (1 if upper else -1) > 0
            ):
                worst[key] = dict(
                    rate=value,
                    count=n - 3 if key == "visited" else n,
                    probes=rates.tolist(),
                )
        if n < 80:
            step(v, n)
    return dict(
        pass_probes=yes.tolist(),
        pass_range=np.linalg.eigvalsh(gram(bank))[[0, -1]].tolist(),
        original_overlap=float(np.linalg.norm(frame.conj().T @ launch, ord=2) ** 2 / 6),
        worst=worst,
    )


if __name__ == "__main__":
    p.e.cli(read, __file__)
