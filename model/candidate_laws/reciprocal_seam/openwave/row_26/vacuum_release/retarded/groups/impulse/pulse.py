"""Integrated linear response to one uncorrected source impulse on the regular chart."""

import argparse
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.groups import (
    release as g,
)

HERE = Path(__file__).resolve().parent


def visibility(pairs, q, F, D, Y, single):
    """Parked visibilities and their impulse slopes for each lag, ring and corner."""
    # Slots in a kernel are [lag, source ring, edge, receiver ring, corner].
    lag = np.arange(len(D))[:, None, None, None, None]
    jump = np.roll(pairs, 1, axis=3) - (pairs if single else np.roll(pairs, -1, axis=3))
    means = np.exp(1j * lag * jump).mean(axis=2)
    blank = means.prod(axis=1)
    # Replace only the active source ring by the mean of its two charge words.
    midpoint = (jump + np.roll(jump, 1, axis=1)) / 2
    spectators = np.stack(
        [np.delete(means, a, axis=1).prod(axis=1) for a in range(len(q))], axis=1
    )
    beta = np.exp(1j * lag * midpoint) * spectators[:, :, None]
    labels = q[:, None, None, None] * g.Q[None, None, :, None]
    kernel = np.sinh(labels * D) * np.sin(labels * Y)
    # Only the impulse at the opening survives. No isolated source phase is used.
    slope = np.einsum("a,naibj->nbj", F[: len(q)] / 6, beta * kernel)
    factor = (F[:4] if single else F[:4] ** 3)[:, None]
    return factor * blank, factor * slope


def release(nearest, corners):
    """At each lag determine rest independently and count every final position."""
    h = g.coherence(False, 1)
    assert h == g.coherence(True, 1)
    counts, minima = [], []
    for z, dz, x, dx in zip(*nearest, *corners, strict=True):
        k, dk, H, _ = g.stop(h * z, h * dz)
        minima.append(np.linalg.eigvalsh(H).min())
        c, _ = g.landing(x, dx, k, dk)
        counts.append(c)
    return np.asarray(counts), np.asarray(minima)


def profile(E, kernels, F, source, pos, weight):
    q = np.tile(g.Q, len(source) // 4)
    delta = pos + g.SITES[None, :, :] - source[:, None, :]
    pairs = np.array([[g.ring_pair(E, d) for d in row] for row in delta]).transpose(
        0, 2, 1, 3
    )
    pairs *= q[:, None, None, None] * g.Q[None, None, :, None]
    indices = np.array([[kernels[0][tuple(d)] for d in row] for row in delta])
    D, Y = [x[:, indices].swapaxes(2, 3) for x in kernels[1:]]
    nearest = visibility(pairs, q, F, D, Y, True)
    corners = visibility(
        pairs, q, F, D + np.roll(D, -1, axis=-1), Y + np.roll(Y, -1, axis=-1), False
    )
    counts, mobility = release(nearest, corners)
    radius = np.linalg.norm(pos @ g.B)
    axis = pos @ g.B / radius
    acc = weight @ (counts @ g.RIM)
    inward = -acc @ axis
    assert not np.any(counts[: int(np.linalg.norm(delta @ g.B, axis=-1).min() / 2)])
    return radius, inward, mobility, counts


def integrate(values, horizon):
    w = g.window((horizon - np.arange(horizon + 1)) * g.C / (2 * g.BASE))
    return float(w @ values[: horizon + 1])


def measure():
    scans = json.loads((HERE.parent / "scans.json").read_text())
    weights = np.array(scans["groups"]["unit"]["fractions"])
    weights /= weights.sum()
    predictions = {
        p["source_copies"]: p["inward"]
        for p in scans["predictions"]
        if p["receiver_copies"] == 1 and p["receiver"] == "unit"
    }
    E, _, coarse, G = g.grids(1024)
    delta = np.unique(
        [
            tuple(p + y - x)
            for p in g.POSITIONS
            for source in g.layouts()
            for x in source
            for y in g.SITES
        ],
        axis=0,
    )
    lookup = {tuple(d): i for i, d in enumerate(delta)}

    def run(grid, times):
        f, _, (D, Y) = g.propagate(grid, delta, max(times), single=True)
        F = f ** (np.tile(g.Q, 2) ** 2 / 16)
        rows, sample = [], []
        for source in g.layouts():
            copies = len(source) // 4
            for pos in g.POSITIONS:
                r, bare, mobility, counts = profile(
                    E, (lookup, D, Y), F, source, pos, weights
                )
                values = g.coherence(False, 2) * bare
                control = g.coherence(True, 2) * bare
                if copies == 1 and pos.tolist() == [64, 0]:
                    for n in (int(values.argmax()), int(values.argmin())):
                        sample.append(
                            dict(
                                lag=n,
                                slopes=(g.coherence(False, 2) * counts[n]).tolist(),
                            )
                        )
                for t in times:
                    total = integrate(values, t)
                    single = values[: t + 1]
                    rows.append(
                        dict(
                            copies=copies,
                            position=pos.tolist(),
                            horizon=t,
                            min_mobility=round(float(mobility[: t + 1].min()), 11),
                            inward=total,
                            control=integrate(control, t),
                            ratio=total * r**2 / predictions[copies],
                            min_at=int(single.argmin()),
                            min_single=float(single.min()),
                            max_at=int(single.argmax()),
                            max_single=float(single.max()),
                        )
                    )
        return rows, sample

    rows, sample = run(G, g.TIMES)
    other, _ = run(coarse, g.TIMES[:1])
    return dict(
        records=rows,
        at_64=sample,
        coarse_inward=[r["inward"] for r in other],
        weight_sums=[integrate(np.ones(t + 1), t) for t in g.TIMES],
    )


def verify(result, saved):
    assert result.keys() == saved.keys()
    for x, y in zip(result["at_64"], saved["at_64"], strict=True):
        assert x["lag"] == y["lag"]
        np.testing.assert_allclose(x["slopes"], y["slopes"], rtol=2e-6, atol=1e-17)
    for x, y in zip(result["records"], saved["records"], strict=True):
        assert x.keys() == y.keys()
        for key, value in x.items():
            if isinstance(value, float):
                np.testing.assert_allclose(value, y[key], rtol=2e-6, atol=1e-17)
            else:
                assert value == y[key]
    for key in ("coarse_inward", "weight_sums"):
        np.testing.assert_allclose(result[key], saved[key], rtol=2e-6, atol=1e-17)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replays require assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = measure()
    if args.verify:
        verify(result, json.loads((HERE / "pulse.json").read_text()))
        print(
            "Verified all 28 integrated impulses, the winding control and the second mesh."
        )
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
