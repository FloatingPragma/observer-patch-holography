"""Minimum mean generator as launch, followed by the actual ordered contacts."""

import argparse
from itertools import combinations
import json
from math import comb, pi
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh

from ..charged_guide.charged import DEN, GUIDE_SHA, RATE, cone, setup, turn, index
from ...runner import check

CENTER, SWEEPS = 1025, 12
KICKS = (0.0, pi / 8, -pi / 8, pi)
R = np.arange(4)
F = np.arange(1, 4)[:, None] - 4 * (R[None, :] < np.arange(1, 4)[:, None])


def indices(x):
    i, j, k, last = x
    return (
        i
        + j * (j - 1) // 2
        + k * (k - 1) * (k - 2) // 6
        + last * (last - 1) * (last - 2) * (last - 3) // 24
    )


class Space:
    def __init__(self, lo, hi):
        self.lo = lo
        self.hi = hi
        n = hi - lo + 1
        positions = np.array(list(combinations(range(n), 4)), np.int32).T
        self.x = np.empty_like(positions)
        self.x[:, indices(positions)] = positions + lo
        self.cost = np.diff(self.x, axis=0).T @ (F.astype(np.int32) ** 2)
        self.size = comb(n, 4)
        self.slots = []
        for r, x in enumerate(self.x):
            mask = x + 1 < self.x[r + 1] if r < 3 else x < hi
            i = np.flatnonzero(mask)
            j = indices(self.x[:, i] - lo + np.eye(4, dtype=np.int32)[:, r, None])
            self.slots.append((i, j))

    def ground(self, period, sign):
        # Compress, rather than reflecting, at both launch edges.
        hop = RATE / period
        diagonal = np.ascontiguousarray(self.cost / DEN)
        diagonal[self.x[0] == self.lo, :] += hop
        diagonal[self.x[-1] == self.hi, :] += hop
        pairs = []
        for r, (i, j) in enumerate(self.slots):
            pairs.append(((4 * i[:, None] + R).ravel(), (4 * j[:, None] + R).ravel()))
            if r == 3:
                continue
            k = np.flatnonzero(self.x[r] + 1 == self.x[r + 1])
            pairs.append((4 * k + r, 4 * k + r + 1))
            for label in set(R) - {r, r + 1}:
                diagonal[k, label] += (1 - sign) * hop
        i, j = np.concatenate([np.asarray(z) for z in pairs], axis=1)
        np.add.at(diagonal.ravel(), i, hop)
        np.add.at(diagonal.ravel(), j, hop)
        off = coo_matrix(
            (np.full(len(i), -hop), (i, j)), shape=(4 * self.size, 4 * self.size)
        ).tocsr()
        h = off + off.T
        h.setdiag(diagonal.ravel())
        values, v = eigsh(
            h, k=2, which="SA", tol=1e-12, v0=np.linspace(1, 2, 4 * self.size)
        )
        a = v[:, 0] * np.sign(v[:, 0].sum())
        assert np.linalg.norm(h @ a - values[0] * a) < 1e-11
        assert a.min() > -1e-12
        return a.reshape(self.size, 4), values


def layers_for(space, layers):
    gates = []
    # Moving rank r changes exactly one squared reading.
    for r, (i, j) in enumerate(space.slots):
        k = space.cost[j[0]] - space.cost[i[0]]
        assert ((space.cost[j] - space.cost[i]) == k).all()
        gates.append(np.stack([turn(d / DEN) for d in k], axis=-1)[:, :, :, None])
    plans = []
    for layer in layers:
        moves = []
        active = np.zeros(space.hi + 1, dtype=bool)
        active[[x for x in layer if space.lo <= x < space.hi]] = True
        for r, (i, j) in enumerate(space.slots):
            mask = active[space.x[r, i]]
            moves.append((i[mask], j[mask], gates[r]))
            if r < 3:
                k = np.flatnonzero(
                    active[space.x[r]] & (space.x[r] + 1 == space.x[r + 1])
                )
                d = 8 * (r - 1)
                assert ((space.cost[k, r + 1] - space.cost[k, r]) == d).all()
                moves.append((k, r, turn(d / DEN)))
        plans.append(moves)
    return plans


def step(v, plan, phase, sign):
    for i, j, u in plan:
        if np.ndim(j):
            a, b = v[i], v[j]
            v[i] = u[0, 0] * a + u[0, 1] * b
            v[j] = u[1, 0] * a + u[1, 1] * b
        else:
            a, b = v[i, j], v[i, j + 1]
            v[i, j] = u[0, 0] * a + u[0, 1] * b
            v[i, j + 1] = u[1, 0] * a + u[1, 1] * b
            if sign < 0:
                for label in set(R) - {j, j + 1}:
                    v[i, label] *= -1j
    v *= phase[:, :, None]


def recoil(launch, ground, period, first):
    total = 0
    predicted = 0
    for r, (i, j) in enumerate(launch.slots):
        product = ground[i] * ground[j]
        total += product.sum()
        use = np.isin(launch.x[r, i], first)
        d = (launch.cost[j[0]] - launch.cost[i[0]]) / (2 * DEN)
        w = np.hypot(RATE, d)
        predicted += (RATE / 2) * (product[use] * (np.sin(w) * np.cos(w) / w)).sum()
    return dict(
        average_price_coefficient=float((2 * RATE / period) * total),
        first_odd_coefficient=float(predicted),
    )


def simulate(width, layers, signs=(-1, 1), stops=SWEEPS):
    launch = Space(CENTER - width // 2, CENTER + width // 2)
    lo, hi = cone(launch.lo, launch.hi, layers * stops)
    assert lo > 0 and hi < 2048
    space = Space(lo, hi)
    ix = indices(launch.x - lo)
    plans = layers_for(space, layers)
    phase = np.exp((-1j / DEN) * space.cost)
    x = space.x - CENTER
    span = x[3] - x[0]
    cspan = (
        span[:, None]
        - (x[1] - x[0])[:, None] * (R == 0)
        - (x[3] - x[2])[:, None] * (R == 3)
    )
    # A contiguous cut with all three positive reports and no lower is
    # possible only for an exterior lower rank. Its distance also appears
    # directly in the electric measurement.
    outside = (x[1] - x[0])[:, None] * (R == 0) + (x[3] - x[2])[:, None] * (R == 3)
    mid = x[2] - x[1]
    assert (space.cost == (span + 3 * mid)[:, None] + 8 * outside).all()
    metrics = dict(
        isolated_seven=(cspan < 7) & (outside > 0),
        guarded_seven=(cspan < 7) & (outside >= 2),
        lower_exterior=outside > 0,
        exterior_gap=outside,
        middle_gap=mid[:, None],
        all_seven=(span < 7)[:, None],
        positive_seven=cspan < 7,
        diameter=span[:, None],
        positive_center=(x.sum(axis=0)[:, None] - x.T) / 3,
        lower_center=x.T,
        electric=space.cost / DEN,
    )
    displacement = x.sum(axis=0)[:, None] - x.T
    for direction in (-1, 1):
        metrics[f"compact_{direction}"] = (
            (span[:, None] < 7)
            & (direction * displacement >= 6)
            & (direction * x.T >= 2)
        )
    for radius in (1, 2, 3):
        near = abs(4 * x - x.sum(axis=0)) <= 4 * radius
        metrics[f"charge_{radius}"] = (near.sum(axis=0)[:, None] - 4 * near.T) / 3

    def measure(v):
        p = (abs(v) ** 2).reshape(-1, len(KICKS))
        np.testing.assert_allclose(p.sum(axis=0), 1, atol=1e-11, rtol=0)
        return {
            name: (np.broadcast_to(a, space.cost.shape).ravel() @ p).tolist()
            for name, a in metrics.items()
        }

    studies = {}
    configs = [(str(sign), sign, sign) for sign in signs]
    if width == 13:
        configs.append(("reversed", -1, 1))
    # Apply only exact nonzero cone columns. The complete output cone of one
    # disjoint matching covers every intermediate position within that layer.
    limits = []
    a, b = launch.lo, launch.hi
    for layer in layers * stops:
        a, b = cone(a, b, [layer])
        limits.append((a, b))
    for name, sign, prepared in configs:
        ground, values = launch.ground(len(layers), prepared)
        calibration = recoil(launch, ground, len(layers), layers[0])
        v = np.zeros((space.size, 4, len(KICKS)), complex)
        v[ix] = ground[:, :, None] * np.exp(
            1j * (launch.x - CENTER).sum(axis=0)[:, None, None] * KICKS
        )
        series = [measure(v)]
        t = 0
        for _ in range(stops):
            for plan in plans:
                a, b = limits[t]
                reach = comb(b - lo + 1, 4)
                local = []
                for i, j, u in plan:
                    end = i.searchsorted(reach)
                    keep = space.x[0, i[:end]] >= a
                    ii = i[:end][keep]
                    jj = j[:end][keep] if np.ndim(j) else j
                    local.append((ii, jj, u))
                step(v[:reach], local, phase[:reach], sign)
                t += 1
                if t == 1:
                    r = (x.sum(axis=0)[:reach] / 4) @ (abs(v[:reach]) ** 2).sum(axis=1)
                    calibration["first_center"] = r.tolist()
                    assert (
                        abs(
                            (r[1] - r[2]) / 2
                            - calibration["first_odd_coefficient"] * np.sin(KICKS[1])
                        )
                        < 1e-12
                    )
            series.append(measure(v))
        studies[name] = dict(
            prepared_sign=prepared,
            sign=sign,
            preparation_prices=values.tolist(),
            calibration=calibration,
            series=series,
        )

    return dict(width=width, cone=[lo, hi], studies=studies)


def remote(layers, width=13, shift=175, stops=SWEEPS):
    """Translate only the lower on preparation. Trace it out at the receiver."""
    launch = Space(CENTER - width // 2, CENTER + width // 2)
    ground, _ = launch.ground(len(layers), 1)
    lo, hi = cone(launch.lo, launch.hi, layers * stops)
    c, d = cone(launch.lo + shift, launch.hi + shift, layers * stops)
    assert 0 < lo and hi + 1 < c and d < 2048
    # One orthogonal column per initial lower position suffices, since
    # evolution of the lower factors throughout the disjoint cones.
    x = np.array(
        [
            (i, j, k)
            for k in range(lo + 2, hi + 1)
            for j in range(lo + 1, k)
            for i in range(lo, j)
        ]
    ).T
    v = np.zeros((x.shape[1], width), complex)
    kick = np.exp(1j * KICKS[1] * (launch.x - CENTER).sum(axis=0))
    for r in R:
        triple = launch.x[R != r] - lo
        v[index(*triple), launch.x[r] - launch.lo] = ground[:, r] * kick
    inside = x[2] - x[0] < 7
    slope = np.array([-1, -3, -5]) / DEN
    phase = np.exp(-1j * (slope @ x))[:, None]
    mask = np.zeros(hi + 1, bool)
    plans = []
    for layer in layers:
        mask[:] = False
        mask[[a for a in layer if lo <= a < hi]] = True
        moves = []
        for r in range(3):
            free = x[r] + 1 < x[r + 1] if r < 2 else x[r] < hi
            i = np.flatnonzero(mask[x[r]] & free)
            j = index(*(x[:, i] - lo + np.eye(3, dtype=int)[:, r, None]))
            moves.append((i, j, turn(slope[r])))
        plans.append(moves)
    series = []
    for n in range(stops + 1):
        if n:
            for moves in plans:
                for i, j, u in moves:
                    a, b = v[i], v[j]
                    v[i] = u[0, 0] * a + u[0, 1] * b
                    v[j] = u[1, 0] * a + u[1, 1] * b
                v *= phase
        p = (abs(v) ** 2).sum(axis=1)
        assert abs(p.sum() - 1) < 1e-11
        series.append(float(p[inside].sum()))
    return dict(
        shift=shift, positive_cone=[lo, hi], return_cone=[c, d], positive_seven=series
    )


def run():
    data, _, layers, _ = setup()
    return dict(
        guide_sha256=GUIDE_SHA,
        manifest_sha256=data["manifest_sha256"],
        launch=data["source_offsets"][CENTER - 6 : CENTER + 7],
        period=len(layers),
        kicks=list(KICKS),
        trials=[simulate(w, layers) for w in (9, 13)],
        remote=remote(layers),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    options = parser.parse_args()
    path = Path(__file__).with_suffix(".json")
    result = run()
    if options.write:
        path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    check(result, json.loads(path.read_bytes()))
    print("Verified", path.name)
