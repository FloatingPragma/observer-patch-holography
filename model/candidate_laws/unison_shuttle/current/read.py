"""Gauss and timelike comparisons using the actual orders and fresh opening means."""

import json
from pathlib import Path

import numpy as np
from scipy.spatial.distance import pdist
from scipy.stats import chi2

from ...unison.round_screen.geometry import chart
from ...unison_spindle.three_station.current import gauss
from .. import records
from ..cycles.paths import arrangements

HERE = Path(__file__).parent
RADII = np.array([1 / 32, 1 / 64, 1 / 128])
PINS = {
    "quiet": "d98f9f641a3edb31a84e1ee5315ad653f20b54c4e540db47fe5765bb235d4af5",
    "relay": "2670f006ac0111930e94a05b2dfe36566d5eae247438df92d95d6640d3c7b571",
}


def layers(mesh, left, right):
    """Peel latest mutually exposed contacts on this write only."""
    a, b = mesh.pair.T
    slots = np.full(mesh.n, 2)
    order = []
    while np.any(slots >= 0):
        ids = np.flatnonzero((slots[a] == left) & (slots[b] == right))
        if not len(ids):
            raise ValueError("cyclic ordering")
        order.append(ids)
        slots[mesh.pair[ids].ravel()] -= 1
    if sum(map(len, order)) != len(a):
        raise ValueError("incomplete order")
    return order[::-1]


def read(info, tape, hands):
    mesh, left, right, u, v, x = arrangements(info, tape["lab"])
    xyz = chart(info["faces"]).xyz[np.asarray(info["faces"])].sum(axis=1)
    xyz /= np.linalg.norm(xyz, axis=1, keepdims=True)
    minimum = pdist(xyz).min()
    if minimum <= 0.025:
        raise ValueError("overlapping detector support")
    a, b = mesh.pair.T
    chords = np.linalg.norm(xyz[a] - xyz[b], axis=1)
    q0 = np.asarray(info["initial_loads"]) - 1
    q = q0.copy()
    ends, counts = [], []
    moving = moves = lost = 0
    budget = np.zeros_like(RADII)
    speed = np.zeros_like(RADII)
    for t in range(len(u)):
        order = layers(mesh, left[t], right[t])
        counts.append(len(order))
        window = 1 / len(order)
        speed = np.maximum(speed, chords.max() * RADII / window)
        if max(speed) >= 1:
            raise ValueError("non-timelike step")
        lag = np.zeros((mesh.n, len(RADII)))
        changed = np.zeros(mesh.n, bool)
        for ids in order:
            i, j = a[ids], b[ids]
            if (q[i] + 1 != u[t, ids]).any() or (q[j] + 1 != v[t, ids]).any():
                raise ValueError("incorrect incoming loads")
            opposite = q[i] * q[j] == -1
            active = u[t, ids] != x[t, ids]
            swap = active & ~opposite
            if (opposite & ~active).any() or ((q[i] * q[j])[swap] != 0).any():
                raise ValueError("unknown branch")
            changed[mesh.pair[ids[active]].ravel()] = True
            lft, rgt = i[swap], j[swap]
            distance = chords[ids[swap], None] * RADII
            loss = window - np.sqrt(window**2 - distance**2)
            lag[lft], lag[rgt] = lag[rgt] + loss, lag[lft] + loss
            q[lft], q[rgt] = q[rgt], q[lft]
            q[i[opposite]] = q[j[opposite]] = 0
            if (q[i] + 1 != x[t, ids]).any() or (
                q[j] + 1 != u[t, ids] + v[t, ids] - x[t, ids]
            ).any():
                raise ValueError("incorrect outgoing loads")
            moves += int(swap.sum())
            lost += int(opposite.sum())
        np.testing.assert_array_equal(np.abs(hands[t]), changed)
        moving += int((lag[:, 0] > 0).sum())
        budget += (lag**2).sum(axis=0)
        ends.append(q.copy())
    np.testing.assert_array_equal(q + 1, info["final_loads"])
    if abs(q).sum() + 2 * lost != abs(q0).sum():
        raise ValueError("unaccounted charge")
    source = np.array(ends) - q0
    divergence = np.zeros_like(source)
    for column, sign in ((a, 1), (b, -1)):
        np.add.at(divergence.T, column, sign * (x - u).T)
    np.testing.assert_array_equal(np.cumsum(divergence, axis=0), source)
    flux = gauss(mesh.pair, mesh.n, (tape["lo"][1:] + tape["hi"][1:]) / 2, source[:-1])
    flux["lower_tail"] = chi2.cdf(flux["residual"], flux["dof"])
    return dict(
        writes=len(u),
        layers=[min(counts), max(counts)],
        initial=int(abs(q0).sum()),
        survivors=int(abs(q).sum()),
        moves=moves,
        pairs_lost=lost,
        moving_hands=moving,
        min_chord=minimum,
        speed=speed.tolist(),
        hand_bound=(0.70 * np.sqrt(budget)).tolist(),
        flux=flux,
    )


def run():
    rows = {}
    for panel, root in (
        ("quiet", records.ROOT),
        ("relay", HERE.parent / "relay" / "sample"),
    ):
        manifest = root / "manifest.json"
        if records.booking.digest(manifest) != PINS[panel]:
            raise ValueError("changed sample")
        pins = json.loads(manifest.read_bytes())["cases"]
        seals = json.loads((root / "receipts.json").read_bytes())
        for seed in range(114093, 122093, 1000):
            for arm in ("quiet",) if panel == "quiet" else ("a", "b"):
                key = f"shuttle/L2-{seed}/{arm}"
                info, tape, hands, receipts = records.receive(root, key, pins[key])
                if receipts != seals[key] or [s["receiver"] for s in receipts] != [
                    0,
                    319,
                ]:
                    raise ValueError("bad receipts")
                rows[key] = read(info, tape, hands)
    return dict(manifests=PINS, radii=RADII.tolist(), cases=rows)


if __name__ == "__main__":
    result = run()
    (HERE / "current.json").write_text(
        json.dumps(result, indent=1, allow_nan=False) + "\n"
    )
