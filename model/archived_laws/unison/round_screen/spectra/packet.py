"""Does local excess signal power follow a predictable path? See PACKET.md."""
import argparse
from functools import lru_cache
import json
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix
from scipy.spatial import cKDTree

from .. import bands, geometry, receive

SEEDS = (1804, 2804, 3804, 41004)
BEARINGS = 24
SPEEDS = (0.25, 0.50, 0.75)
HALF = 16
WIDTH = 2 * HALF
REPEATS = 999


def score(surface, tape):
    """All columns are delivered outcomes. Debit each instrument's noise power."""
    rate = tape["rate"]
    if np.any(rate[:, :, 3]):
        raise ValueError("requires an unforced settlement")
    edge = tape["close"]
    if not (np.isfinite(rate).all() and np.isfinite(edge).all()):
        raise ValueError("nonfinite reported signal")
    n = len(surface.xyz)
    a, b = surface.edges.T
    incidence = csr_matrix((np.ones(a.size * 2), (np.r_[a, b],
                           np.tile(np.arange(a.size), 2))), shape=(n, a.size))
    neighbours = incidence @ incidence.T
    neighbours.setdiag(1)
    energy = rate[:, :, 1]**2 - 1 / (2 * bands.S)
    energy += rate[:, :, 2]**2 - 1 / bands.S
    energy += 0.5 * (incidence @ (edge**2 - 1 / bands.S).T).T
    density = (neighbours @ energy.T).T / (neighbours @ surface.area)
    centred = density - density.mean(axis=1, keepdims=True)
    rms = density.std(axis=1, keepdims=True)
    return np.divide(centred, rms, out=np.zeros_like(centred), where=rms > 0)


def paths(surface):
    """Bank of subluminal optical paths with nearest receiving corner per write."""
    x = surface.xyz
    a, b = surface.edges.T
    anchor = np.full(len(x), len(x))
    np.minimum.at(anchor, a, b)
    np.minimum.at(anchor, b, a)
    u = x[anchor] - (x[anchor] * x).sum(axis=1, keepdims=True) * x
    u /= np.linalg.norm(u, axis=1, keepdims=True)
    v = np.cross(x, u)
    direction = 2 * np.pi * np.arange(BEARINGS) / BEARINGS
    z = (u[:, None, :] * np.cos(direction)[None, :, None]
         + v[:, None, :] * np.sin(direction)[None, :, None])
    step = np.array(SPEEDS) * bands.H * bands.SPEED / surface.radius
    bank = np.empty((len(x) * BEARINGS * len(SPEEDS), WIDTH), dtype=np.int32)
    tree = cKDTree(x)
    for t in range(WIDTH):
        xyz = (x[:, None, None, :] * np.cos(step * t)[None, None, :, None]
               + z[:, :, None, :] * np.sin(step * t)[None, None, :, None])
        bank[:, t] = tree.query(xyz.reshape(-1, 3))[1]
    return bank


def _blocks(values):
    return values.reshape(*values.shape[:-1], 4, 4).mean(axis=-1)


def forecast(frame, bank):
    """Select the moving track and static rival using only the opening half."""
    if frame.shape[0] != WIDTH:
        raise ValueError("need one complete window")
    ages = np.arange(HALF)
    start, held = frame[:HALF], frame[HALF:]
    train = _blocks(start[ages, bank[:, :HALF]])
    chosen = int(np.argmax(train.min(axis=1)))
    static = int(np.argmax(_blocks(start.T).min(axis=1)))
    path = bank[chosen]
    track = path[HALF:]
    test = _blocks(held[ages, track])
    change = path[HALF - ages]  # flip direction at the first predicted position
    controls = dict(freeze=float(held[:, path[HALF - 1]].mean()),
                    stationary=float(held[:, static].mean()),
                    reverse=float(held[ages, change].mean()))
    permutations = _permutations()
    shuffled = held[permutations, track].mean(axis=1)
    rank = int(np.sum(shuffled >= test.mean())) + 1
    gates = dict(localized=bool(min(train[chosen].min(), test.min()) >= 1),
                 better_motion=bool(test.mean() > max(controls.values())),
                 ordered=bool(rank <= 10))
    speed = SPEEDS[chosen % len(SPEEDS)]
    bearing = (chosen // len(SPEEDS)) % BEARINGS
    return dict(path=path.tolist(), speed_fraction=speed, bearing_step=bearing,
                stationary_corner=static, training=train[chosen].tolist(),
                held=test.tolist(), held_mean=float(test.mean()), controls=controls,
                shuffled_mean=float(shuffled.mean()), shuffled_rank=rank,
                gates=gates, passed=all(gates.values()))


@lru_cache(maxsize=1)
def _permutations():
    rng = np.random.default_rng(20261218)
    return np.stack([rng.permutation(HALF) for _ in range(REPEATS)])


def audit(root):
    trials = []
    bank = previous = None
    for seed in SEEDS:
        log, tape, receipt = receive.both(seed, folder=Path(root) / f"L3-{seed}")
        if log["level"] != 3 or (0 in log["final_loads"] and 2 in log["final_loads"]):
            raise ValueError("wrong sphere or incomplete settlement")
        chart = geometry.chart(log["faces"])
        if previous != log["faces"]:
            bank = paths(chart)
            previous = log["faces"]
        values = score(chart, tape)
        windows = [dict(opening=i + 1, **forecast(values[i:i + WIDTH], bank))
                   for i in range(0, len(values) - WIDTH + 1, WIDTH)]
        # Post-run exposure check only. No control or path is selected on this label.
        pentagon = np.bincount(chart.edges.ravel()) == 5
        near = pentagon.copy()
        near[chart.edges[pentagon[chart.edges].any(axis=1)].ravel()] = True
        for w in windows:
            w["stationary_near_fivefold"] = bool(near[w["stationary_corner"]])
        trials.append(dict(seed=seed, receipts=receipt, active=len(values),
                           fivefold_neighbourhood_size=int(near.sum()),
                           remainder=len(values) % WIDTH, windows=windows))
    rows = [w for t in trials for w in t["windows"]]
    return dict(level=3, window=WIDTH, anchors=len(chart.area), tracks=int(len(bank)),
                shuffles=REPEATS, total_windows=len(rows),
                gates={k: sum(w["gates"][k] for w in rows) for k in rows[0]["gates"]},
                passed=sum(w["passed"] for w in rows), trials=trials)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("root", type=Path, help="folder containing the four L3-* inboxes")
    args = parser.parse_args()
    result = audit(args.root)
    Path(__file__).with_suffix(".json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print({k: v for k, v in result.items() if k != "trials"})
