"""Settle a screen of a given level and run the packet wave on it.

    python -m model.candidate_laws.hinge.run LEVEL --seed 321 --out runs

Writes one folder per level, rule and seed:

    screen.npz      homes (three corners each), across, back, points
    opening.npy     the drawn sign at every (home, side number)
    signs.npy       the settled signs
    reversed.npy    the reversed sides as (home, side number), in write order
    deposits.npy    sign writes at every home, 3 + reversals at that home
    observers.npy   the homes whose every receipt is kept
    words.npy       receipts of those homes, (round, observer, side number), divided by 3 a round
    exact.npy       the same receipts as integers for the first rounds
    means.npy       snapshots of the mean receipt of every home
    rounds.npy      the rounds of those snapshots
    pulse_*.npz     response to one count at a single home, summed over rings of equal hop distance
    summary.json    counts and checks

`--rule hinge` asks every corner vote to be +1, the 20-home rule read
literally. `--rule flat` asks -1 at six-home corners and +1 at the twelve
five-home corners, a labelled control. Level 0 has no six-home corner and the
two coincide.
"""

import argparse
import hashlib
import json
import time
from pathlib import Path

import numpy as np

from . import law
from .screen import Screen

EXACT_ROUNDS = 32


def targets(screen, rule):
    t = np.ones(screen.n_corners, dtype=np.int8)
    if rule == "flat":
        t[screen.ring_size == 6] = -1
    else:
        assert rule == "hinge"
    return t


def hops(screen, source):
    """Hop distance of every home from the source homes."""
    d = np.full(screen.n_homes, -1, dtype=np.int32)
    front = np.asarray(source, dtype=np.int64)
    d[front] = 0
    r = 0
    while len(front):
        r += 1
        nxt = np.unique(screen.across[front].ravel())
        nxt = nxt[d[nxt] < 0]
        d[nxt] = r
        front = nxt
    return d


def observers(screen, count, seed):
    """The fifteen homes at corners 0, 1 and 2, then homes drawn by the seed."""
    fixed = np.nonzero(np.isin(screen.homes, (0, 1, 2)).any(axis=1))[0]
    draw = law.splitmix(seed ^ 0x0B5E, 4 * count) % np.uint64(screen.n_homes)
    _, first = np.unique(draw, return_index=True)
    drawn = draw[np.sort(first)].astype(np.int64)
    drawn = drawn[~np.isin(drawn, fixed)]
    return np.concatenate([fixed, drawn])[: min(count, screen.n_homes)]


def pulse(screen, signs, home, rounds):
    """One count at one home. Power of the means on rings of equal hop distance."""
    dist = hops(screen, [home])
    words = np.zeros((screen.n_homes, 3))
    words[home] = 1.0
    ring = np.zeros((rounds + 1, dist.max() + 1), dtype=np.float64)
    own = np.zeros(rounds + 1)
    for t in range(rounds + 1):
        m = law.means(words)
        ring[t] = np.bincount(dist, weights=m * m, minlength=ring.shape[1])
        own[t] = m[home]
        if t < rounds:
            words = law.step(screen, signs, words, exact=False)
    return dict(home=home, ring=ring.astype(np.float32), own=own, shell=np.bincount(dist))


def run(level, seed, rule, out, rounds=None, n_observers=4096, snapshots=24):
    clock = time.time()
    screen = Screen(level)
    rounds = rounds or 2 ** (level + 3)
    folder = Path(out) / f"level-{level:02d}" / f"{rule}-{seed}"
    folder.mkdir(parents=True, exist_ok=True)
    first = law.opening(screen, seed)
    target = targets(screen, rule)
    wrong_before = int(np.count_nonzero(law.votes(screen, first) != target))
    signs, (h, k), deposits = law.settle(screen, first, target)
    parent, order = law.tree(screen)
    reversals = deposits - 3
    odd = reversals % 2 == 1
    summary = dict(
        law="hinge", rule=rule, level=level, seed=seed,
        homes=screen.n_homes, sides=screen.n_sides, corners=screen.n_corners,
        corners_off_target_before=wrong_before,
        corners_off_target_after=int(np.count_nonzero(law.votes(screen, signs) != target)),
        reversed_sides=int(len(h)), tree_depth=len(order) - 1,
        homes_by_reversals=np.bincount(reversals, minlength=3).tolist(),
        odd_homes=int(odd.sum()), odd_fraction=float(odd.mean()),
        rounds=rounds, settle_seconds=round(time.time() - clock, 2),
    )
    np.savez_compressed(
        folder / "screen.npz", homes=screen.homes.astype(np.int32),
        across=screen.across.astype(np.int32), back=screen.back.astype(np.int8),
        points=screen.points.astype(np.float32),
    )
    np.save(folder / "opening.npy", first)
    np.save(folder / "signs.npy", signs)
    np.save(folder / "reversed.npy", np.stack([h, k], 1).astype(np.int32))
    np.save(folder / "deposits.npy", deposits.astype(np.uint8))

    # The wave from the deposits, as integers while they fit and as fractions throughout.
    who = observers(screen, n_observers, seed)
    exact = law.start(screen, deposits)
    words = exact.astype(np.float64)
    kept = np.zeros((rounds + 1, len(who), 3), dtype=np.float32)
    kept_exact = np.zeros((EXACT_ROUNDS + 1, len(who), 3), dtype=np.int64)
    marks = sorted({0, 1, 2, 3, 4, 6, *np.unique(np.geomspace(8, rounds, snapshots - 6).astype(int)).tolist(), rounds})
    shots = np.zeros((len(marks), screen.n_homes), dtype=np.float32)
    power = np.zeros(rounds + 1)
    lanes_hold = True
    for t in range(rounds + 1):
        kept[t] = words[who]
        power[t] = float((words * words).sum())
        if t in marks:
            shots[marks.index(t)] = law.means(words)
        if t <= EXACT_ROUNDS:
            kept_exact[t] = exact[who]
            if t % 2 == 0:
                # Lane parity: at an even round every receipt has the parity of the home's count.
                lanes_hold &= bool(np.all((exact & 1) == (deposits & 1)[:, None]))
            assert np.allclose(exact / 3.0**t, words, rtol=0, atol=1e-9 * max(1, deposits.max()))
            if t < EXACT_ROUNDS:
                exact = law.step(screen, signs, exact)
        if t < rounds:
            words = law.step(screen, signs, words, exact=False)
    np.save(folder / "observers.npy", who.astype(np.int32))
    np.save(folder / "words.npy", kept)
    np.save(folder / "exact.npy", kept_exact)
    np.save(folder / "means.npy", shots)
    np.save(folder / "rounds.npy", np.array(marks, dtype=np.int32))
    summary.update(
        observers=len(who), snapshot_rounds=marks,
        power_first=power[0], power_last=power[-1],
        power_drift=float(np.abs(power - power[0]).max() / power[0]),
        lane_parity_holds_to_round=EXACT_ROUNDS if lanes_hold else -1,
        wave_seconds=round(time.time() - clock, 2),
    )

    # One count at one home: beside a five-home corner and as far from one as the screen allows.
    far = hops(screen, np.nonzero(np.isin(screen.homes, np.arange(12)).any(axis=1))[0])
    for name, home in (("corner", int(np.nonzero(screen.homes == 0)[0][0])), ("open", int(far.argmax()))):
        p = pulse(screen, signs, home, rounds)
        np.savez_compressed(folder / f"pulse_{name}.npz", **p)
        ring, shell = p["ring"].astype(np.float64), p["shell"]
        total = ring.sum(axis=1)
        radius = (ring * np.arange(ring.shape[1])).sum(axis=1) / total
        late = ring[rounds // 2 :].mean(axis=0)
        summary[f"pulse_{name}"] = dict(
            home=home, hops_to_five_home_corner=int(far[home]), farthest_home=int(len(shell) - 1),
            mean_power_first=float(total[0]), mean_power_last=float(total[-1]),
            mean_radius_at=[[int(t), float(radius[t])] for t in marks],
            late_share_within=[[r, float(late[: r + 1].sum() / late.sum())] for r in (0, 1, 2, 4, 8, 16) if r < len(late)],
            late_share_if_spread_evenly=[[r, float(shell[: r + 1].sum() / shell.sum())] for r in (0, 1, 2, 4, 8, 16) if r < len(shell)],
        )
    summary["seconds"] = round(time.time() - clock, 2)
    digests = {}
    for path in sorted(folder.iterdir()):
        if path.name not in ("summary.json", "manifest.json"):
            digest = hashlib.sha256()
            with open(path, "rb") as f:
                for block in iter(lambda: f.read(1 << 22), b""):
                    digest.update(block)
            digests[path.name] = dict(bytes=path.stat().st_size, sha256=digest.hexdigest())
    (folder / "summary.json").write_text(json.dumps(summary, indent=1))
    (folder / "manifest.json").write_text(json.dumps(dict(run=f"hinge/level-{level:02d}/{rule}-{seed}", files=digests), indent=1))
    return summary


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("level", type=int)
    p.add_argument("--seed", type=int, default=321)
    p.add_argument("--rule", default="hinge", choices=("hinge", "flat"))
    p.add_argument("--out", default="runs")
    p.add_argument("--rounds", type=int)
    p.add_argument("--observers", type=int, default=4096)
    a = p.parse_args()
    print(json.dumps(run(a.level, a.seed, a.rule, a.out, a.rounds, a.observers), indent=1))
