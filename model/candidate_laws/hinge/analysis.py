"""Floating-point analysis of the wave on a settled screen. No record of the law.

    python -m model.candidate_laws.hinge.analysis LEVEL --rule hinge --out runs

The records of a run are written by `run.py` in exact integers. This file
studies the same wave over many more rounds than exact integers allow at
large levels. It divides every word by three each round, so the numbers stay
of order one, and works in 64-bit floating point. Its output goes to an
`analysis` folder beside the run and is never part of a data release.

It measures the response to one count placed at a single home: the power of
the home means on rings of equal hop distance, round by round.
"""

import argparse
import json
import time
from pathlib import Path

import numpy as np

from . import law
from .run import targets
from .screen import Screen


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


def pulse(screen, signs, home, rounds):
    """One count at one home. Power of the means on rings of equal hop distance."""
    dist = hops(screen, [home])
    words = np.zeros((screen.n_homes, 3))
    words[home] = 1.0
    ring = np.zeros((rounds + 1, dist.max() + 1), dtype=np.float64)
    total = np.zeros(rounds + 1)
    for t in range(rounds + 1):
        m = law.means(words)
        ring[t] = np.bincount(dist, weights=m * m, minlength=ring.shape[1])
        total[t] = float((words * words).sum())
        if t < rounds:
            words = law.step(screen, signs, words, exact=False)
    return dict(home=home, ring=ring.astype(np.float32), word_power=total, shell=np.bincount(dist))


def analyse(level, seed, rule, out, rounds=None):
    clock = time.time()
    screen = Screen(level)
    rounds = rounds or 2 ** (level + 3)
    signs, _, _ = law.settle_one_by_one(screen, law.opening(screen, seed), targets(screen, rule))
    folder = Path(out) / f"level-{level:02d}" / f"{rule}-{seed}" / "analysis"
    folder.mkdir(parents=True, exist_ok=True)
    far = hops(screen, np.nonzero(np.isin(screen.homes, np.arange(12)).any(axis=1))[0])
    result = dict(law="hinge", rule=rule, level=level, seed=seed, homes=screen.n_homes, rounds=rounds,
                  arithmetic="64-bit floating point, words divided by three each round")
    marks = sorted({8, 16, 32, 64, 128, 256, 512, 1024, 2048, 4096, rounds} & set(range(rounds + 1)))
    for name, home in (("corner", int(np.nonzero(screen.homes == 0)[0][0])), ("open", int(far.argmax()))):
        p = pulse(screen, signs, home, rounds)
        np.savez_compressed(folder / f"pulse_{name}.npz", **p)
        ring, shell = p["ring"].astype(np.float64), p["shell"]
        total = ring.sum(axis=1)
        radius = (ring * np.arange(ring.shape[1])).sum(axis=1) / total
        late = ring[rounds // 2 :].mean(axis=0)
        result[f"pulse_{name}"] = dict(
            home=home, hops_to_five_home_corner=int(far[home]), farthest_home=int(len(shell) - 1),
            word_power_drift=float(np.abs(p["word_power"] / p["word_power"][0] - 1).max()),
            mean_radius_at=[[int(t), float(radius[t])] for t in marks],
            late_share_within=[[r, float(late[: r + 1].sum() / late.sum())] for r in (0, 1, 2, 4, 8, 16) if r < len(late)],
            late_share_if_spread_evenly=[[r, float(shell[: r + 1].sum() / shell.sum())] for r in (0, 1, 2, 4, 8, 16) if r < len(shell)],
        )
    result["seconds"] = round(time.time() - clock, 2)
    (folder / "pulse.json").write_text(json.dumps(result, indent=1))
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("level", type=int)
    p.add_argument("--seed", type=int, default=321)
    p.add_argument("--rule", default="hinge", choices=("hinge", "flat"))
    p.add_argument("--out", default="runs")
    p.add_argument("--rounds", type=int)
    a = p.parse_args()
    print(json.dumps(analyse(a.level, a.seed, a.rule, a.out, a.rounds), indent=1))
