"""Order of records when patches of every size keep checking.

Run from the repository root:
  python -m model.archived_laws.double_check.tower OUT.json [finest level] [workers]

OPH's observers are patches of every size, and a patch pools the books of the
patches inside it. Here every home of every refinement level checks as in
Double Check, and a home compares with its four children. On a settled sphere
every answer is 'unchanged', so the order of records depends only on who
answers with whom. This file reads that order. It is a calculation on the
settled schedule: no memory content enters, and nothing here is a detector
reading.

Readings
  ordered share   the share of ordered pairs of records inside an interval.
                  A flat diamond gives 1/2, 8/35 and 1/10 in 1+1, 2+1 and 3+1
                  dimensions.
  lapse           sweeps until a record of one finest home reaches another, by
                  their separation on the sphere.
  cone            whether "x precedes y" is the same statement as "y lies in
                  the forward cone of x" in a chosen geometry with one speed.
                  Geometries: the sphere alone, and the space of caps (a
                  direction and a size), which is hyperbolic three-space.
"""

import json
import math
import random
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from .experiments import dimension_from_fraction, interval
from .screen import Screen


class Tower:
    def __init__(self, finest, levels=None):
        self.screens = [Screen.icosahedral(l) for l in range(finest + 1)]
        self.levels = list(range(finest + 1)) if levels is None else list(levels)
        self.finest = finest
        self.offset, total = {}, 0
        for l in self.levels:
            self.offset[l] = total
            total += self.screens[l].n_homes
        self.n_nodes = total
        self.actors = []      # (kind, level, place, participants, direction, depth)
        for l in self.levels:
            sc = self.screens[l]
            theta = math.sqrt(0.2) / 2**l                    # angular radius of a home
            depth = math.atanh(math.cos(theta))
            centres = sc.home_centres()
            for a in sc.corners:
                self.actors.append(("corner", l, a, tuple(self.offset[l] + h for h in sc.corner_homes[a]), sc.points[a], depth))
            for h in range(sc.n_homes):
                self.actors.append(("home", l, h, (self.offset[l] + h,), centres[h], depth))
            if l + 1 in self.levels:
                deeper = math.atanh(math.cos(theta / 2))
                for h in range(sc.n_homes):
                    kids = tuple(self.offset[l + 1] + 4 * h + k for k in range(4))
                    self.actors.append(("restriction", l, h, (self.offset[l] + h,) + kids, centres[h], (depth + deeper) / 2))

    def events(self, sweeps, seed):
        rng = random.Random(f"tower/{seed}")
        last = [None] * self.n_nodes
        events, which = [], []
        for _ in range(sweeps * len(self.actors)):
            k = rng.randrange(len(self.actors))
            homes = self.actors[k][3]
            parents = tuple(sorted({last[h] for h in homes if last[h] is not None}))
            events.append((self.actors[k][0], k, 1, False, homes, parents))
            which.append(k)
            for h in homes:
                last[h] = len(events) - 1
        return events, which


def _future(events, p, stop):
    after = {p}
    for i in range(p + 1, stop):
        if any(j in after for j in events[i][5]):
            after.add(i)
    return after


def _auc(score, label):
    """Share of (ordered, unordered) pairs that the score ranks correctly."""
    order = np.argsort(score)
    ranks = np.empty(len(score))
    ranks[order] = np.arange(1, len(score) + 1)
    pos = label.sum()
    neg = len(label) - pos
    if pos == 0 or neg == 0:
        return None
    return float((ranks[label].sum() - pos * (pos + 1) / 2) / (pos * neg))


def _run(args):
    finest, levels, sweeps, seed, spans, samples, sources = args
    tower = Tower(finest, levels)
    events, which = tower.events(sweeps, seed)
    rng = random.Random(f"tower-pairs/{seed}")
    n, per = len(events), len(tower.actors)
    direction = np.array([a[4] for a in tower.actors])
    depth = np.array([a[5] for a in tower.actors])
    # 1 · ordered share inside intervals
    rows = []
    for span in spans:
        got = tries = 0
        while got < samples and tries < 60 * samples:
            tries += 1
            p = rng.randrange(n // 5, n - int(span * per) - per)
            q = p + int(span * per) + rng.randrange(per)
            out = interval(events, p, q)
            if out is None or out[0] < 30:
                continue
            m, related, touched = out
            rows.append((span, m, related / (m * (m - 1) / 2), touched / tower.n_nodes))
            got += 1
    # 2 · cones and lapses
    horizon = int(max(spans) * per) + per
    cone = []          # (lapse in sweeps, angle, hyperbolic distance, ordered)
    lapse = {}
    sc = tower.screens[finest]
    centres = sc.home_centres()
    base = tower.offset[finest]
    finest_theta = math.sqrt(0.2) / 2**finest
    for _ in range(sources):
        p = rng.randrange(n // 5, n - horizon - 1)
        after = _future(events, p, p + horizon)
        kp = which[p]
        sample = rng.sample(range(p + 1, p + horizon), min(600, horizon - 1))
        for j in sample:
            kj = which[j]
            cosang = float(np.clip(direction[kp] @ direction[kj], -1, 1))
            ch = math.cosh(depth[kp]) * math.cosh(depth[kj]) - math.sinh(depth[kp]) * math.sinh(depth[kj]) * cosang
            cone.append(((j - p) / per, math.acos(cosang), math.acosh(max(1.0, ch)), j in after))
        # lapse to finest homes, when the source is a finest home's own check
        if tower.actors[kp][0] == "home" and tower.actors[kp][1] == finest:
            src = tower.actors[kp][2]
            first = {}
            for i in sorted(after):
                for h in events[i][4]:
                    if h >= base and h - base not in first:
                        first[h - base] = (i - p) / per
            for h, t in first.items():
                if h == src:
                    continue
                hops = math.acos(float(np.clip(centres[src] @ centres[h], -1, 1))) / (2 * finest_theta)
                key = 2 ** round(math.log2(max(hops, 1)))
                lapse.setdefault(key, []).append(t)
    return rows, cone, {k: (float(np.mean(v)), len(v)) for k, v in lapse.items()}, per, tower.n_nodes


def reading(pool, finest, levels, sweeps, seeds, spans, samples, sources):
    jobs = [(finest, levels, sweeps, f"{finest}/{levels}/{s}", spans, samples, sources) for s in range(seeds)]
    parts = list(pool.map(_run, jobs))
    rows = [r for part in parts for r in part[0]]
    cone = np.array([c for part in parts for c in part[1]], float)
    out = dict(
        finest_homes=20 * 4**finest, levels_that_check=levels if levels is not None else list(range(finest + 1)),
        observers=parts[0][4], answers_per_sweep=parts[0][3], runs=seeds,
    )
    by_span = {}
    for span in spans:
        got = [r for r in rows if r[0] == span]
        if got:
            f = float(np.mean([r[2] for r in got]))
            by_span[str(span)] = dict(
                intervals=len(got), mean_records_inside=round(float(np.mean([r[1] for r in got])), 1),
                share_of_observers_touched=round(float(np.mean([r[3] for r in got])), 3),
                ordered_share=round(f, 4), flat_dimension_with_this_share=round(dimension_from_fraction(f), 2))
    out["ordered_share_by_interval_length_in_sweeps"] = by_span
    # cone tests with one speed: score = distance - speed * lapse
    label = cone[:, 3] > 0.5
    t = cone[:, 0]
    result = {}
    for name, dist in (("sphere alone (angle)", cone[:, 1]), ("space of caps (hyperbolic distance)", cone[:, 2])):
        best = None
        for speed in np.geomspace(dist.max() / t.max() / 20, dist.max() / max(t.min(), 1e-3), 200):
            for shift in (0.0,):
                predicted = dist <= speed * t + shift
                acc = float((predicted == label).mean())
                if best is None or acc > best[0]:
                    best = (acc, float(speed))
        result[name] = dict(best_share_of_pairs_classified_by_one_speed=round(best[0], 4), speed=round(best[1], 4),
                            ranking_quality=round(_auc(-(dist / t), label), 4))
    result["ordered_share_of_sampled_pairs"] = round(float(label.mean()), 4)
    out["cone"] = result
    lapse = {}
    for part in parts:
        for k, (mean, count) in part[2].items():
            lapse.setdefault(k, []).append((mean, count))
    out["mean_lapse_in_sweeps_by_separation_in_finest_homes"] = {
        str(int(k)): round(sum(m * c for m, c in v) / sum(c for m, c in v), 3) for k, v in sorted(lapse.items())
    }
    return out


def main(path, finest=3, workers=4):
    t0 = time.time()
    out = dict(law="Double Check, settled sphere", reading="calculation on the settled schedule")
    with ProcessPoolExecutor(workers) as pool:
        out["one level"] = reading(pool, finest, [finest], 40, workers, (2, 4, 8), 30, 40)
        print("one level", round(time.time() - t0), flush=True)
        out["every level"] = reading(pool, finest, None, 40, workers, (2, 4, 8), 30, 40)
        print("every level", round(time.time() - t0), flush=True)
    out["seconds"] = round(time.time() - t0, 1)
    with open(path, "w") as f:
        json.dump(out, f, indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 3, int(sys.argv[3]) if len(sys.argv) > 3 else 4)
