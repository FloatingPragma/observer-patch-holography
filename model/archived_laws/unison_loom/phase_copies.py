"""Test whether import ancestry can bound all effects on the shared corner meters."""
import json
import numpy as np

from .phase_choice import SEEDS, factors, panels, draws, weights
from .phase_records import HERE, group


def overlaps(mesh):
    # Which pairs of starting homes can feed the same output after one pass?
    n = mesh.n
    cone = np.eye(n, dtype=bool)
    for edges in mesh.visits:
        a, b = mesh.pair[edges].T
        cone[a] = cone[b] = cone[a] | cone[b]
    x = cone.astype(float)
    return x.T @ x > 0


def safe(stock, touch):
    zeros, twos = np.flatnonzero(stock == 0), np.flatnonzero(stock == 2)
    adjacent = touch[np.ix_(zeros, twos)]
    return (zeros[~adjacent.any(1)], twos[~adjacent.any(0)])


def holders(mesh):
    owners = np.zeros((mesh.corners, mesh.n), dtype=bool)
    for corners, edges, _ in mesh.rings:
        owners[corners[:, None], mesh.pair[edges, 0]] = True
        owners[corners[:, None], mesh.pair[edges, 1]] = True
    near = np.eye(mesh.n, dtype=bool)
    a, b = mesh.pair.T
    near[a, b] = near[b, a] = True
    return owners, near


def audit(mesh):
    owners, near = holders(mesh)
    left, right = mesh.pair.T
    far = ~(near[left] | near[right])
    counts = far.astype(float) @ owners.T
    if counts.min() < 1:
        raise ValueError("some reading has no distant copy")
    return dict(seams=len(left), corners=len(owners), minimum=int(counts.min()),
                pairs=int(counts.size))


def eligible(d, gap):
    # Before a seam is repeated, both endpoint loads have been observed at
    # the earlier appointment. Odd parity is invariant under this choice.
    earlier = []
    for t, q in enumerate(d.stock):
        work = q.copy()
        active = np.zeros(len(d.C), dtype=bool)
        for edges in d.mesh.visits:
            i, j = d.mesh.pair[edges].T
            active[edges] = (work[i]+work[j]) % 2 == 1
            work[i] += d.gains[t, edges].astype(int)
            work[j] -= d.gains[t, edges].astype(int)
        earlier.append(active)
    occurred = np.zeros_like(earlier)
    if len(earlier) > gap+1:
        occurred[gap+1:] = np.logical_or.accumulate(earlier[1:-gap])
    return occurred, np.array(earlier)


def run(d, seed, repeat, omit=None):
    rows, events = [], []
    touch = overlaps(d.mesh)
    history, odd = eligible(d, 13)
    for t in range(1, len(d.stock)-1):
        vacant, double = safe(d.stock[t], touch)
        if not (len(vacant) and len(double)):
            continue
        mask = history[t] if repeat else np.ones(len(d.C), bool)
        if omit is not None:
            mask = mask & (d.mesh.pair != omit).all(axis=1)
        if not mask.any():
            continue
        j = draws(d, t, seed, selected=mask)
        if len(j) != 128:
            raise ValueError('continuation proof failed')
        w = weights(d, t)
        # Reward changes in circulation at corners touching an eligible seam.
        corners = np.any(d.C[mask] != 0, axis=0)
        coef = d.C[:, corners] @ np.stack(list(w.values()), axis=1)[corners]
        labels = np.flatnonzero(mask & odd[t])
        rows.append(dict(key=d.key, launch=t+1, scores=dict(zip(w, factors(j @ coef).tolist()))))
        events.append([t+1, int(vacant[0]), int(double[0]), int(corners.sum()), labels.tolist()])
    return rows, events


def compare():
    results = {}
    for level in [1, 2]:
        series = group(level)
        for repeat in (False, True):
            key = f'L{level}-' + ('again' if repeat else 'full')
            doc = {}
            for seed in SEEDS:
                all_rows, records = [], {}
                for d in series:
                    rows, events = run(d, seed, repeat)
                    all_rows += rows
                    records[d.key] = dict(coverage=audit(d.mesh), events=events)
                if not all_rows:
                    continue
                doc[str(seed)] = panels(all_rows)
                doc['intervals'] = len(all_rows)
                doc['records'] = records
            results[key] = doc
    return results


if __name__ == '__main__':
    data = compare()
    (HERE/'phase_copies.json').write_text(json.dumps(data, allow_nan=False)+'\n')
    for tag, doc in data.items():
        if not doc:
            continue
        print(tag, doc['intervals'])
        for case, row in doc[str(SEEDS[0])].items():
            print(case, [round(r['log_e'], 3) for r in row.values()])
