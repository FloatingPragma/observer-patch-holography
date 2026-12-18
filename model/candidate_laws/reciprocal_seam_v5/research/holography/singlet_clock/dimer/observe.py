"""Fresh detector draws from the Collider columns. Dates go in a separate key."""

import numpy as np

from .. import records, replay
from . import dates, enclose, guides, prepare

SEED = 2380711


def yes(rng, probability):
    if not -1e-8 <= probability <= 1+1e-8:
        raise ArithmeticError(probability)
    return int(rng.binomial(dates.COPIES, round(float(np.clip(probability, 0, 1)), 9)))


def histogram(rng, p):
    assert abs(p.sum()-1) < 1e-8
    q = np.round(p, 9)
    return rng.multinomial(dates.COPIES, q/q.sum()).tolist()


def clock_laws(guide):
    n = len(guide.homes)
    # First column is a hole, second a single. No charged links.
    table = guides.columns()
    v = np.eye(n, dtype=complex)[:, [0, -1]]
    rows = []
    for _ in range(dates.LAST+1):
        rows.append(abs(v)**2)
        for group in guide.groups:
            i = np.array(group)
            for k, (a, b) in enumerate(((0, 4), (4, 0))):
                exchange = np.column_stack((table[0, a, b], table[0, b, a][::-1]))
                v[i, k], v[i+1, k] = exchange @ np.stack((v[i, k], v[i+1, k]))
    return np.array(rows)


def clocks(rng, guide, stops):
    law = clock_laws(guide)
    tags = rng.permutation(sorted(stops)).tolist()

    def ask(p):
        return dict(home=histogram(rng, p[:, 0]),
                    contact=histogram(rng, p[:, 1].reshape(-1, 2).sum(axis=1)),
                    end=yes(rng, p[-1, 1]))

    return [ask(law[t]) for t in tags], ask(law.mean(axis=0)), tags


def reception(rng, x, y, p, boundary):
    """Separate home copies for each marginal. Contact copies ask only about joint load."""
    assert abs(sum(p)-1) < 1e-8
    close = (x != y) & (abs(x-y) <= 3)
    far = (x >= boundary) & (y >= boundary)
    joint = far & (x != y) & (x//2 == y//2)
    # Each contact asks for load one and charge -3 on its two seats.
    # A coincidence in the independent control is always a failure.
    n = int(x.max())+1
    table = np.zeros((n, n))
    table[x, y] = p
    i = np.arange(boundary, n, 2)
    contact = (table[i, i+1]+table[i+1, i]).sum()
    return dict(close=yes(rng, close @ p), far=yes(rng, (close & far) @ p),
                same=yes(rng, (x == y) @ p), home=yes(rng, joint @ p),
                contact=yes(rng, contact))


def flights(rng, guide, tags):
    n = len(guide.homes)
    boundary, stops = {18: (8, (5, 11)), 96: (48, (30, 60))}[n]
    v = prepare.flight(guide)
    xy = guides.placements(n)
    full = np.indices((n, n)).reshape(2, -1)
    for contrast in (1, -1, 3, 0):
        line = guides.Release(n, contrast)
        for kind in ("free", "independent", "copied"):
            independent = kind == "independent"
            gates = line.gates(guide, independent)
            x, y = full if independent else xy
            u = v
            if independent:
                u = np.zeros((n*n, 2), complex)
                u[xy[0]*n+xy[1]] = v
            if kind == "copied":
                u = abs(u)**2
                gates = [abs(g).power(2) for g in gates]
            for t in range(1, max(stops)+1):
                for gate in gates:
                    u = gate @ u
                if t in stops:
                    prob = u if kind == "copied" else abs(u)**2
                    yield dict(contrast=contrast, kind=kind, tag=tags.index(t),
                               launches=[reception(rng, x, y, col, boundary) for col in prob.T])


def phase_counts(rng, v):
    return [yes(rng, np.linalg.norm(v[:, 0]+factor*v[:, 1])**2/2)
            for factor in (1, -1, 1j, -1j)]


def beats(rng, guide, tags):
    n = len(guide.homes)
    x, y = guides.placements(n)
    even = x % 2 == 0
    for key in enclose.TARGETS:
        if key[0] != len(guide.groups):
            continue
        stops = prepare.stop_lists(key)
        line = guides.Release(n, key[1])
        v = prepare.beats(guide, line)
        gates = line.gates(guide)
        for t in range(max(stops)+1):
            if t in stops:
                assert np.linalg.norm(v.conj().T @ v-np.eye(2)) < 1e-8
                yield dict(contrast=key[1], tag=tags.index(t),
                           charge=phase_counts(rng, v[even]),
                           adjacent=phase_counts(rng, v[even & (y == x+1)]))
            for gate in gates:
                v = gate @ v


def simulate():
    rng = np.random.default_rng(SEED)
    data, key = [], []
    for guide in guides.guides():
        stops = set((5, 11) if guide.level == 202 else (30, 60))
        for setting in enclose.TARGETS:
            if setting[0] == len(guide.groups):
                stops.update(prepare.stop_lists(setting))
        panels, averaged, tags = clocks(rng, guide, stops)
        flight = list(flights(rng, guide, tags))
        beat = list(beats(rng, guide, tags))
        rng.shuffle(flight)
        rng.shuffle(beat)
        data.append(dict(level=guide.level, homes=list(guide.homes), ranks=list(guide.ranks),
                         panels=panels, averaged=averaged, flights=flight, beats=beat))
        key.append(tags)
    return dict(collider=replay.VERSION, manifest=guides.route.lens.stream.PIN,
                copies=dates.COPIES, runs=data), key


if __name__ == "__main__":
    data, key = simulate()
    records.save("dimer/counts.json", data)
    records.save("dimer/key.json", key)
