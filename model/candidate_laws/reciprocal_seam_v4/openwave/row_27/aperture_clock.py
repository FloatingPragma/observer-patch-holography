"""Two disjoint mirrors and one two-port transceiver on the registered fork."""

from argparse import ArgumentParser
import json
from pathlib import Path

import sympy as sp

from . import fork_light as f
from .shared_light import H

OUT = Path(__file__).with_suffix(".json")
R = 1549365868
PORTS = [(H, 8), (H, 2), (f.P, 8), (R, 10)]


def chart(read):
    """Close the apertures and all potential intermediates of a shortest far leg."""

    def back(d):
        a, p = d
        return read(a)[p][0], f.OTHER[p]

    faces = []
    idx = {}

    def add(d):
        if d not in idx:
            w = f.cells(read, d)
            assert not (idx.keys() & w)
            idx.update(dict.fromkeys(w, len(faces)))
            faces.append(w)

    for d in PORTS:
        assert read(d[0])[d[1]][1]
        add(d)
        add(back(d))
    assert len(faces) == 7
    for d in sorted(faces[5] | faces[6]):
        add(back(d))
    n = len(faces)
    lap = sp.zeros(n)
    for d, i in idx.items():
        j = idx.get(back(d))
        if j is not None:
            assert back(back(d)) == d
        if i != j:
            assert read(d[0])[d[1]][1]
            lap[i, i] += 1
            if j is not None:
                lap[i, j] -= 1
    assert lap == lap.T and lap[:3, 5:7] == sp.zeros(3, 2)
    base = sp.eye(n)
    bank = sp.Matrix.hstack(*(base[:, idx[d]] - base[:, idx[back(d)]] for d in PORTS))
    areas = [len(w) // 6 for w in faces]
    return bank, sp.diag(*areas).inv() / 3, lap


def observables(d, near, far, loop):
    """Cancel common launch/readout matrices and independent scalar mirror gains."""
    p, r, t = (x * d.inv() for x in (near, far, loop))
    norm = p.trace() * r.trace()
    return 1 - (p * r).trace() / norm, t.trace() / (2 * norm)


def calibrate(singles, mixed):
    """Reconstruct in H units. Rows name senders H8,P8,R10. The diagonal is unused."""
    t = sp.Matrix(singles)
    h = t * sp.ones(3, 1) - sp.Matrix(mixed)
    diff = t - h * sp.ones(1, 3)
    if min(h) <= 0 or any(
        diff[i, j] <= 0 for i in range(3) for j in range(3) if i != j
    ):
        raise ValueError("Need strict triangle and positive timing margins")
    c = sp.diag(1, diff[0, 2] / diff[1, 2], diff[0, 1] / diff[2, 1])
    scaled = c * diff
    if scaled[1, 0] != scaled[2, 0]:
        raise ValueError("Disagreement on common turn at H")
    waits = [scaled[(j + 1) % 3, j] - (c * h)[j] for j in range(3)]
    if min(waits) < 0:
        raise ValueError("Negative wait")
    times = [(c * h)[i] / 2 + (c * h)[j] / 2 for i, j in ((0, 1), (0, 2), (1, 2))]
    return {"rates": list(c.diagonal()), "turns": waits, "legs_HP_HR_PR": times}


def report(read):
    old = json.loads(f.OUT.read_bytes())
    extra = {}

    def track(a):
        deck = read(a)
        keys = f.PORTS[:3] if 3 in deck else f.PORTS[3:]
        assert set(deck) == set(keys)
        row = [keys[0]] + [deck[p][0] * (1 if deck[p][1] else -1) for p in keys]
        if str(a) in old["ports"]:
            assert old["ports"][str(a)] == row
        else:
            extra[str(a)] = row
        return deck

    bank, d, lap = chart(track)
    step = 2 * sp.eye(lap.rows) - d * lap / 3
    first = d * bank
    second = step * first
    third = step * second - first
    j, k, late = (bank.T * t for t in (first, second, third))
    assert j[:2, 2:] == sp.zeros(2, 2) and j[2, 3] == 0 and k[:2, 3].is_zero_matrix
    p, r, s = k[:2, 2], late[:2, 3], k[2, 3]
    self = j[:2, :2]
    echoes = (p * p.T, r * r.T, s * (p * r.T + r * p.T))
    area, loop = observables(self, *echoes)
    ids = (0, 2, 3)
    legs = [(i, m) for i in ids for m in ids if i != m]
    delay = {
        (i, m): next(t for t, M in enumerate((j, k, late), 1) if M[i, m])
        for i, m in legs
    }
    singles = [[delay.get((i, m), 0) * 2 for m in ids] for i in ids]
    mixed = [sum(delay.values()) // 2] * 3
    return {
        "manifest_sha256": f.MANIFEST,
        "run": old["run"],
        "seed": old["seed"],
        "apertures": [list(e) for e in PORTS],
        "face_weights": [int(1 / (3 * z)) for z in d.diagonal()],
        "first_at_H": self.tolist(),
        "at_P_2": list(p),
        "at_R_3": list(r),
        "P_R_2": s,
        "P_echo_4": echoes[0].tolist(),
        "R_echo_6": echoes[1].tolist(),
        "mixed_7": echoes[2].tolist(),
        "normalized_area_squared": area,
        "normalized_loop": loop,
        "single_onsets": singles,
        "mixed_onsets": mixed,
        "clock": calibrate(singles, mixed),
        "extra_ports": dict(sorted(extra.items())),
    }


def replay():
    base = json.loads(f.OUT.read_bytes())["ports"]
    extra = json.loads(OUT.read_bytes())["extra_ports"]
    assert not (base.keys() & extra.keys())
    return report(f.cached(base | extra))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--mounted", action="store_true")
    result = report(f.mounted()) if parser.parse_args().mounted else replay()
    print(json.dumps(result, indent=2, default=str))
