"""Matter hands at vertices and phase echoes at surrounding stations."""

from collections import defaultdict
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ..boundary import HEIGHT, KAPPA, TAGS
from ..sphere import SEED, Survey, Vacuum
from ..cone.lattice import VERTICES

HERE = Path(__file__).resolve().parent
COUNTER = 10**10


def geometry(s, f):
    # Orient a hexagon by the two shared owners at each neighbour.
    packet = [u for u in s.faces if f in s.faces[u]]
    k = s.tri[f][1]
    x = np.array(
        [(s.coords[u][0] / 2, (s.coords[u][1] / 3 - k) * HEIGHT) for u in packet]
    )
    order = np.argmin(
        np.linalg.norm(x[None, :, :] - VERTICES[:, None, :], axis=2), axis=1
    )
    assert np.allclose(x[order], VERTICES)
    return [int(packet[i]) for i in order]


def adjacent(s, f, packet):
    out = []
    for j, v in enumerate(packet):
        u = packet[j - 1]
        (other,) = s.faces[u].intersection(s.faces[v]) - {f}
        ring = [v, u]
        while len(ring) < 6:
            (w,) = [
                int(a) for a in s.g[ring[-1]] if a != ring[-2] and other in s.faces[a]
            ]
            ring.append(w)
        assert len(set(ring)) == 6 and v in s.g[ring[-1]]
        out.append((other, np.roll(ring, j + 2).tolist()))
    return out


def one(vac, u, v):
    # The off-diagonal shift on a single edge is exactly unitary. Each
    # sample below includes both arrivals and all field outcomes.
    z = vac.kick(u, v)
    return float(z @ z)


def rates(vac, packet):
    """The right outer edge of each corner and its two incident sides."""
    tips = []
    for v in packet:
        (tip,) = set(vac.graph[v]) - set(packet)
        tips.append(tip)
    ring = [one(vac, packet[i - 1], v) for i, v in enumerate(packet)]
    out = [one(vac, v, w) for v, w in zip(packet, tips, strict=True)]
    edges = np.array([ring, out])
    records = {}
    for q in TAGS:
        F = np.exp(-q * q * edges / (4 * KAPPA))
        # Incident charge amplitudes proportional to (1, ±i).
        records[str(q)] = {
            name: np.rint(COUNTER * (1 + F * np.sin(t)) / 2).astype(int).tolist()
            for name, t in (("quarter", np.pi / 2), ("half", np.pi), ("one", 1.0))
        }
        records[str(q)]["reversed"] = (
            np.rint(COUNTER * (1 - F) / 2).astype(int).tolist()
        )
    return dict(tips=tips, samples=records)


def velocity(vac, packet):
    # Three controlled matchings, followed by recombination. Observer
    # bins are the joint flag and bright-port success and its complement.
    pos = dict(zip(packet, VERTICES, strict=True))
    axes = np.array([[1.0, 0.0], [0.0, 1.0], [1 / np.sqrt(2), 1 / np.sqrt(2)]])
    arrivals = defaultdict(list)
    sides = [(packet[i], packet[(i + 1) % 6]) for i in range(6)]
    outward = []
    for a in packet:
        (b,) = set(vac.graph[a]) - set(packet)
        assert b not in pos
        pos[b] = 2 * pos[a]
        outward.append((a, b))
    for pairs in (sides[::2], sides[1::2], outward):
        assert len(set(v for pair in pairs for v in pair)) == 2 * len(pairs)
        for v, w in pairs:
            assert w in vac.graph[v]
            arrivals[w].append(v)
            if w in packet:
                arrivals[v].append(w)
    assert len(arrivals) == 12
    result = {q: np.zeros(3) for q in TAGS}
    for w, senders in arrivals.items():
        for a in senders:
            for b in senders:
                z = vac.kick(a, w) - vac.kick(b, w)
                fa = np.sqrt(3) * axes @ (pos[a] - pos[w])
                fb = np.sqrt(3) * axes @ (pos[b] - pos[w])
                assert max(abs(fa)) <= 1 + 1e-14 and max(abs(fb)) <= 1 + 1e-14
                # 1/6 for the initial amplitudes, 1/9 for splitting
                # into three matchings and recombining at the bright port.
                for q, P in result.items():
                    P += fa * fb * np.exp(-q * q * (z @ z) / (4 * KAPPA)) / 54
    assert all(min(P) >= 0 and max(P) <= 1 for P in result.values())
    return {
        str(q): np.rint(COUNTER * P).astype(int).tolist() for q, P in result.items()
    }


def acquire():
    s = Survey(4)
    vac = Vacuum(s.full)
    table = {}
    for n in (2, 4, 6, 8):
        f = s.reverse[0, n]
        packet = geometry(s, f)
        near = [
            dict(face=i, packet=p, echo=velocity(vac, p))
            for i, p in adjacent(s, f, packet)
        ]
        table[str(f)] = dict(
            depth=n,
            packet=packet,
            edges=rates(vac, packet),
            nearby=near,
            centre_echo=velocity(vac, packet),
        )
    manifest = (HERE.parents[3] / "runs/manifest.json").read_bytes()
    info = json.loads(manifest)
    assert info["release"] == "20261203-electric-seams-v1"
    data = next(r for r in info["runs"] if r["seed"] == SEED and r["level"] == 4)
    return dict(
        level=4,
        seed=SEED,
        release=info["release"],
        manifest_sha256=sha256(manifest).hexdigest(),
        archive_sha256=data["archive_sha256"],
        counter=COUNTER,
        stations=table,
    )


if __name__ == "__main__":
    print(json.dumps(acquire(), indent=2, allow_nan=False))
