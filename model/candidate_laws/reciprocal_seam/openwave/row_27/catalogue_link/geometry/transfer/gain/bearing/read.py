"""Three calibrated receivers of the same free opening at 1054."""

import argparse
from hashlib import sha256
import json
from math import degrees, atan2, sqrt
from pathlib import Path

import sympy as s

from model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.transfer.support.static.release import (
    read as release,
)
from .. import read as gain

HERE = Path(__file__).parent
STATIONS = (1049, 916, 919)
ARMS = {
    "low": (False, ()),
    "high": (True, ()),
    "low-1042": (False, (1042,)),
    "low-936": (False, (936,)),
}


def frame(edges, F, x):
    # Order contacts by the oriented cycle of the three adjacent faces.
    directed = {}
    for i, pair in enumerate(edges):
        if x in pair:
            sign = 1 if x == pair[0] else -1
            row = list(sign * F[i, :])
            assert row.count(1) == row.count(-1) == 1
            directed[row.index(1)] = (row.index(-1), i, sign)
    assert len(directed) == 3
    a = min(directed, key=lambda k: directed[k][1])
    b = directed[a][0]
    c = directed[b][0]
    assert directed[c][0] == a and len({a, b, c}) == 3
    return [(k, *directed[k][1:]) for k in (a, b, c)]


def calibrate(edges, F, stock, frames):
    pilots = {}
    delivered = {}
    for f in sorted({k for frame in frames.values() for k, _, _ in frame}):
        ring = dict(edges[i][:: int(z)] for i, z in enumerate(F[:, f]) if z)
        assert len(ring) == sum(abs(z) for z in F[:, f])
        x = next(
            i
            for i, j in ring.items()
            if abs(release.Q[stock[i]] - release.Q[stock[j]]) == 1
        )
        path = [x]
        for _ in range(len(ring) - 1):
            path.append(ring[path[-1]])
        assert ring[path[-1]] == x and len(set(path)) == len(ring)
        word = gain.parent.transposition(path[:2]) + gain.parent.transposition(
            path[1:] + path[:1]
        )
        if gain.parent.execute(stock, edges, word)[2] == -F[:, f]:
            word.reverse()
        for sign in (-1, 1):
            final, tag, pulse = gain.parent.execute(stock, edges, word[::sign])
            assert final == stock and all(i == j for i, j in tag.items())
            assert pulse == sign * F[:, f]
        delivered[f] = pulse
        pilots[f] = dict(rim=path, reverse=word[0] != (path[0], path[1]))
    for frame in frames.values():
        raw = s.Matrix(
            [[sign * delivered[g][i] for g, _, _ in frame] for _, i, sign in frame]
        )
        assert raw.T * raw == 3 * s.eye(3) - s.ones(3)
    return {str(f): v for f, v in pilots.items()}


def flight(F, A, w):
    mag = s.zeros(F.cols, 1)
    samples = []
    for _ in range(2):
        # Check complete support before each propagation.
        assert all(sum(abs(z) for z in F[i, :]) == 2 for i, e in enumerate(w) if e)
        mag = mag - A.inv() * F.T * w / 3
        new = w + F * mag / 3
        samples.append((w, new, mag))
        w = new
    return samples


def first(samples, frame):
    for n, (prev, now, mag) in enumerate(samples, 1):
        E = s.Matrix([sg * now[i] for _, i, sg in frame])
        B = s.Matrix([mag[f] for f, _, _ in frame])
        assert not any(prev[i] for _, i, _ in frame)
        if not any(E):
            assert not any(B)
            continue
        # Signed flow in units of 1/36. At first arrival it is a local gradient.
        J = s.Matrix([E[i] * (B[i] + B[(i + 1) % 3]) / 6 for i in range(3)])
        assert not sum(J) and any(J)
        assert all(18 * J[i] == B[i] ** 2 - B[(i + 1) % 3] ** 2 for i in range(3))
        return dict(
            first=n, E=list(map(str, E)), B=list(map(str, B)), J=list(map(str, J))
        )
    raise ValueError("missing mark")


def turn(low, high):
    u, v = [s.Matrix([s.Rational(a) for a in r["J"]]) for r in (low, high)]
    dot = u.dot(v)
    orientation = sum(u.cross(v))
    angle = degrees(atan2(float(orientation) / sqrt(3), float(dot)))
    return dict(dot=str(dot), triple=str(orientation), degrees=round(angle, 8))


def run(collider=None):
    data = json.loads(release.OUT.read_bytes())
    assert data == release.run(collider)
    halo = release.static.leak.halo
    for key, p in (("geometry", halo.PARENT), ("halo", halo.HALO)):
        assert sha256(p.read_bytes()).hexdigest() == data[key]
    if collider:
        base = halo.r.archive(collider)
        assert base == json.loads(halo.PARENT.read_bytes())
        assert halo.archive(base, collider) == json.loads(halo.HALO.read_bytes())
    edges, D, F, A = release.chart()
    frames = {str(x): frame(edges, F, x) for x in STATIONS}
    receipts = {}
    for arm, (high, block) in ARMS.items():
        openings = data["events"][arm]["openings"]
        emitter, y = next(pair for pair in openings if pair[0] == 1054)
        stock, _ = release.setup(edges, D, high, False, block, still=True)
        pilots = calibrate(edges, F, stock, frames)
        pulse = s.zeros(len(edges), 1)
        release.put(pulse, edges, emitter, y, 3)
        samples = flight(F, A, pulse)
        readings = {x: first(samples, f) for x, f in frames.items()}
        receipts[arm] = dict(exit=y, calibrations=pilots, readings=readings)
    arms = {k: v["readings"] for k, v in receipts.items()}
    assert arms["low-1042"] == arms["high"] and arms["low-936"] == arms["low"]
    turns = {x: turn(arms["low"][x], arms["high"][x]) for x in frames}
    assert [turns[x]["degrees"] for x in frames] == [120, 13.89788625, 13.89788625]
    return dict(
        manifest_sha256=data["manifest_sha256"],
        geometry=data["geometry"],
        halo=data["halo"],
        release_sha256=sha256(release.OUT.read_bytes()).hexdigest(),
        receivers={
            x: dict(
                faces=[k for k, _, _ in f],
                peers=[edges[i][1 if sg == 1 else 0] for _, i, sg in f],
            )
            for x, f in frames.items()
        },
        arms=receipts,
        turns=turns,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--collider", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = run(args.collider)
    if args.verify:
        assert result == json.loads((HERE / "readings.json").read_text())
        print("Verified three signed turns and two same-price controls.")
    else:
        print(json.dumps(result, indent=2))
