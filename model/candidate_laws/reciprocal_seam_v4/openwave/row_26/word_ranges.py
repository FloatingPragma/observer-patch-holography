"""Leading field returns beside the five-holder contact comparison."""

from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
import json
from math import sqrt
from pathlib import Path

from . import shared_relays, word_angles
from ..joint_field.vacuum import source

OUT = Path(__file__).with_suffix(".json")
CORE = 105
RIM = (103, 104, 109, 113, 115, 154, 159, 182, 190, 260)
CONTROL = 106


def chart():
    return source.sphere_chart("level4", "registered", *source.archive(4))


def neighbours(c, f):
    return Counter(g for j in c.curl[f] for g, _ in c.sides[j] if g != f)


def leading(c, a, b):
    """First flux at b from unit potential at a, followed by a unit mirror."""
    x, y = neighbours(c, a), neighbours(c, b)
    if x[b]:
        return 2, F(x[b], 3) ** 2
    h = sum(F(x[j] * y[j], 27) / c.areas[j] for j in x.keys() & y.keys())
    assert h > 0
    return 4, h * h


def tetra(k):
    """Three distinct squared edges, radius, area, volume, all squared."""
    a = F(14, 25)
    sq = [(a * k) ** 2, (a / k) ** 2, a**2]
    return dict(
        edges=[4 * (x + y) for x, y in combinations(sq, 2)],
        radius=sum(sq),
        area=64 * sum(x * y for x, y in combinations(sq, 2)),
        volume=F(64, 9) * a**6,
    )


def read():
    c = chart()
    info = shared_relays.preparation(4)
    previous = word_angles.OUT.read_bytes()
    assert json.loads(previous)["chart"] == info
    incident = [j for j, ends in enumerate(c.seams) if set(ends) & set(info["holders"])]
    assert len(incident) == 6
    assert all(c.sides[j] == ((CORE, 1), (CORE, -1)) for j in incident)
    assert c.areas[CORE] == 13
    owners = [482]
    for f in (*RIM, CONTROL):
        joint = min(c.curl[f].keys() & c.curl[CORE].keys())
        owners.append(next(i for i in c.seams[joint] if i not in owners))
    assert len(set(owners)) == len(owners)
    assert any(482 in c.seams[j] for j in c.curl[CORE])
    pairs = {}
    for a, b in combinations((CORE, *RIM), 2):
        counts, echo = leading(c, a, b)
        assert counts == (2 if a == CORE else 4)
        pairs[f"{a}-{b}"] = [counts, str(echo)]
    controls = {}
    for a in (CORE, RIM[0]):
        k, r = leading(c, a, CONTROL)
        controls[str(a)] = [k, str(r)]
    assert controls[str(CORE)] == pairs["105-104"]
    assert controls[str(RIM[0])][0] == 2
    k = F(21, 20)
    derivative = (
        8
        * (0.56**2)
        * (float(k) - float(k) ** -3)
        / sqrt(1 + float(k) ** 2 + float(k) ** -2)
    )
    return dict(
        chart=info,
        angles_sha256=sha256(previous).hexdigest(),
        holders_incident_seams=incident,
        aperture=[CORE, *RIM, CONTROL],
        owners=owners,
        common_face_area=str(c.areas[CORE]),
        central_nonzero_edges=len(c.curl[CORE]),
        pairs=pairs,
        control=controls,
        examples={
            str(s): {
                q: [str(a) for a in t] if isinstance(t, list) else str(t)
                for q, t in tetra(s).items()
            }
            for s in (F(1), k)
        },
        example_losses=[round(derivative / i, 12) for i in (100, 20)],
        proper_area_loss=None,
        proper_tick=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
