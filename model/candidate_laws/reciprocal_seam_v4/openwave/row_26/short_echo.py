"""Read the three contact rates after one local reset and two visits."""

from hashlib import sha256
import json
from pathlib import Path
import numpy as np
from . import mechanical_wall as wall, one_visit
from ..row_27 import local_contrast

OUT = Path(__file__).with_suffix(".json")
UNIT = 1728
SEND = 2
D = np.array([[9, 9, 9], [87, 66, 45], [333, 186, 105]])


def prepare(z, ray):
    # Keep distinct columns for the three discarded colours. No postselection.
    old = z.reshape(9, 3, 27, -1)
    return np.einsum("abcd,f->afcbd", old, ray).reshape(729, -1)


def hit(z, site, ray):
    v = np.moveaxis(z.reshape((3,) * 6 + (-1,)), site, 0).reshape(3, -1)
    return np.linalg.norm(ray.conj() @ v) ** 2


def observe(z):
    rows = []
    for basis in one_visit.bases():
        for ray in basis.T:
            x = prepare(z, ray)
            a, b = wall.turn(x, wall.A), wall.turn(x, wall.B)
            ab, ba = wall.turn(a, wall.B), wall.turn(b, wall.A)
            rows.append(
                [
                    hit(ab, 0, ray),
                    hit(ba, SEND, ray),
                    hit(ab, SEND, ray),
                    hit(ba, 4, ray),
                    hit(a, 0, ray),
                    hit(b, 4, ray),
                ]
            )
    return np.mean(rows, axis=0)


def decode(h):
    a, b, c = h[:3]
    o = 4 * a - 5 / 3
    return np.array([o, 8 * b - 10 / 3 - o, 8 * c - 10 / 3 - o])


def pack(x):
    y = np.asarray(x) * UNIT
    assert abs(y - np.rint(y)).max() < 2e-8
    return np.rint(y).astype(int).tolist()


def relabel(z, colors):
    perm = np.asarray(colors)[wall.WORDS].T @ (3 ** np.arange(5, -1, -1))
    return z[np.argsort(perm)]


def read():
    guide = Path(wall.OUT)
    chart = json.loads(guide.read_bytes())["chart"]
    assert chart["holders"] == list(wall.s.PATH) and chart["bridges"] == [True] * 5
    cases = dict(wall.launches())
    cases["interchanged"] = relabel(cases["inner"], [1, 0, 2])
    cases["third"] = relabel(cases["inner"], [0, 2, 1])
    h = {k: observe(z) for k, z in cases.items()}
    ref = decode(h["dephased"])
    rows = {}
    for k, hit_rates in h.items():
        o = decode(hit_rates)
        rows[k] = dict(
            hits=pack(hit_rates),
            rates=pack(o),
            regions_from_dephased=pack(D @ (o - ref)),
        )
    phases = {}
    for name, order in [
        ("inner", [0, 1, 2]),
        ("interchanged", [1, 0, 2]),
        ("third", [0, 2, 1]),
    ]:
        response = local_contrast.contrast(local_contrast.trials(cases[name]))
        ref_trial = local_contrast.trials(relabel(cases["dephased"], order))
        phases[name] = (response - local_contrast.contrast(ref_trial))[3, 0]
    return dict(
        chart=chart,
        guide_sha256=sha256(guide.read_bytes()).hexdigest(),
        units_per_one=UNIT,
        rows=rows,
        xy_change_at_288={k: pack(v) for k, v in phases.items()},
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(read(), indent=2) + "\n")
