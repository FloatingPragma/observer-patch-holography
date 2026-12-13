"""What must change within a sweep if the actual visit cost is low?"""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import filtered_split as f
from . import protected_split as p

# A proposed witness from a linear program. Only the integer check is used.
# Order is lexicographic on (bond, lesser charge, greater charge, prior cut).
WEIGHTS = np.fromstring(
    "30,19,-20,0,119,47,0,10,0,0,-143,64,0,0,240,155,-172,"
    "0,0,-6,-8,-19,0,-69,52,-261,-60,87,0,0,-37,375,271,-61,"
    "-137,0,0,-26,-3,-25,-27,100,0,0,-220,-67,137,-375,-174,8,45,"
    "0,0,0,-150,402,50,-25,-22,0,0,-33,19,-22,-44,16,93,0,"
    "0,67,-348,-194,16,217,-282,-72,0,0,108,0,-45,-191,176,6,0,"
    "0,0,0,-49,10,0,-41,0,0,0,0,0,0,191,-317,-107,94,"
    "302,-176,0,0,0,76,2,-82,-409,127,0,0,0,0,-46,-6,-8,"
    "-19,3,0,0,0,-22,75,290,-225,-24,177,325,-46,0,0,137,34,"
    "-299,-375,51,0,0,-54,-3,-25,-27,25,0,0,-59,0,171,375,-137,"
    "64,170,0,0,164,-187,-262,0,0,19,-22,-44,0,0,-110,43,254,"
    "-45,90,0,-62,-184,0,0,-41,0,-79,131,14,-63,-19,13",
    sep=",",
    dtype=int,
)


def classes(cuts):
    charges = np.diff(cuts, axis=1, prepend=0)
    a, b = charges[:, :-1], charges[:, 1:]
    prior = cuts[:, :-1] - a
    labels = np.stack(
        (
            np.broadcast_to(np.arange(11), a.shape),
            np.minimum(a, b),
            np.maximum(a, b),
            prior,
        ),
        axis=-1,
    )
    return labels, np.sign(b - a), (prior + a) ** 2 - (prior + b) ** 2


def certificate(cuts):
    labels, sign, change = classes(cuts)
    use = sign != 0
    groups, index = np.unique(labels[use], axis=0, return_inverse=True)
    assert len(groups) == len(WEIGHTS) and max(abs(WEIGHTS)) <= 409
    coefficient = np.zeros_like(change)
    coefficient[use] = WEIGHTS[index]
    scaled = (
        3200 * (cuts**2).sum(axis=1)
        + 432 * 157 * (change != 0).sum(axis=1)
        - 675 * (sign * coefficient).sum(axis=1)
    )
    assert len(scaled) == 13860 and scaled.min() > 6 * 86400
    assert np.max(abs(change)) <= 36
    return int(scaled.min())


def settings(data):
    labels, sign, change = classes(data[3])
    for k in range(11):
        active = next(j for j, layer in enumerate(p.LAYERS) if k in layer)
        parked = next(
            j for j, layer in enumerate(p.LAYERS) if all(abs(i - k) > 1 for i in layer)
        )
        selected = np.flatnonzero(sign[:, k] == 1)
        other = p.e.m.release.block(k, p.G, *data)[2][selected]
        for g in np.unique(labels[selected, k], axis=0):
            keep = (labels[selected, k] == g).all(1)
            x, y = selected[keep], other[keep]
            delta = int(change[x[0], k])
            assert np.all(change[x, k] == delta)
            yield g, active, parked, delta, x, y


def vector(v, x, y):
    a, b = v[x], v[y]
    z = 2 * np.vdot(a, b)
    return np.array([z.real, z.imag, np.vdot(a, a).real - np.vdot(b, b).real])


def read(mounted=False):
    chart = p.e.m.route(12, mounted)
    raw = Path(f.__file__).with_suffix(".json").read_bytes()
    ref = json.loads(raw)
    assert chart["layers"] == list(map(list, p.LAYERS))
    assert ref["manifest"] == p.e.m.source(mounted)[0]["manifest_sha256"]
    data, launch = p.layout()
    prices = tuple(p.costs(data))
    a = p.prepare(data, launch, prices)[0]
    b = f.filter_frame(data, a)
    v = f.fourth_frame(data, b)[:, 5:6].copy()
    step = p.advance(data)
    turns, _ = p.e.projection()
    tag = np.eye(5)
    for j in (0, 2, 4):
        tag = tag @ (np.eye(5) + turns[j]) / 2
    inputs = []
    tags = []
    static = sum(prices)
    common = float(np.vdot(v, static @ v).real)
    visited = 0
    for n in range(5):
        x = v.reshape(-1, 5).copy()
        inputs.append(x)
        tags.append(float(np.linalg.norm(x @ tag.T) ** 2))
        if n < 4:
            visited += float(np.vdot(v, prices[n] @ v).real)
            step(v, n)
    strongest = None
    for key, active, parked, delta, left, right in settings(data):
        z = np.array([vector(x, left, right) for x in inputs])
        for j in [active, parked]:
            d = delta / 216
            g = p.G if j == active else 0.0
            if g == 0 and d == 0:
                continue
            axis = np.array([-g, 0, d])
            theta = 2 * np.linalg.norm(axis)
            axis /= np.linalg.norm(axis)
            u = z[j]
            expected = u * np.cos(theta) + np.cross(axis, u) * np.sin(theta)
            expected += axis * (axis @ u) * (1 - np.cos(theta))
            np.testing.assert_allclose(z[j + 1], expected, atol=1e-13, rtol=0)
        if delta:
            rates = (1 + z[:, 1]) / 2
            diff = abs(rates[parked + 1] - rates[parked])
            if strongest is None or diff > strongest[0]:
                strongest = (
                    diff,
                    dict(
                        group=key.tolist(),
                        active=active,
                        parked=parked,
                        square_difference=delta,
                        quarter=rates.tolist(),
                        in_phase=((1 + z[:, 0]) / 2).tolist(),
                        orientation=((1 + z[:, 2]) / 2).tolist(),
                    ),
                )
    return dict(
        **chart,
        manifest=ref["manifest"],
        filtered_sha256=sha256(raw).hexdigest(),
        integer_minimum=certificate(data[3]),
        denominator=86400,
        column=6,
        tag=tags,
        common_binary=common / 32,
        visit_binary=visited / 32,
        example=strongest[1],
    )


if __name__ == "__main__":
    p.e.cli(read, __file__)
