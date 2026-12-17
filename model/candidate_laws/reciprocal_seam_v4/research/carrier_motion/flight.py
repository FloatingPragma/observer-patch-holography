"""Fresh v4 colour releases. Generate only calibrated receiver records."""

import json
from itertools import pairwise

import numpy as np

from ...charts import booked_generators
from ...dynamics import Sector
from .registration import GUIDE, HERE

QUESTIONS = {152: (0, 1, 4), 153: (5, 8, 9)}
TICKS = 29


def guide():
    row = json.loads((HERE / "registration.json").read_bytes())[1]
    assert row["level"] == 2 and tuple(row["guide"]["names"]) == GUIDE
    return row["guide"]


def apparatus(origin, colour, reverse=False):
    # The compensating lower is at 158. Positive spectators at 146 and
    # 159 each feed one unit to 158, as does the guide through 153.
    labels = {i: colour if i == origin else 0 for i in GUIDE}
    p = guide()["priorities"]
    ids = sorted(range(4), key=p.__getitem__, reverse=reverse)
    edges = [(GUIDE[k], GUIDE[k + 1]) for k in ids]
    flux = [int(GUIDE.index(origin) <= k) for k in ids]
    s = Sector(edges, labels, flux)
    assert dict(zip(s.owners, s.exterior, strict=True)) == {
        i: int(i == 153) for i in GUIDE
    }
    return s


def reports(origin, ticks=TICKS, reverse=False):
    # Read each component of the delivered colour. Distinct colours
    # carry the same charge and the same external electric phase.
    components = []
    for colour in (1, 2, 3):
        s = apparatus(origin, colour, reverse)
        names = [s.owners[w.index(colour)] for w in s.words]
        order = [names.index(i) for i in GUIDE]
        amp = np.array([s.evolve(t)[order] for t in range(ticks + 1)])
        components.append(amp)
    delivered = np.stack(components, axis=-1)
    electric = np.array(s.fluxes)[order][:, [s.edges.index(e) for e in pairwise(GUIDE)]]
    arrivals = np.abs(delivered[:, :, 0]) ** 2
    return delivered, arrivals @ electric


def spectrum():
    p = booked_generators()[:, :3, :3]
    np.testing.assert_allclose(p @ p, p, atol=1e-12)
    return p


def analyse(projectors, rho, amplitude):
    # Two separate terminal settings. Do not discard nonarrival trials.
    received = amplitude[:, None] * rho * amplitude.conj()[None, :]

    def rates(effects):
        values = np.einsum("aij,ji->a", effects, received).real
        values[np.abs(values) < 1e-15] = 0
        return values.round(14).tolist()

    return {
        "arrival": round(float(np.trace(received).real), 14),
        "plus": rates(projectors),
        "minus": rates(projectors.conj()),
    }


def normal_launch(projectors):
    # The two first outgoing axes span the same plane as 2 and 0.
    # The extreme eigenfilter of their commutator needs no third contact.
    j = projectors - projectors.conj()
    a, b = j[2], j[0]
    values, states = np.linalg.eigh(1j * (a @ b - b @ a))
    assert values[-1] > 0.8
    v = states[:, -1]
    return np.outer(v, v.conj())


def firsts(delivered):
    return [
        int(np.flatnonzero(abs(a[:, 0]) > 1e-12)[0])
        for a in delivered.transpose(1, 0, 2)
    ]


def run():
    p = spectrum()
    runs = {}
    for origin, axes in QUESTIONS.items():
        delivered, field = reports(origin)
        first = firsts(delivered)
        trial = {}
        for name, moment, a in zip(
            GUIDE, first, delivered.transpose(1, 0, 2), strict=True
        ):
            trial[str(name)] = {
                "first": moment,
                "axes": [analyse(p, p[m], a[moment]) for m in axes],
            }
            if origin == 152:
                trial[str(name)]["normal"] = analyse(p, normal_launch(p), a[moment])
        late = abs(delivered[:, :, 0]) ** 2
        runs[str(origin)] = {
            "axes": list(axes),
            "stations": trial,
            "terminal_probability": late.round(14).tolist(),
            "electric": field.round(14).tolist(),
            "reverse_order_first": firsts(reports(origin, reverse=True)[0]),
        }
    return {
        "registration": "registration.json",
        "guide": guide(),
        "instrument": "Fresh matched writes. Signed tests on a delivered colour, separate copies per setting. Misses included.",
        "outside_to_158": [153, 146, 159],
        "origins": runs,
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=1, allow_nan=False))
