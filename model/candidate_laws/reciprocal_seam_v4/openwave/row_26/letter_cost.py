"""An exact three-visit delivery of a contact completion and its colour score."""

from fractions import Fraction as F
from itertools import pairwise
import json
from math import log
from pathlib import Path

import numpy as np

from ...dynamics import Sector
from . import contact_words as word
from . import six_radii as six

OUT = Path(__file__).with_suffix(".json")
N = 2400
H = F(1, 128)
SCALE = 10**12


def ratio(value):
    q = F(float(value)).limit_denominator(10**6)
    assert abs(float(q) - value) < 1e-13
    return q


def native(chart, sender):
    """An unknown letter on a common reference, chart charges and turns retained."""
    path = chart["holders"]
    edges = list(pairwise(path))
    order = np.argsort(chart["priorities"])
    u = Sector(
        [edges[j] for j in order],
        {v: 1 + int(i == sender) for i, v in enumerate(path)},
        [chart["field"][j] for j in order],
    )
    idx = [path.index(u.owners[x.index(2)]) for x in u.words]
    stops = []
    for n in range(5):
        v = np.zeros(6, complex)
        v[idx] = u.evolve(n)
        rho = np.outer(v, v.conj())
        q, _, pressure, active, _ = six.scores(rho, (n + 1) % 2)
        stops.append(
            dict(
                marker=[ratio(w) for w in abs(v) ** 2],
                Q=ratio(sum(q)),
                sum_pressure=ratio(sum(pressure)),
                active_odd=ratio(sum(active) / 2),
            )
        )
    return stops


def tickets():
    # Terminal preparation of a local sign on copies of the original release.
    # (measured link, preceding isolated turn) -> multiplicities at each radius
    slots = {}
    for site, column in enumerate(six.COUNTS.T):
        if site in (0, 5):
            queries = [((0 if site == 0 else 4, -1), 2)]
        else:
            a = site - (site - 1) % 2
            queries = [((a, -1), 1), ((2 * site - 1 - a, a), 2)]
        for key, weight in queries:
            slots[key] = slots.get(key, 0) + column * weight
    return slots


def site_of_sender(link):
    # Orient the pair so the second reporter is always interior.
    return min(link + 1, 4)


def joint(delta, link, before, meters):
    """Tangent to full (basis, orientation, x, relative y) law at I/729."""
    transform = six.EYE if before < 0 else six.T[before]
    matrix = transform @ delta @ transform.conj().T
    ij = [link, link + 1] if site_of_sender(link) == link + 1 else [link + 1, link]
    # In the one-marker block all other positions contribute to (1,1).
    pair = np.zeros((9, 9), complex)
    pair[np.ix_([3, 1], [3, 1])] = matrix[np.ix_(ij, ij)]
    pair[0, 0] = np.trace(matrix) - np.trace(pair)
    return np.einsum("...ij,ji->...", meters, pair).real


def source_rows():
    raw = json.loads(six.OUT.read_bytes())
    chart = six.chart()
    assert raw["chart"] == chart
    meters = word.effects()[1]
    slots = tickets()
    active = sum(slots.values())
    senders = {j: native(chart, j) for j in range(1, 5)}
    answer = {}
    for name, rho in six.launches():
        # Responses to same, successor, predecessor. No prepared label retained.
        delta = rho - six.EYE / 6
        totals = np.zeros((3, 3))
        deficits = np.zeros(3)
        for (link, before), counts in slots.items():
            d = joint(delta, link, before, meters)
            assert abs(d.sum(axis=(-1, -2))).max() < 1e-13
            station = senders[site_of_sender(link)][3]
            assert station["marker"][site_of_sender(link)] == 0 and station["Q"] == 3
            totals += counts[:, None] * d.sum(axis=-2).mean(axis=(0, 1)) / N
            table = 1 / 9 + float(H) * d
            short = np.stack((table[..., 0] + table[..., 2], table[..., 1]), axis=-1)
            assert table.min() > 0
            deficits += (
                counts
                * (short * np.log(short / np.array([2 / 9, 1 / 9])))
                .sum(axis=(-1, -2))
                .mean()
                / N
            )
        response = []
        for j, (slope, cost) in enumerate(zip(totals, deficits, strict=True), 1):
            same, yes, pred = map(ratio, slope)
            assert same == -2 * yes and pred == yes
            assert yes == F(raw["trials"][name]["moments"][j - 1], raw["unit"] * N * j)
            response.append(
                dict(
                    inside_slope_in_bits=yes,
                    recovered_Q_slope=-3 * yes,
                    blank_same_Q_slope=-3 * same,
                    uniform_blank_Q_slope=-(same + yes + pred),
                    mean_Q_at_plus=F(2 * int(active[j - 1]), N) - 3 * yes * H,
                    short_KL_piconats=round(SCALE * cost),
                )
            )
        answer[name] = response
    return dict(
        chart=chart,
        tickets=N,
        used=list(map(int, active)),
        t=H,
        release={str(k): v for k, v in senders.items()},
        regional=answer,
    )


def read():
    data = source_rows()
    # Untouched inner branch, central comparison (2,3).
    t = H
    yes = F(1, 3) + t / 24
    no = 1 - yes
    marker = data["release"]["3"][3]["marker"]
    data["central_inner"] = dict(
        no=no,
        site_483_marker=no * marker[4],
        Q=3 * no,
        delta_Q=-t / 8,
        delta_short_entropy_linear_piconats=round(float(t) / 24 * log(2) * SCALE),
    )
    return json.loads(json.dumps(data, default=str))


if __name__ == "__main__":
    OUT.write_text(json.dumps(read(), indent=2) + "\n")
