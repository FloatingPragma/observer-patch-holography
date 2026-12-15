"""Spatial responses of the full nine-site terminal marker distribution.

Five complex inputs prepare a three-parameter family. The nine output
frequencies determine the Fisher metric without station masks on the detector.
"""

from functools import cache
from pathlib import Path
from math import sqrt
import json
import numpy as np

from . import seven_registration as reg
from ...dynamics import Sector, RATE


OUT = Path(__file__).with_suffix(".json")
NAMES = "ABCDEFGHI"
SUPPORT = "ABCDF"
INDEX = [NAMES.index(s) for s in SUPPORT]
PAIRS = ("BC", "CD", "DE", "GI", "DG", "GH", "BF", "AB")
LAYERS = (("BC", "GI"), ("CD", "BF"), ("DE", "AB"), ("DG",), ("GH",))
DIRECTIONS = {0: 1, 3: -1, 2: 2, 1: -2, 8: 3, 10: -3}
IDS = (*reg.KEYS, 1549354375, 1549354418)
GS = (1 + 1 / sqrt(5)) * np.eye(3) - np.ones((3, 3)) / sqrt(5)
FRAME = np.linalg.cholesky(GS)
CENTRE = np.array([4, 2, -1]) @ FRAME * 5 / (21 - 4 / sqrt(5))


def sid(name):
    return IDS[NAMES.index(name)]


def stations():
    """Reconstruct the reference from registered ports, in an orthonormal frame."""
    data = json.loads(reg.OUT.read_bytes())
    reg.verify(data)
    offers = {}
    for label, record in zip("ABCDEFG", data["records"], strict=True):
        for slot in record["slots"]:
            if slot["rank"] == 0:
                continue
            other = NAMES[IDS.index(slot["neighbour"])]
            edge = "".join(sorted(label + other))
            d = DIRECTIONS[slot["port"]]
            value = (slot["rank"], d if label == edge[0] else -d)
            assert offers.setdefault(edge, value) == value
    assert tuple(sorted(offers, key=lambda k: offers[k][0])) == PAIRS
    points = {"B": np.zeros(3)}
    for pair in ("BA", "BC", "CD", "BF", "DE", "DG", "GH", "GI"):
        a, c = pair
        d = offers["".join(sorted(pair))][1] * (1 if a < c else -1)
        points[c] = points[a] + np.sign(d) * FRAME[abs(d) - 1]
    return np.array([points[k] for k in NAMES])


def neutral(start, end):
    gate = np.eye(9, dtype=complex)
    for t in range(start, end):
        for link in LAYERS[t % 5]:
            i, j = map(NAMES.index, link)
            gate[[i, j]] = ((1 - 1j) * gate[[i, j]] + (1 + 1j) * gate[[j, i]]) / 2
    return gate


def pilot():
    """Real stationary-spot amplitudes from cuts 1 and 6 with reception at C11."""

    def transfer(stop):
        return neutral(stop, 11)[2, :, None] * neutral(1, stop)[:, INDEX]

    left, right = transfer(1), transfer(6)
    ref = left[0, 0].conjugate()
    c = ref * np.vstack((left[INDEX], right[INDEX[1:]], -1j * left.sum(axis=0)))
    return np.hstack([c.real, -c.imag])


@cache
def settings():
    # row [1,x,y,z,x²+y²+z²] times the returned matrix gives a launch
    xyz = stations()[INDEX]
    bary = np.linalg.inv(np.column_stack((np.ones(5), xyz, (xyz * xyz).sum(axis=1))))
    targets = np.column_stack((bary, bary[:, 1:], np.zeros(5)))
    a = np.linalg.solve(pilot(), targets.T).T
    return a[:, :5] + 1j * a[:, 5:]


def chart(g, h, tag, j):
    k = {4: 1, 5: 4}[tag]
    word = {key: 3 for key in IDS}
    word[sid("G")] = g
    word[sid("H")] = h
    word[sid("D")] = tag
    edges = [tuple(map(sid, pair)) for pair in PAIRS]
    # Positive orientation is from the first letter to the second.
    flux = {
        "AB": 1,
        "BC": 3,
        "CD": 4,
        "BF": -1,
        "DE": -1,
        "DG": 6 - k,
        "GH": j,
        "GI": 7 - k - j,
    }
    sector = Sector(edges, word, [flux[e] for e in PAIRS])
    ext = dict(zip(sector.owners, sector.exterior, strict=True))
    assert ext == {
        i: (1 + j if i == sid("H") else 8 - k - j if i == sid("I") else 0) for i in IDS
    }
    assert tuple(tuple(PAIRS[i] for i in layer) for layer in sector.layers) == LAYERS
    return sector


def evolve_step(sector, active, amps):
    """Disjoint two-site exponential. Include the full price during a wait."""
    u = amps
    for index in active:
        swap = sector.swaps[index]
        d = (sector.electric[swap] - sector.electric) / 2
        w = np.hypot(RATE, d)
        z = 1j * np.sin(w) / w
        u = np.exp(-1j * (RATE + d))[:, None] * (
            (np.cos(w) + d * z)[:, None] * u + (RATE * z)[:, None] * u[swap]
        )
    return np.exp(-1j * sector.electric)[:, None] * u


def starts(s, tag, g, h):
    def row(key):
        word = {x: 3 for x in IDS}
        word[sid("G")] = g
        word[sid("H")] = h
        word[sid(key)] = tag
        return s.words.index(tuple(word[x] for x in s.owners))

    where = np.array([IDS.index(s.owners[v.index(tag)]) for v in s.words])
    a = np.zeros((len(where), 5), complex)
    a[list(map(row, SUPPORT)), np.arange(5)] = 1
    return a, where


def panels(tag, j, stops):
    """Return nine quadratic forms and derivatives per unit matched unprobed GH odd frequency s."""
    bank = {t: np.zeros((2, 9, 5, 5), complex) for t in stops}
    for g in (1, 2, 3):
        for h in range(g, 4):
            s = chart(g, h, tag, j)
            a, where = starts(s, tag, g, h)
            b = a if g == h else starts(s, tag, h, g)[0]
            u = np.hstack((a, b))
            for t in range(1, max(stops) + 1):
                if t in bank:
                    for i in range(9):
                        z = u[where == i]
                        m = z[:, :5]
                        n = z[:, 5:]
                        same = m.conj().T @ m
                        if g != h:
                            same += n.conj().T @ n
                            exchange = m.conj().T @ n + n.conj().T @ m
                        else:
                            exchange = same
                        bank[t][0, i] += same / 9
                        bank[t][1, i] += same / 6 - exchange / 2
                u = evolve_step(s, s.layers[t % 5], u)
    c = settings()
    return {t: (c.conj() @ m @ c.T).real for t, m in bank.items()}


def feature(x):
    return np.r_[1.0, x, x @ x]


def metric(forms, x=CENTRE):
    """Gauss contraction of the sphere of twice the square roots of probabilities."""
    jets = np.vstack((feature(x), np.column_stack((np.zeros(3), np.eye(3), 2 * x))))
    m = jets @ forms @ jets.T
    mass = m[:, 0, 0]
    first = 2 * m[:, 0, 1:]
    second = 2 * m[:, 1:, 1:] + 4 * (forms[:, 4] @ jets[0])[:, None, None] * np.eye(3)

    def outer(v):
        return v[..., None] * v[..., None, :]

    def logjet(m, a, b):
        slope = a / m[..., None]
        return slope, b / m[..., None, None] - outer(slope)

    grad, curv = logjet(mass, first, second)
    a, b = logjet(mass.sum(), first.sum(axis=0), second.sum(axis=0))
    grad -= a
    curv -= b
    P = mass / mass.sum()
    g = grad.T @ (P[:, None] * grad)
    inv = np.linalg.inv(g)
    # In the weighted metric subtract all tangent components.
    deriv = (curv + outer(grad) / 2).reshape(-1, 9)
    normal = deriv - grad @ inv @ grad.T @ (P[:, None] * deriv)
    shape = normal.reshape(-1, 3, 3) @ inv
    R = P @ (
        np.trace(shape, axis1=1, axis2=2) ** 2
        - np.trace(shape @ shape, axis1=1, axis2=2)
    )
    return P, g, R


def views(forms):
    a, b = forms
    merged = a.copy()
    merged[0] += a[5]
    merged_slope = b.copy()
    merged_slope[0] += b[5]

    def surface(m, u):
        p, g, r = metric(m + 1j * 1e-16 * u)
        return dict(
            scalar=float(r.real),
            slope=float(r.imag / 1e-16),
            metric_determinant=float(np.linalg.det(g.real)),
            min_probability=float(p.real.min()),
        )

    full = surface(a, b)
    paired = surface(np.delete(merged, 5, axis=0), np.delete(merged_slope, 5, axis=0))
    return dict(
        full=full,
        merged=paired,
        det_ratio=paired["metric_determinant"] / full["metric_determinant"],
    )


def report():
    data = []
    for tag in (4, 5):
        for j in (0, 7 - {4: 1, 5: 4}[tag]):
            bank = panels(tag, j, range(7, 20))
            data.append(
                dict(
                    tag=tag,
                    initial_GH=j,
                    stops={str(t): views(forms) for t, forms in bank.items()},
                )
            )
    return dict(
        scope="Prepared marker distributions on the nine-holder tree. No proper area calibration.",
        manifest_sha256=reg.DIGEST,
        holder_keys=dict(zip(NAMES, IDS, strict=True)),
        start=1,
        centre=CENTRE.tolist(),
        pilot_times_64=np.rint(64 * pilot()).astype(int).tolist(),
        panels=data,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
