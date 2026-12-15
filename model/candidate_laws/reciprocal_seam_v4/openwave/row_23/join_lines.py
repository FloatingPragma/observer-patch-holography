"""How many charged lines must contribute at one detector port?"""

import json
from hashlib import sha256
from pathlib import Path

import numpy as np

from . import join_memory as m

OUT = Path(__file__).with_suffix(".json")
STOPS = (0, 1, 2, 3, 23, 31)


def terminal(f, flip):
    """Only the j=2 diagonal port, including a controlled phase on j=0."""
    s = m.sector(f)
    ix = [s.owners.index(i) for i in (1941, 1949, 1950)]
    words = np.array(s.words)
    occupied = words[:, s.owners.index(1950)] == 5
    sign = (-1) ** np.sum(words[:, ix] == 5, axis=1)
    u = m.pulse(s, 0) @ m.pulse(s, 1)
    if flip:
        u = u * sign
    join, route = m.pulse(s, 2), m.route(s, 1)
    out = []
    for n in STOPS:
        flight = np.linalg.matrix_power(u, n)
        rates = []
        for x in m.X:
            tag = np.where(occupied, x, 1)
            initial = route @ (tag * join[:, 0])
            mid = flight @ (tag * (join @ initial))
            final = join @ (tag * (route @ (join @ mid)))
            rates.append(round(m.SCALE * abs(final[s.swaps[2, 0]]) ** 2))
        out.append(rates)
    return out


def report():
    return dict(
        source_sha256=sha256(m.OUT.read_bytes()).hexdigest(),
        stops=list(STOPS),
        scale=m.SCALE,
        panels=[
            dict(
                field=r["field"],
                plain=terminal(r["field"], False),
                flip=terminal(r["field"], True),
            )
            for r in json.loads(m.OUT.read_bytes())["active"]
        ],
    )


def moments(bank, rho):
    h = np.array(bank) @ (m.X.conj() ** 3)
    return h / h[0] / rho ** (2 * np.array(STOPS))


def gram(mu):
    ij = np.subtract.outer(np.arange(len(mu)), np.arange(len(mu)))
    vals = np.asarray(mu)[abs(ij)]
    return np.where(ij > 0, vals.conjugate(), vals)


def resolve(mu):
    """The unique monic null polynomial and its positive spectral weights."""
    g = gram(mu[:4])
    poly = np.r_[np.linalg.solve(g[:3, :3], -g[:3, 3]), 1]
    roots = np.roots(poly[::-1])
    roots = roots[np.argsort(-np.angle(roots))]
    weights = np.linalg.solve(roots ** np.arange(3)[:, None], mu[:3])
    return roots, weights


def hidden(mu):
    """Denominator of the scalar first return by eliminating the visible port."""
    roots, weights = resolve(mu)
    # G(z) = sum_i w_i/(1-z*root_i).  Find reciprocal zeros of G.
    coef = sum(w * np.poly(np.delete(roots, i)) for i, w in enumerate(weights))
    return np.roots(coef)


if __name__ == "__main__":
    data = report()
    OUT.write_text(json.dumps(data, indent=2) + "\n")
    for row, bank in zip(
        data["panels"], json.loads(m.OUT.read_bytes())["active"], strict=True
    ):
        mu = moments(row["plain"], m.read(bank)[2])
        lines, weights = resolve(mu)
        print(row["field"], -np.angle(lines), weights.real[0], -np.angle(hidden(mu)))
