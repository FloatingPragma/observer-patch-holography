"""Predict an undisturbed next exchange before examining any of its transfers."""

import numpy as np
from ..unison_counterflow.node import Band, obs, E
from ..unison_counterflow.predict import agree, timely, depart
from .inverse import honest, orient


def transfer(U, p, mu, amount, first, forks):
    """Charged single service. An exit needs a unique direction and positive speed."""
    if p.l <= 0 or U.l <= 0:
        return
    d = amount
    end = U + d * (first - d / 2)
    s = end * end - mu
    if s.l <= 0 or end.l <= 0:
        return
    P = s.root()
    spent = d * (end + U) / (P + p)
    if spent.l > 1:
        solution = depart(U, p, 0, Band(1), first)
        if solution is None:
            return
        x, _, energy, _, _ = solution
        if x.h >= d.l:
            return
        length = (1 - x * x).root()
        return x, None, None, energy, length
    if spent.h >= 1:
        return
    j = 1 if forks[1].mid() > forks[0].mid() else 0
    if forks[j].l <= forks[1 - j].h:
        return
    rem = 1 - spent
    solution = depart(end, P, d, rem, forks[j])
    if solution is None:
        return
    x, _, energy, _, _ = solution
    if x.h >= rem.l or d.h >= spent.l:
        return
    length = (spent * spent - d * d).root() + (rem * rem - x * x).root()
    return d, j, x, energy, length


def cast(z, seq, previous, opening, hands, near, peer, counts, *, charge=None):
    # The opening records give voltages and three pilot responses.
    # An empty set of neighbouring contacts ensures sole use of the required edges.
    a, b = peer
    port = lambda i, j: list(near[i]).index(j)

    def single(vertices):
        return all(
            previous[i, k, 10] == 0
            for i in vertices
            for k, j in enumerate(near[i])
            if {i, j} != {a, b}
        )

    if not single((a, b)):
        return
    counts["clear"] += 1
    k = port(a, b)
    U, *p = z
    p = np.array(p)
    mu2 = U * U - p @ p
    # With a weight from two clocks the opening analyzer vector is
    # available directly at the last mark. No preceding steps are needed.
    q = charge
    if not seq and (q not in (-1, 1) or mu2.l <= 0):
        return
    for R, sign, legs, _, _ in seq:
        p = R @ p
        for (v, w, t), q, _, _, _ in legs:
            U += v * w
            p[2] += w
        p = p * orient(sign)
    R = np.array([obs(v) for v in hands[a, k]]).reshape(3, 3)
    p = R @ p
    if not honest(p[2], 0.00001):
        return
    i, j = (a, b) if p[2].l > 0 else (b, a)
    x = obs(previous[a, k, 8])
    d = 1 - x if i == a else x
    g = q * obs(opening[i, port(i, j)])
    ports = [l for l in near[j] if l != i]
    forks = [q * obs(opening[j, port(j, l)]) for l in ports]
    radius = mu2 + p[0] * p[0] + p[1] * p[1]
    result = transfer(U, p[2] if i == a else -p[2], radius, d, g, forks)
    if result is None:
        return
    y, n, h, end, L = result
    if n is not None and not single(ports):
        return
    if y.width() >= 0.01 or (n is not None and (h.width() >= 0.01 or h.l <= E)):
        return
    return (
        i,
        j,
        ports[n] if n is not None else None,
        q,
        y,
        h,
        end,
        mu2 * L / (2 * radius.root()),
        mu2.root() * L / 2,
    )


def score(pred, previous, actual, near, c):
    i, j, k, q, d, z, end, phase, plain = pred
    old = list(near[i]).index(j)
    a = actual[i, old]
    ok = agree(d, a[2]) and agree(obs(a[14]) - q * d, a[15])
    last = a
    if k is not None:
        c["turnout"] += 1
        last = actual[j, list(near[j]).index(k)]
        ok = ok and agree(z, last[2]) and agree(obs(last[14]) - q * z, last[15])
    prev = previous[i, old]
    phase_obs = complex(last[12] - 2 * abs(last[9]), last[13]) * complex(
        prev[12], -prev[13]
    )
    c["issue"] += 1
    c["travel"] += int(ok)
    c["plain"] += int(not timely(plain, phase_obs))
    ok = ok and agree(end, last[11] - abs(last[9])) and timely(phase, phase_obs)
    c["hit"] += int(ok)
    return dict(
        edge=[int(i), int(j)],
        to=int(k) if k is not None else None,
        fraction=(z if k is not None else d).values(),
        actual=float(last[2]),
        phase=phase.values(),
        seen=-float(np.angle(phase_obs)),
        valid=bool(ok),
    )
