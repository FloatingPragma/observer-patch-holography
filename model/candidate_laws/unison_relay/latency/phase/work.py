"""Test additive payments on the actual local prefixes against three energy accounts."""

import json
from flint import acb_mat, arb, ctx
from ....chime import memory
from ....unison_reply import front, packet
from ...elapsed import inverse as inv
from ...elapsed.ambiguity import advance
from ...local_reply import journal
from . import fresh, remote


def histories(arm, n):
    """Compare actual bytes as well as commitments. No final receipt or run label."""
    i, t, h = arm
    words = front._words(i)
    cols = memory.chart(i)[2]
    roots = list(journal.roots(i, t, h, n))
    rows = []
    for a, neighbors in enumerate(i["neighbors"]):
        row = [i[k][a] for k in ("faces", "partners", "initial_loads", "ballots")]
        row += [
            neighbors,
            i["stop_flags"][: n + 1],
            words[:n, a].tobytes(),
            h[:n, a].tobytes(),
            t["lab"][:n, a].tobytes(),
        ]
        for k in ("lo", "hi", "rate", "close"):
            addresses = i["faces"][a] if k == "rate" else cols[a]
            row.append(t[k][:n, addresses].tobytes())
        row += [r[b] for r in roots[:n] for b in neighbors]
        rows.append((row, [r[a] for r in roots]))
    return rows


def supports(arms, n):
    x, y, u, v = [histories(a, n) for a in arms]

    def different(left, right):
        payload = {a for a in range(20) if left[a][0] != right[a][0]}
        hashed = {a for a in range(20) if left[a][1] != right[a][1]}
        if payload != hashed:
            raise ValueError("unexpected commitment")
        return payload

    phase = different(x, y) | different(u, v)
    offer = different(x, u) | different(y, v)
    return dict(phase=sorted(phase), offer=sorted(offer), joint=sorted(phase & offer))


def inner(a, b):
    return sum((inv.adj(x) * y).trace().real for x, y in zip(a, b, strict=True)) / 5


def potential(m, links):
    value = arb(0)
    for _, edges, reverse in m.rings:
        for route, signs in zip(edges, reverse, strict=True):
            w = inv.eye()
            for e, s in zip(route, signs, strict=True):
                w = (inv.adj(links[e]) if s else links[e]) * w
            value += (5 - w.trace().real) * 6 / (5 * len(route))
    return value


def gradient(m, links):
    # At fixed measured links, the zero-input force expression gives -B/3.
    _, kick = advance(m, links, [acb_mat(5, 5) for _ in links], [0] * len(links))
    return [x * (-3) for x in kick]


def fields(arm):
    """Read the finite step identity from the two measured openings and transfers."""
    i, t, _ = arm
    m = front.field.layout(i)
    gains = front._gains(m, front._words(i)[:3], t["lab"][:3])
    U = inv.gates(m, t["lo"][0], t["hi"][0])
    E = [acb_mat(5, 5) for _ in U]
    for g in gains[:2]:
        U, E = advance(m, U, E, g)
    V, F = advance(m, U, E, gains[2])
    b, c = gradient(m, U), gradient(m, V)
    dv = potential(m, V) - potential(m, U)
    dk = (inner(F, F) - inner(E, E)) / 2
    change = dk + dv
    stagger = change - (inner(F, c) - inner(E, b)) / 6

    def central(x):
        return sum(x[j, j].imag for j in range(3))

    midpoint, first = arb(0), arb(0)
    for e, val in enumerate(gains[2]):
        f = int(val)
        midpoint += f * (central(E[e]) + central(F[e])) / 12
        first += f * (2 * central(E[e]) + f) / 12
    remainder = dv - (inner(F, b) + inner(F, c)) / 6
    if not (stagger - midpoint - remainder).contains(0):
        raise ValueError("step identity")
    return dict(
        kinetic=dk,
        potential=dv,
        field=change,
        staggered=stagger,
        source_first=first,
        midpoint=midpoint,
        remainder=remainder,
    )


def analyze(arms):
    phases = [fields(a) for a in arms]

    def differences(rows):
        x, y, u, v = rows
        return [y - x, v - u, (v - u) - (y - x)]

    result = {
        name: list(map(inv.bounds, differences([p[name] for p in phases])))
        for name in phases[0]
    }
    return dict(third=supports(arms, 3), fourth=supports(arms, 4), contrasts=result)


def report():
    ref = [a for k, a in fresh.load() if k in ("11-0", "11-2")]
    other = dict(remote.load())
    with ctx.workprec(160):
        return dict(
            reference=packet.digest(fresh.BOOK),
            receipt=packet.digest(remote.BOOK),
            settings={
                k: analyze([*ref, other[k + "-0"], other[k + "-2"]])
                for k in ("small", "large")
            },
        )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
