"""A finite implication on the measured prefix, independent of the later trials."""

from collections import Counter
import json
from flint import acb, acb_mat, arb, ctx
import numpy as np
from ....unison_reply import front, packet
from ...elapsed import inverse as inv
from ...elapsed.ambiguity import advance
from . import transfer, runs


def assignments(i, t, h, mesh, orient):
    """Count legal completions of the contact constraints, no propagated meters."""
    words = front._words(i)
    old = tuple(map(int, words[1, :, -1] // 3 % 3))
    if old[3] != 2 or h[1, 4] != -1:
        raise ValueError("wrong preparation")

    # Verify the two local orders from the previous public readings.
    def slots(sign):
        signs = h[1].copy()
        signs[4] = sign
        peers = runs.law.priority(
            runs.law.appointments(i), np.array(old), t["close"][1], signs
        )[0]
        return np.array(peers)

    minus, plus = slots(-1), slots(1)
    if (
        list(minus[3]) != [4, 8, 2]
        or list(plus[3]) != [8, 4, 2]
        or not np.array_equal(np.delete(minus, 3, 0), np.delete(plus, 3, 0))
        or list(minus[[4, 8], 2]) != [3, 3]
    ):
        raise ValueError("order")
    index = {tuple(row): e for e, row in enumerate(mesh.pair)}
    states = Counter({(old, (0, 0, 0)): 1})
    # At the two final receiving slots require incoming singles and
    # winners 4 and 8 respectively. These are the switch conditions.
    # Count the unused winner bit even when both entering loads are 1.
    seen = set()
    for a, b in front._contacts(minus):
        e = index[a, b]
        if e in seen:
            raise ValueError("repeat")
        seen.add(e)
        out = Counter()
        for (loads, curl), count in states.items():
            s = loads[a] + loads[b]
            target = e in (3, 27)
            if target and loads[b] != 1:
                continue
            for extra in (0,) if target else (0, 1):
                left = s // 2 + extra * (s % 2)
                new = list(loads)
                new[a], new[b] = left, s - left
                f = left - loads[a]
                if target and f != (-1 if e == 3 else 0):
                    raise ValueError("routing")
                c = tuple(u + f * int(v) for u, v in zip(curl, orient[e], strict=True))
                out[tuple(new), c] += count
        states = out
    if len(seen) != 30:
        raise ValueError("coverage")
    result = Counter()
    for (_, c), n in states.items():
        result[c] += n
    return result


def calculate(arm):
    i, t, h = arm
    mesh = front.field.layout(i)
    # Two complete public preparations. Algebraically factor out the
    # third impulse to evaluate all integer circulations with the same base.
    f = front._gains(mesh, front._words(i)[:2], t["lab"][:2])
    U = inv.gates(mesh, t["lo"][0], t["hi"][0])
    E = [acb_mat(5, 5) for _ in U]
    for gain in f:
        U, E = advance(mesh, U, E, gain)
    U, E = advance(mesh, U, E, np.zeros(30, int))

    def central(e):
        return sum(E[e][k, k].imag for k in range(3))

    kinetic = (central(3) - central(27)) / 6
    rings = [0, 7, 10]
    orient = np.zeros((30, 12), int)
    traces = {}
    for corners, ids, reverse in mesh.rings:
        for k, edges, rev in zip(corners, ids, reverse, strict=True):
            w = inv.eye()
            for e, back in zip(edges, rev, strict=True):
                w = (inv.adj(U[e]) if back else U[e]) * w
                orient[e, k] = -1 if back else 1
            traces[int(k)] = (sum(w[j, j] for j in range(3)), w[3, 3] + w[4, 4])
    shift = orient[3] - orient[27]
    if list(np.flatnonzero(shift)) != rings or list(shift[rings]) != [1, -1, 2]:
        raise ValueError("basis")

    def v(r, n):
        a, b = traces[r]
        return (
            -arb(6)
            / 25
            * (a * acb(0, arb(n) / 9).exp() + b * acb(0, -arb(n) / 6).exp()).real
        )

    ranges = assignments(i, t, h, mesh, orient[:, rings])
    rows = []
    for c, n in sorted(ranges.items()):
        cost = sum(
            v(r, z + int(shift[r])) - v(r, z) for r, z in zip(rings, c, strict=True)
        )
        rows.append(
            dict(
                curl=c,
                choices=n,
                potential=inv.bounds(cost),
                field=inv.bounds(cost + kinetic),
            )
        )
    return dict(
        kinetic=inv.bounds(kinetic),
        switch_choices=sum(ranges.values()),
        eligible_fraction=sum(ranges.values()) / 2**28,
        rows=rows,
        field=[min(r["field"][0] for r in rows), max(r["field"][1] for r in rows)],
    )


def report():
    with ctx.workprec(160):
        result = calculate(transfer.reference())
    return dict(source=packet.digest(runs.wake.runs.second.BOOK), result=result)


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
