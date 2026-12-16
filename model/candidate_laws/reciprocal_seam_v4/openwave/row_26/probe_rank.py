"""Certify which steady comparisons a single charged receiver distinguishes."""

from functools import cache
from itertools import combinations
import json
from pathlib import Path

from flint import acb, acb_mat, arb, arb_mat, ctx
import numpy as np

from ..row_23.neutral_balance import Q, ID, WORDS, flat, kernel, steady_basis
from .probe_guide import open_guide, registration

OUT = Path(__file__).with_suffix(".json")


@cache
def bases():
    """The sum of all transpositions commutes with every neutral permutation."""
    d, m = steady_basis()
    z = np.zeros_like(ID)
    for i, j in combinations(range(6), 2):
        u = np.arange(6)
        u[i], u[j] = j, i
        z += (ID - ID[[WORDS.index(tuple(np.array(w)[u])) for w in WORDS]]) / 2

    def commutators(d):
        y = np.asarray(d.tolist(), float).reshape(-1, 2, 20, 20)
        a = y[:, 0] + 1j * y[:, 1]
        return flat(z @ a - a @ z, 2)

    assert d.nrows() == 22 and m.nrows() == 4
    assert commutators(m).is_zero()
    invariant = kernel(commutators(d).transpose()) * d
    assert invariant.nrows() == invariant.rank() == 20
    assert commutators(invariant).is_zero()
    assert not np.any(z @ Q - Q @ z)
    return m, invariant


def updates(s):
    """Enclose every generator block using the integer electric fluxes."""
    e = np.array(s.fluxes, dtype=int) ** 2
    g = arb.pi() / 4

    def block(x, y):
        d = arb(int(x - y)) / 216
        w = (d * d + g * g).sqrt()
        phase = acb(0, -g - arb(int(x + y)) / 216).exp()
        a = phase * acb(w.cos(), -d * w.sin() / w)
        b = phase * acb(0, g * w.sin() / w)
        return a, b

    blocks = cache(block)
    for layer in s.layers:
        idle = sorted(set(range(len(s.edges))) - set(layer))
        wait = [acb(0, -arb(int(x)) / 108).exp() for x in e[:, idle].sum(axis=1)]
        steps = []
        for k in layer:
            steps.append(
                [(int(b), *blocks(e[a, k], e[b, k])) for a, b in enumerate(s.swaps[k])]
            )
        yield wait, steps


def operators(sheet, j, n):
    s, _, x, pos = open_guide(sheet, [j], [1])
    v = [[acb(int(t)) for t in row] for row in x.real]
    home = np.flatnonzero(pos[:, -1] == 1)
    cycle = list(updates(s))
    assert len(cycle) == 3
    yield acb_mat(ID.real.astype(int).tolist())
    for visit in range(1, n + 1):
        for wait, steps in cycle:
            v = [[a * b for b in row] for a, row in zip(wait, v, strict=True)]
            for block in steps:
                v = [
                    [a * x + b * y for x, y in zip(k, v[r], strict=True)]
                    for k, (r, a, b) in zip(v, block, strict=True)
                ]
        t = acb_mat([v[i] for i in home])
        result = t.conjugate().transpose() * t
        if visit == 1:
            assert all(
                (result[i, j] - (result[0, 0] if i == j else 0)).contains(0)
                for i in range(20)
                for j in range(20)
            )
        else:
            yield result


def project(ops, d):
    return arb_mat(
        [
            [*(x.real for x in op.entries()), *(x.imag for x in op.entries())]
            for op in ops
        ]
    ) * arb_mat(d.transpose().tolist())


def certify(sheet, j, n=32):
    m, d = bases()
    ops = list(operators(sheet, j, n + 1))
    fifth = project([ops[4]], flat([ID[::-1]]))[0, 0]
    assert fifth > arb(11) / 1000
    a = project(ops[1:5], m)
    b = project(ops[:20], d)
    assert not a.det().contains(0)
    assert not b.det().contains(0)

    # Solve for total Q from measured means, with the trace known.
    def target(space):
        return arb_mat((flat([Q], 8) * space.transpose()).tolist()) / 8

    v = (target(m) * a.inv()).entries()
    w = (target(d) * b.inv()).entries()
    assert not w[-1].contains(0)
    panel = project(ops[:n], d)
    inv = (panel.transpose() * panel).inv() * panel.transpose()
    steady = (target(d) * inv).entries()
    held = (project([ops[-1]], d) * inv).entries()

    def encode(row, start):
        vals = [float(x) for x in row]
        # Include the rounded decimal delivery of the linear reader.
        assert (
            sum(abs(x - arb(y)) for x, y in zip(row, vals, strict=True))
            < arb(1) / 10**8
        )
        return dict(
            coefficients=vals,
            gain_upper=int(sum(abs(x) for x in row[start:]).ceil().unique_fmpz()),
        )

    return dict(
        site=j,
        receiver=sheet[1][j, 0][0],
        fifth_complement=float(fifth),
        matched=encode(v, 0),
        short=encode(w, 1),
        longer=encode(steady, 1),
        predict_next=encode(held, 1),
    )


def receipt():
    with ctx.workprec(320):
        results = {
            k: [certify(sheet, j) for j in range(2, 6)]
            for k, sheet in registration().items()
        }
    return dict(
        bits=320,
        matched="Q difference from visits 2 through 5",
        short="Q from trace then visits 2 through 20",
        longer="Q from trace then visits 2 through 32",
        predict_next="visit 33 from the longer panel",
        guides=results,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(receipt(), indent=2) + "\n")
