"""An interval check on the two actual transfers used in a matched survey."""

import json

import numpy as np
from flint import arb, acb, ctx

from ..reunion_stock import interval
from ..reunion_clock import compare
from . import read

iv = interval.iv


def hands(mesh, tape, link, edge, at):
    """Read one swap between two even addresses that have just reset."""
    inputs = mesh.pair[edge]
    assert list(inputs) == [258, 270]
    entries = {}
    for e, (a, b) in enumerate(mesh.pair):
        for j, h in enumerate((a, b)):
            if h not in inputs:
                continue
            u = (arb(float(tape["lo"][at, e])) - arb(float(tape["hi"][at, e]))) / arb(
                12
            ).sqrt()
            p, q = iv.rays(mesh.port[e])
            z = acb(0, u if j == 0 else -u).exp()
            entries[h, mesh.slot[e, j]] = (
                iv.eye() + p * (z - 1) + q * (z.conjugate() - 1)
            )
    result = []
    n = iv.axis(1, (1 + arb(5).sqrt()) / 2)
    for j, h in enumerate(inputs):
        dest = inputs[1 - j]
        first = interval.product([entries[h, k] for k in range(mesh.slot[edge, j] + 1)])
        last = interval.product(
            [entries[dest, k] for k in range(mesh.slot[edge, 1 - j] + 1, 3)]
        )
        transfer = last * (link if j == 0 else iv.adjoint(link)) * first
        a = n[0] * sum(transfer[0, k] * n[k] for k in range(3)) / 2
        b = transfer[0, 0] / 2 - a
        c = transfer[3, 3] / 2
        result.append((a, b, c))
    return result


def gradient(coeff, kick):
    a, b, c = coeff
    low = arb.pi() / 6
    high = low * (3 + arb(5).sqrt()) / 2
    b *= acb(0, -low).exp()
    c *= acb(0, -high).exp()
    v = a + b + c
    df = acb(0, int(kick)) * ((a + b) / 9 - c / 6)
    du = acb(0, -1) * (low * b + high * c)
    return (
        (v.conjugate() * v).real,
        2 * (v.conjugate() * df).real,
        2 * (v.conjugate() * du).real,
    )


def run():
    name = "L2-826093"
    src = read.source
    sample = src.records.generate.HERE
    row = json.loads((sample / "spindle.json").read_bytes())[name]
    _, info, tape, signs = compare.delivered(
        ("sample", name, sample / "sample" / "spindle", row)
    )
    mesh, gain, _, rows = src.collect(info, tape)
    data = compare.pairs(info, mesh, gain, rows, signs != 0, tape["lo"] - tape["hi"])
    t, e = 19, 140
    ix = np.flatnonzero((data["t"] == t) & (data["edge"] == e))
    assert data["clean"][ix].all() and data["receive"][ix].tolist() == [270, 258]
    ids = np.flatnonzero(abs(rows["g"]) == 1)
    a, b = ids[14:16]
    assert (
        rows["t"][a] == t == rows["t"][b] and rows["e"][a] == e and rows["e"][b] == 270
    )
    fields, low, high, _, count = read.packet(info, tape)
    answer = {}
    for k, z in (("outside", low), ("contrast", low - high)):
        _, index = read.observe(fields, z)
        answer[k] = read.WORDS[index[[a, b]]].tolist()
    with ctx.workprec(384):
        links = interval.field(mesh, tape, gain, link_after=t + 1)
        coeff = hands(mesh, tape, links[e], e, t + 1)
        test = np.stack([data[k][ix] for k in ("axial", "tangent", "high")], axis=1)
        np.testing.assert_allclose(
            np.array(coeff, dtype=complex), test, atol=1e-9, rtol=0
        )
        left, right = [
            gradient(z, s) for z, s in zip(coeff, data["kick"][ix], strict=True)
        ]
        det = left[1] * right[2] - right[1] * left[2]
        if not det > arb("0.03679"):
            raise ValueError("rank unresolved")
        return dict(
            name=name,
            primary=e,
            reference=270,
            writes=[20, 21],
            receiver=[270, 258],
            measured_signs=signs[t + 1, [270, 258]].tolist(),
            observed_counts=count[[a, b]].tolist(),
            outside=answer,
            probability_gain_elapsed=[
                [a.str(14) for a in trip] for trip in (left, right)
            ],
            determinant=det.str(14),
        )


if __name__ == "__main__":
    result = run()
    print(result)
    (read.HERE / "clock.json").write_text(
        json.dumps(result, indent=1, allow_nan=False) + "\n"
    )
