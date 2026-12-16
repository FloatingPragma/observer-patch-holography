"""Certified three-letter signal on the first common spreading appointment."""

from functools import cache
import json
from pathlib import Path

from flint import acb, acb_mat, arb, ctx

from . import verify_packed_phase as prior

OUT = Path(__file__).with_suffix(".json")
UNIT = prior.UNIT


def adjoint(x):
    return x.conjugate().transpose()


def frame():
    metric, swaps = prior.colour()
    far = swaps[1]
    for s in swaps[2:]:
        far = s * far * s
    cycle = far * swaps[0]
    assert all(
        z.contains(0)
        for z in (metric * cycle * cycle - adjoint(cycle) * metric).entries()
    )
    turn = acb(0, 1) * (metric * cycle - adjoint(cycle) * metric) / arb(3).sqrt()
    return metric, swaps, turn


def effects(body, entering, layers):
    """All four displacements, with charge fluxes and idle phases retained."""
    metric, swaps, observable = frame()
    eye = acb_mat([[int(i == j) for i in range(5)] for j in range(5)])
    turns = [((eye + s) - acb(0, 1) * (eye - s)) / 2 for s in swaps]
    charge = {"C": 1, "U": 0, "D": -3, ".": 0}
    bank = {}
    for i in range(4):
        col = acb_mat(5, 4)
        col[0, i] = 1
        bank["." * i + body + "." * (3 - i)] = col

    @cache
    def cuts(word):
        e, out = entering, []
        for label in word:
            e += charge[label]
            out.append(e)
        assert e == 0
        return out[:-1]

    @cache
    def phase(z):
        return acb(0, -arb(z) / 108).exp()

    @cache
    def mixing(e, f):
        stay, transfer = prior.coefficients(e, f)
        return stay * phase(-e * e), transfer * phase(-e * e)

    for layer in layers * 2 + layers[:1]:
        for w, a in bank.items():
            bank[w] = phase(sum(k * k for k in cuts(w))) * a
        for k in layer:
            out = {}
            for w, a in bank.items():
                x, y = w[k : k + 2]
                if x == y:
                    out[w] = turns[w[:k].count("C")] * a if x == "C" else a
                    continue
                other = w[:k] + y + x + w[k + 2 :]
                e = cuts(w)[k]
                stay, move = mixing(e, e + charge[y] - charge[x])
                for target, weight in ((w, stay), (other, move)):
                    z = weight * a
                    out[target] = out[target] + z if target in out else z
            bank = out

    j, signal = acb_mat(4, 4), acb_mat(4, 4)
    for w, x in bank.items():
        if w[0] != "." and w[-1] != ".":
            j += adjoint(x) * metric * x
            signal += adjoint(x) * observable * x
    return j, signal


def scaled(matrix):
    return [
        [[prior.centre(z.real), prior.centre(z.imag)] for z in row]
        for row in matrix.tolist()
    ]


def lower(matrix):
    return min(
        matrix[i, i].real - sum(abs(matrix[i, j]) for j in range(4) if j != i)
        for i in range(4)
    )


def receipt():
    spec = prior.inputs()
    records = {}
    with ctx.workprec(144):
        for side, body in spec["words"].items():
            j, obs = effects(body, spec["entering"][side], spec["guide"]["layers"])
            assert lower(obs) > arb("0.043")
            assert lower(obs - j * (21 if side == "N" else 22) / 100) > arb("0.002")
            for i in range(4):
                for k in range(i):
                    assert abs(j[i, k]) < arb("1e-20")
            records[side] = dict(
                spread=scaled(j),
                signed=scaled(obs),
                joint_pass=scaled(j / 2 - obs / 8),
                lower_per_million=int((lower(obs) * 10**6).floor().unique_fmpz()),
                phase_differences=[
                    prior.centre(-obs[0, 1].real / 4),
                    prior.centre(obs[0, 1].imag / 4),
                ],
            )
    return dict(
        guide=spec["guide"],
        placements=spec["words"],
        entering=spec["entering"],
        scope="Simulated terminal reports after nine writes. Three letters on positive ranks 1,2,6. No intermediate measurement.",
        scale=UNIT,
        records=records,
    )


if __name__ == "__main__":
    print(json.dumps(receipt(), indent=2))
