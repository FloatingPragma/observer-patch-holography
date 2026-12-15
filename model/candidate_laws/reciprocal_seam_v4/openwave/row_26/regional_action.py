"""A local two-stop reading of the seven steady weights and the action score."""

import json
from pathlib import Path

import numpy as np

from . import guide_balance as g

OUT = Path(__file__).with_suffix(".json")
SCALE = 10**12
TERMS = ("5 B", "5 C", "5 BC", "5 BD", "6 BC", "6 BD")
WITNESSES = np.asarray(
    [
        g.HIDDEN[1],
        [-174, 25, -279, 188, 20, -40, 72],
        [-1260, 416, -1969, 1460, 424, -504, 608],
    ]
)


def basis():
    terms = [np.eye(7)]
    for k in (1, 2, 3):
        h = np.linalg.matrix_power(g.a.F, k)
        terms.extend(((h + h.conj().T) / 2, (h - h.conj().T) / 2j))
    return np.stack(terms)


def block(inputs, t):
    u = g.f.propagator(g.a.LAYERS, 5, t)
    return (u @ inputs @ u.conj().T)[..., 1:4, 1:4]


def data(inputs):
    cols = [np.trace(inputs, axis1=-2, axis2=-1).real]
    for term in TERMS:
        visit, sites = term.split()
        x = block(inputs, int(visit))
        i, j = "BCD".index(sites[0]), "BCD".index(sites[-1])
        cols.append((1 if i == j else 2) * x[..., i, j].real)
    return np.stack(cols)


def decoder():
    energy, modes, _ = g.still_map()
    return energy, np.linalg.inv(data(modes))


def pack(x):
    return np.rint(np.asarray(x) * SCALE).astype(np.int64).tolist()


def receipt():
    energy, coeff = decoder()
    modes = g.still_map()[1]
    arms = WITNESSES @ basis().reshape(7, -1)
    arms = arms.reshape(3, 7, 7)
    # Supplied Gibbs control in sweep units at beta=1.
    p = np.exp(-energy)
    p /= p.sum()
    ref = np.einsum("i,ijk->jk", p, modes)
    return dict(
        manifest_sha256=g.a.DATA["manifest_sha256"],
        records=["normalization", *TERMS],
        scale=SCALE,
        coefficients=pack(coeff),
        energy_reader=pack(energy @ coeff),
        witness_columns=["single_5", "single_6", "positive_all"],
        witness_basis=WITNESSES.tolist(),
        witness_data=pack(data(arms)),
        witness_energy=pack(energy @ coeff @ data(arms)),
        beta_one_control={
            "weights": pack(p),
            "readings": pack(data(ref)),
            "plus": pack(data(ref + arms[0] / 1024)),
            "minus": pack(data(ref - arms[0] / 1024)),
        },
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(receipt(), indent=2) + "\n")
