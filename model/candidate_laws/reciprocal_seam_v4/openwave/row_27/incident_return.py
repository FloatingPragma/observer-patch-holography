"""An exterior field kick, a charged release, then the exterior reply."""

from functools import cache
from itertools import permutations
import json
from pathlib import Path

import numpy as np
import sympy as sp

from ..row_26 import joined_probes as j
from . import joined_light as light

OUT = Path(__file__).with_suffix(".json")
# Column 4 is the stationary reference, then cosine 1..4 and sine 1.
SELECT = [4, 5, 7, 9, 11, 6]
MARKS = [4, 5, 8, 9]
SCALE = 10**12


@cache
def ports():
    weight, _, s, readers, seams, _ = light.chart()
    assert seams * sp.Matrix(j.FLUX) == 0 * s
    shifts = {}
    for key in ("P0", "P2", "P8"):
        q = weight * readers[key] * 3
        assert q == readers[key]
        shifts[key] = tuple(map(int, seams.T * q))
    assert shifts["P0"] == (0, 0, -1, 0, 1, 0, 0)
    assert shifts["P2"] == tuple(-x for x in shifts["P0"])
    assert not any(shifts["P8"])
    return shifts


@cache
def panel(sigma, cut=False):
    """T and the positive P0 frequency across separate stopping trials."""
    shift = np.array(ports()["P0"]) * sigma
    rows = np.zeros((10, 2, len(SELECT)))
    for counts in ((2, 2, 2), (3, 2, 1), (3, 3, 0)):
        base, launch, _, order = j.sector(counts)
        tree = j.dynamics.Sector(
            base.edges,
            dict(zip(base.owners, base.initial, strict=True)),
            j.FLUX + shift,
        )
        assert tree.words == base.words
        assert np.array_equal(tree.fluxes, np.array(base.fluxes) + shift)
        inputs = j.block_inputs(counts)[SELECT]
        u = np.zeros((len(order), len(launch)), complex)
        u[launch] = np.eye(len(launch))
        schedule = list(j.steps(tree, cut))
        for mark in range(1, 10):
            u = j.apply(schedule[(mark - 1) % 4], u)
            if mark not in MARKS:
                continue  # Only GH or GI can change either flag.
            block = u[order].reshape(28, len(launch), len(launch))
            norms = block.conj().transpose(0, 2, 1) @ block
            probs = np.einsum("mij,kji->mk", norms, inputs)
            assert abs(probs.imag).max() < 1e-13
            values = j.signal(probs.real[None])[0]
            rows[mark] += len(set(permutations(counts))) * values
    rows[6:8] = rows[5]
    rows[:, 1] = (rows[:, 1] - rows[:, 0]) / 2
    return rows


def response(cut=False):
    """Half difference of the matched P0 means in electric units."""
    return (-2 / 9) * (panel(1, cut) - panel(-1, cut))[:, 0]


def arms(k):
    return [k[:, 0] + t * k[:, 1] for t in (-1 / 8, 1 / 8)]


def report():
    k = response()
    a, b = arms(k)
    return dict(
        manifest_sha256=light.f.MANIFEST,
        incident=ports(),
        marks=MARKS,
        columns=["reference", "cos1", "cos2", "cos3", "cos4", "sin1"],
        scale=SCALE,
        T_and_positive_by_sign={
            str(i): np.rint(panel(i)[MARKS] * SCALE).astype(int).tolist()
            for i in (-1, 1)
        },
        signed_reply=np.rint(k[MARKS] * SCALE).astype(int).tolist(),
        bridge_idle=np.rint(response(True)[MARKS] * SCALE).astype(int).tolist(),
        change_Y1=np.rint((b - a)[MARKS] * SCALE).astype(int).tolist(),
        late_fraction=[round(float(x[9] / (x[8] + x[9])), 12) for x in (a, b)],
        fixed_triples=np.rint(k[MARKS, 1:5] @ j.nulls() * SCALE).astype(int).tolist(),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
