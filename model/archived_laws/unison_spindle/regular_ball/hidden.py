"""A single extra radial velocity profile that the sampled probes miss."""

import json
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import spherical_jn

from . import drive


def shape(q, beta):
    def robin(x):
        return x * spherical_jn(1, x, True) + beta * spherical_jn(1, x)

    roots = np.array(
        [brentq(robin, (k - 0.5) * np.pi, (k + 0.5) * np.pi) for k in (2, 3, 4)]
    )
    wall = spherical_jn(1, roots)

    def basis(r):
        return spherical_jn(1, r * roots)

    mixed = np.array(
        [
            quad(
                lambda r: (1 - r * r)
                * r
                * r
                * spherical_jn(1, r * q)
                * spherical_jn(1, r * x),
                0,
                1,
            )[0]
            for x in roots
        ]
    )
    a = np.cross(wall, mixed)
    norm = quad(lambda r: (1 - r * r) * r * r * (basis(r) @ a) ** 2, 0, 1)[0] / 8
    coeff = a / np.sqrt(norm)
    return dict(
        roots=roots.tolist(),
        coeff=coeff.tolist(),
        wall=wall @ coeff,
        normal=(roots * spherical_jn(1, roots, True)) @ coeff,
        mixed=mixed @ coeff,
        half=basis(0.5) @ coeff,
        norm=quad(lambda r: (1 - r * r) * r * r * (basis(r) @ coeff) ** 2, 0, 1)[0] / 8,
        after=wall @ (coeff * np.sin(roots * 0.5) / roots),
    )


def example():
    results = json.loads((drive.HERE / "results.json").read_bytes())
    params = results["scales"]
    profile = shape(params["modes"][1][0], params["beta"])
    row = results["panels"]["new_neutral"]["cases"]["L2-761203"]
    V = row["forecast"]["volume"]
    return dict(
        profile=profile,
        first=V["first"],
        maximum=V["maximum"],
        first_with_extra=V["first"] + 14**2 * profile["norm"],
    )


if __name__ == "__main__":
    (drive.HERE / "hidden.json").write_text(json.dumps(example(), indent=2) + "\n")
