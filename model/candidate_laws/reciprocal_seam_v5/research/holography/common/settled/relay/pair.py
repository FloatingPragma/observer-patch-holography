"""An interior source and an independent, fixed-incident single pilot.

Reference E, A, B, C, D and the supplied preparation are the pilot experiment's.
Use the same exterior calibration with either ordering of the two disjoint gates.
"""

import json
from math import log, pi

import numpy as np
from flint import ctx
from scipy.linalg import expm

from ..pilot import transmission as pilot
from .signal import INSIDE, OUTSIDE, dynamics, stream


def balanced(label, k, steps=1, sharp=True, mark=False):
    word = pilot.protocol(label)[k]
    sector = dynamics.Sector(pilot.EDGES, dict(enumerate(word)), [0] * 4)
    # All initial spectator fields are zero. During the AC and BD openings
    # the pilot is fixed at E. All these components have zero electric energy.
    entrance, crossing, halves = [
        expm(-1j * sector._generator(v)) for v in sector.layers
    ]
    cold = np.linalg.matrix_power(halves, steps) @ sector.launch()
    neutral = np.array([w.index(4) for w in sector.words])
    charge = np.array([w.index(label) for w in sector.words])
    pair = np.isin(charge, INSIDE)
    assert np.linalg.norm(cold[charge != pilot.E]) < 1e-14
    assert np.linalg.norm(cold[np.array(sector.electric) != 0]) < 1e-14
    # Record both final neutral positions. A zero at one pair is a real report.
    v = (
        np.column_stack([cold * (neutral == i) for i in range(4)])
        if sharp
        else cold[:, None]
    )
    prop = np.array([np.linalg.norm(cold[neutral == i]) ** 2 for i in range(4)])
    if steps == 1:
        assert np.allclose(
            prop,
            [float((i in INSIDE) == (k in INSIDE)) / 2 for i in range(4)],
            atol=1e-14,
            rtol=0,
        )
    # The E question and second AB passage are identical to the original pilot.
    v = entrance @ v
    at_e = (charge == pilot.E)[:, None]
    v = np.hstack((v * at_e, v * ~at_e))
    v = crossing @ v
    first = np.linalg.norm(v[pair]) ** 2
    v = entrance @ halves @ v
    incident = np.array([np.linalg.norm(v[charge == i]) ** 2 for i in range(5)])
    if mark:
        v = np.hstack((v * pair[:, None], v * ~pair[:, None]))
    v = crossing @ v
    return prop, float(first), incident, float(np.linalg.norm(v[pair]) ** 2)


def compare(label):
    with ctx.workprec(180):
        inc, first, blind, raw = pilot.coefficients(dynamics.Q[label])
        out, ins = [(raw[i] + raw[j]) / 2 for i, j in (OUTSIDE, INSIDE)]
        assert out - ins > 0
        exact = list(map(float, (out, ins)))
        shift = float(out - ins)
    table = {}
    for key, args in (
        ("matched", {}),
        ("no_stop", {"sharp": False}),
        ("two_visits", {"steps": 2}),
        ("mark", {"mark": True}),
        ("baseline", {"steps": 0}),
    ):
        hits = []
        for start in range(4):
            _, a, incoming, hit = balanced(label, start, **args)
            if key != "no_stop":
                assert abs(a - float(first)) < 1e-13
                assert np.max(abs(incoming - list(map(float, inc)))) < 1e-13
            hits.append(hit)
        table[key] = [round(p, 13) for p in hits]
    matched = table["matched"]
    assert np.allclose(matched, [*exact, *exact], atol=1e-13, rtol=0)
    assert abs(table["baseline"][1] - table["baseline"][3]) > 0.013
    assert abs(table["two_visits"][1] - table["two_visits"][3]) > 0.013
    assert abs(table["mark"][0] - float(blind)) < 1e-13
    return {
        "probabilities": table,
        "drop": shift,
        "relative_drop": 2 * shift / sum(exact),
        "entropy_over_drop_primary": log(2) / shift,
        "entropy_over_drop_extended": log(4) / shift,
    }


def trials():
    rng = np.random.default_rng(2026121705)
    size = 2**26
    data = {"manifest": stream.PIN, "seed": 2026121705, "per_primary_setting": size}
    for label in pilot.LABELS:
        z = compare(label)
        z["counts"] = {}
        for k, key in enumerate("ABCD"):
            p = z["probabilities"]["matched"][k]
            z["counts"][key] = int(rng.binomial(size, p))
        # Transfer an independently determined calibrated slope to two held corners.
        for h, g in (("A", "C"), ("B", "D")):
            assert abs(z["counts"][h] - z["counts"][g]) / size <= 8 / np.sqrt(size)
        data[str(label)] = z
    data["slope_per_exchange_generator_extended"] = 4 * log(4) / pi
    return data


if __name__ == "__main__":
    print(json.dumps(trials(), indent=2))
