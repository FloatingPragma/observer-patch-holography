"""Replay the source bounds and check two finite completions against mode clocks."""

from fractions import Fraction as F
from itertools import product
import json

import numpy as np
from model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.opening import (
    phase,
)
from model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.stress import (
    work,
)


def test_bounds():
    assert phase.p.send.m.matches(phase.HERE / "phases.json", phase.data())
    assert phase.p.send.m.matches(phase.HERE / "readings.json", phase.p.run())
    assert json.loads(json.dumps(work.run())) == json.loads(
        (work.HERE / "readings.json").read_bytes()
    )
    errors = [F(-1, 100000), F(1, 100000)]
    for a, b, c in product(errors, repeat=3):
        lo, hi = work.correction(a, F(1, 54) + b, F(29, 486) + c)
        assert 13 < lo * 2448 < hi * 2448 < 14
    assert work.correction(F(0), F(0), F(0)) == (0, 0)


def test_spectral_completions():
    _, patches, _ = phase.p.send.m.source_data()
    opening = json.loads((phase.HERE / "readings.json").read_bytes())
    for case, raw in zip(work.run()["cases"], opening["cases"], strict=True):
        patch = next(u for u in patches if u["ids"][:2] == case["faces"])
        edge = next(
            i for i, t in enumerate(patch["taps"]) if [t[0], t[3]] == raw["partners"]
        )
        left, right = map(np.array, (patch["left"], patch["right"]))
        for cut in [False, True]:
            unit = np.eye(len(patch["corners"]))
            boundary = unit[left] - (right[:, None] >= 0) * unit[right]
            if cut:
                boundary[right < 0] = 0
            stiffness = (6 * boundary / np.array(patch["corners"])) @ boundary.T
            eigen, bases = np.linalg.eigh(stiffness)
            active = eigen > 1e-9
            assert max(eigen) < 9 + 1e-12
            weights = bases[edge, active] ** 2 / 8
            lo, hi = map(lambda s: float(F(s)), case["correction"])
            for h in [1 / 3, 1 / 6]:
                angle = 2 * np.arcsin(h * np.sqrt(eigen[active]) / 2)
                correction = weights @ (angle / np.sin(angle) - 1)
                if h == 1 / 3:
                    assert lo < correction < hi
                else:
                    assert 0 < correction < lo / 3
                if case["faces"][0] == 77348:
                    charge = -12 / 2448
                    assert (charge + correction > 0) == (h == 1 / 3)
