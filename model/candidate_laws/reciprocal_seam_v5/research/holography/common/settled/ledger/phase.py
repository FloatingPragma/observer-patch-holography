"""Calibrate three pair offsets on the same sharp fork with a charged neighbour."""

from itertools import product
from math import sqrt

import numpy as np
from flint import acb, arb, ctx

from ..journey.electric import s

law = s.dynamics


def trial(model, offsets):
    # All three labels are different. Relative energy of each charged
    # pulse is varied at unchanged exchange strength and electric term.
    g = arb.pi() / 4
    out = [acb(1), *[acb(0)] * 5]
    energy = [sum(int(x) ** 2 for x in f) for f in model.fluxes]
    results = []
    for step in range(7):
        op = step % 2
        new = []
        for j, word in enumerate(model.words):
            k = int(model.swaps[op, j])
            assert j != k
            i, h = (model.owners.index(a) for a in model.edges[op])
            # Presence of 4 maps to the first parameter. Presence of
            # the vacancy instead maps to the second. Blank 4,0 is fixed.
            charge = int(word[i] in (1, 2) or word[h] in (1, 2))
            shift = offsets[int(4 not in (word[i], word[h]))] * charge
            d = arb(energy[j] - energy[k]) / 216
            a = (g * g + d * d).sqrt()
            u = acb(a.cos(), -d * a.sin() / a)
            v = acb(0, g * a.sin() / a)
            phase = acb(0, -g - shift - arb(energy[j] + energy[k]) / 216).exp()
            new.append(phase * (u * out[j] + v * out[k]))
        out = new
        results.append(out[0].real * out[0].real + out[0].imag * out[0].imag)
    return results


def calibrate(labels):
    # B=4 copies with A,D vacant, edges A-B then B-D.
    assert labels[6 - 3] == 0 and labels[9 - 3 :] == [1, 2]
    bare = law.Sector([(6, 7), (7, 8)], {6: 0, 7: 4, 8: 0}, [0, 0])
    neutral = [abs(bare.evolve(j)[0]) ** 2 for j in (1, 3, 5)]
    assert np.allclose(neutral, [1 / 2, 1 / 8, 29 / 32], atol=1e-14, rtol=0)
    cosine = ((1 - neutral[0]) ** 3 + (1 - neutral[0]) ** 2 - neutral[1]) / (
        2 * (1 - neutral[0]) ** 2.5
    )
    assert abs(cosine - 1 / sqrt(2)) < 1e-13
    swap = law.Sector([(9, 10)], {9: 1, 10: 2}, [4])
    assert abs(abs(swap.evolve(1)[1]) ** 2 - 0.5) < 1e-13
    with ctx.workprec(190):
        g = arb.pi() / 4
        d = arb(1) / 216
        a = (g * g + d * d).sqrt()
        p = (g * a.sin() / a) ** 2
        phi = (d * a.tan() / a).atan()
        alpha = phi + 3 * d
        alias = -2 * alpha
        c = g.cos()
        W = (1 - p) * (
            (1 - p) * c * c + p * p - 2 * p * c * (1 - p).sqrt() * alpha.cos()
        )
        readings = []
        for col in (1, 2):
            for start in (7, 8):
                site = {7: 4 * int(start == 7), 8: 4 * int(start == 8), 9: col}
                t = law.Sector([(8, 9), (7, 8)], site, [0, 0])
                assert t.layers == ((0,), (1,))
                natural = trial(t, (0, 0))
                for step, v in enumerate(natural):
                    assert abs(float(v) - abs(t.evolve(step + 1)[0]) ** 2) < 2e-14
                assert abs(natural[2] - W) < arb("1e-45")
                barred = trial(t, (-g, 0) if start == 7 else (0, -g))
                assert barred[2] > arb("0.069")
                for m, n in product((0, 1), repeat=2):
                    values = trial(t, (alias * m, alias * n))
                    assert abs(values[2] - W) < arb("1e-45")
                    if m + n:
                        assert abs(values[6] - natural[6]) > arb("0.00014")
                    if col == 1 and start == 7:
                        readings.append([m, n, round(float(values[6]), 12)])
        return {
            "B_return_after_1_3_5": [round(float(z), 12) for z in neutral],
            "charged_return_after_3": round(float(W), 12),
            "relative_offset_second_choice": round(float(alias), 12),
            "charged_return_after_7_on_B_launch": readings,
            "omitting_selected_offset_return_after_3": round(float(barred[2]), 12),
        }
