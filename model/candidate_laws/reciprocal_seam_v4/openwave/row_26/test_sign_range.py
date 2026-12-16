"""Verify the envelopes and test real preparations by resolving sign strings."""

from itertools import product
import json
from math import log

import numpy as np

from . import sign_range as sr
from .regional_null import count_effects, directions


def test_certificate():
    saved = json.loads(sr.OUT.read_text())
    assert saved == sr.receipt() and saved["vertices"] == 46
    for group in saved["intervals"].values():
        for item in group.values():
            assert item["width"] < log(2) * saved["scale"]
    assert [saved["intervals"]["sum"][k]["width"] for k in sr.KINDS] == [
        57037,
        39496,
        48940,
    ]


def test_complement_and_stationary_price_controls():
    n = sr.nb
    v, r = directions()
    scales = json.loads(sr.OUT.read_text())["intervals"]

    def entropy(probs):
        return -sum(q * log(q) for q in probs if q > 0)

    arms = [n.ID / 20, (n.ID + r) / 20, (n.ID - r) / 20, n.ID / 20 + v / 4096]
    for arm in arms:
        assert np.min(np.linalg.eigvalsh(arm)) > -1e-13
        total = np.zeros(3)
        for name, g, edges in (("B", n.ID, (1, 3)), ("A", n.B, (0, 2, 4))):
            rho = g @ arm @ g.conj().T
            p = []
            for signs in product((1, -1), repeat=len(edges)):
                branch = rho
                for sign, edge in zip(signs, edges, strict=True):
                    swap = n.swap(edge)
                    branch = (branch + sign * swap @ branch) / 2
                p.append(branch.trace().real)
            assert min(p) >= -1e-14 and abs(sum(p) - 1) < 1e-13
            count = [np.vdot(rho, e).real for e in count_effects(edges)]
            singles = [np.vdot(rho, n.P[j]).real for j in edges]
            measured = np.array(
                [entropy(p), entropy(count), sum(entropy([x, 1 - x]) for x in singles)]
            )
            if arm is arms[1] or arm is arms[2]:
                # The two preparations saturate the full one-bit drop, while
                # every single-link probability retains its blank value.
                assert np.max(abs(np.array(singles) - 0.3)) < 1e-14
                if name == "A":
                    assert abs(p[-1] - (0 if arm is arms[1] else 0.1)) < 1e-14
            total += measured
            for k, value in zip(sr.KINDS, measured, strict=True):
                assert (
                    scales[name][k]["lower"]
                    <= value * sr.SCALE
                    <= scales[name][k]["upper"]
                )
        for k, value in zip(sr.KINDS, total, strict=True):
            assert (
                scales["sum"][k]["lower"]
                <= value * sr.SCALE
                <= scales["sum"][k]["upper"]
            )
