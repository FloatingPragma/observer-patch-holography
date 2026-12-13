"""Independent forward and backward signed word expansion with direct link prices."""

from collections import defaultdict
from functools import lru_cache
import cmath
import json
from math import pi
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import expm

from . import return_mask as m

INITIAL = ((1023, 1), (1024, -3), (1027, 1), (1028, 1))


@lru_cache(None)
def active(old, new):
    h = np.diag([old, new]) / 108 + pi / 4 * np.array([[1, -1], [-1, 1]])
    return expm(-1j * h)[:, 0]


def action(ket, layer, electric, reverse=False):
    weights = defaultdict(complex)
    for word, amp in ket.items():
        charges = dict(word)
        last = prefix = price = 0
        for site, q in word:
            if prefix:
                price += prefix**2 * (site - last)
            prefix += q
            last = site
        terms = [(charges, 1)]
        for j in sorted(
            {x for site in charges for x in (site, site - 1) if x in layer}
        ):
            a, b = charges.get(j, 0), charges.get(j + 1, 0)
            if a == b:
                continue
            base = sum(q for x, q in word if x < j)
            price -= (base + a) ** 2
            u, v = active(electric * (base + a) ** 2, electric * (base + b) ** 2)
            expanded = []
            for d, f in terms:
                expanded.extend([(d, u * f), ({**d, j: b, j + 1: a}, v * f)])
            terms = expanded
        for d, f in terms:
            out = tuple(sorted((j, q) for j, q in d.items() if q))
            coeff = f * cmath.exp(-1j * electric * price / 108)
            weights[out] += amp * (coeff.conjugate() if reverse else coeff)
    return weights


@pytest.mark.parametrize("variant", ["registered", "no_electric", "blocked"])
def test_reconstruct(variant):
    data, _, layers, _ = m.b.setup()
    doc = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())
    assert data["manifest_sha256"] == doc["manifest_sha256"]
    assert data["source_offsets"][1022:1030] == doc["holders_1022_1029"]
    readings = doc[variant]
    electric = variant != "no_electric"
    order = [
        set(layer) - ({1025} if variant == "blocked" else set()) for layer in layers
    ]
    forward = {INITIAL: 1}
    for layer in order:
        forward = action(forward, layer, electric)
    branches = [{} for _ in range(4)]
    for word, z in forward.items():
        occupied = dict(word)
        bits = 2 * (1022 in occupied) + (1029 in occupied)
        assert (bits == 3) == (word[-1][0] - word[0][0] >= 7)
        branches[bits][word] = z
    np.testing.assert_allclose(
        [sum(abs(x) ** 2 for x in d.values()) for d in branches],
        readings["flags"],
        atol=2e-13,
        rtol=0,
    )
    for layer in order:
        branches = [action(b, layer, electric) for b in branches]
    inverse = {INITIAL: 1}
    for n in ("14", "21", "28"):
        rec = readings["reports"][n]
        arm = [
            sum(np.conj(z) * b.get(k, 0) for k, z in inverse.items()) for b in branches
        ]
        np.testing.assert_allclose(
            np.abs(arm) ** 2, rec["recorded_joint"], rtol=0, atol=2e-13
        )
        assert abs(abs(sum(arm)) ** 2 - rec["no_mask"]) < 2e-13
        assert abs(np.conj(arm[0]) * arm[3] - complex(*rec["coefficient"])) < 2e-13
        for j, z in enumerate([1, 1j, -1, -1j]):
            prob = abs(arm[0] + z * (arm[1] + arm[2]) + z * z * arm[3]) ** 2
            assert abs(rec["four"][j] - prob) < 2e-13
        for j in range(3):
            for k in range(3):
                z, w = [cmath.exp(2j * pi * h / 3) for h in (j, k)]
                value = abs(arm[0] + w * arm[1] + z * arm[2] + z * w * arm[3]) ** 2
                assert abs(value - rec["nine"][j][k]) < 2e-13
        if variant == "blocked" or n == "14":
            assert abs(arm[0] * arm[3] - arm[1] * arm[2]) < 2e-13
        if n != "28":
            for layer in reversed(order):
                inverse = action(inverse, layer, electric, reverse=True)


def test_product_replay_and_both_single_masks():
    a = np.array([1j, 2]) / 5
    b = np.array([2, -1j]) / 4
    rec = m.settings(np.kron(a, b))
    assert abs(rec["gap"]) < 1e-15 and abs(complex(*rec["coefficient"])) > 1e-3
    for phase in ([1, 1, -1, -1], [1, -1, 1, -1]):
        other = m.settings(np.kron(a, b) * phase)
        assert rec["recorded_joint"] == other["recorded_joint"]
        assert (
            abs(complex(*rec["coefficient"]) + complex(*other["coefficient"])) < 1e-15
        )
    assert (
        abs(sum(cmath.exp(-4j * pi * k / 5) * rec["no_mask"] for k in range(5))) < 1e-15
    )


def test_five_bank_resolution():
    doc = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())
    rec = doc["registered"]["reports"]["28"]
    eps = doc["error"]
    _, a, b, _ = rec["recorded_joint"]
    # One budget to move the predicted means, a second to infer the lower gap.
    assert rec["minus_real"] - eps - np.sqrt((a + 2 * eps) * (b + 2 * eps)) > 1e-5
    for variant in ("no_electric", "blocked"):
        assert doc[variant]["reports"]["28"]["real_gap_with_error"] < 0
