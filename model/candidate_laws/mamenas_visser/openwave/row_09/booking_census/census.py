"""Exhaust the finite internal booking menu and certify its resolution limit."""
import hashlib
import json
import math
from collections import Counter
from fractions import Fraction
from pathlib import Path

import numpy as np
from mpmath.ctx_iv import MPIntervalContext

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_formation import dynamic_slice as formation

HERE = Path(__file__).resolve().parent
CENTER = HERE.parents[1] / "submission_readiness/new_material/archive_data/center.records.json"
CENTER_SHA = "6410ef579b976b896acb78f245e57b56a9f3ab054d9ba98ba051248376a58b1a"
BANK_SIZE = 8


def squared_contrast(negatives, size):
    if type(size) is not int or type(negatives) is not int or not 0 <= negatives <= size or size < 1:
        raise ValueError("Invalid count or bank size")
    return min(Fraction(2), Fraction(4 * negatives, size))


def inertia_ratio(x, ctx):
    """Once-per-shift inertia divided by the common-clock strong reference."""
    theta_factor = ctx.pi * (1 + ctx.sqrt(5)) / 40
    x_iv = ctx.mpf(x.numerator) / x.denominator
    return ctx.tan(theta_factor * ctx.sqrt(x_iv * (4 + x_iv))) / ctx.tan(theta_factor * ctx.sqrt(12))


def sensitivity():
    ctx = MPIntervalContext()
    ctx.dps = 50
    cut = ctx.mpf(1) / 19

    def qualifies(size):
        value = inertia_ratio(squared_contrast(1, size), ctx)
        if value < cut:
            return True
        if value > cut:
            return False
        raise ArithmeticError("Increase interval precision to resolve the cut")

    hi = 2
    while not qualifies(hi):
        hi *= 2
    lo = hi // 2
    while hi - lo > 1:
        mid = (hi + lo) // 2
        if qualifies(mid):
            hi = mid
        else:
            lo = mid
    if qualifies(lo) or not qualifies(hi) or not inertia_ratio(squared_contrast(2, hi), ctx) > cut:
        raise ArithmeticError("Uncertified boundary for a unique one-negative class")
    # For any qualifying k, k/B < 1/lo. At B >= 2*lo, apply Markov to
    # 4**(-k), whose expectation is (5/8)**B under fair independent signs.
    peak = Fraction(hi, 2**hi)
    if 4 * Fraction(5, 8)**lo >= 1 or 16 * Fraction(5, 8)**(2*lo) >= peak:
        raise ArithmeticError("Large-bank upper bound does not certify the maximum")
    return {
        "last_excluded_bank_size": lo, "first_admitting_bank_size": hi,
        "one_negative_ratios": [float(inertia_ratio(squared_contrast(1, n), ctx).mid) for n in (lo, hi)],
        "qualifying_probability_for_orthogonal_witnesses": str(peak),
    }


def menu():
    if formation.SHOTS != BANK_SIZE or len(law.LABELLING) != 30:
        raise ValueError("Unexpected formation instrument")
    ctx = MPIntervalContext()
    ctx.dps = 40
    classes = Counter(word.bit_count() for word in range(2**BANK_SIZE))
    rows = []
    for k, multiplicity in sorted(classes.items()):
        x = squared_contrast(k, BANK_SIZE)
        # An independent matrix evaluation on both orientations of all internal seams.
        spectra = []
        for edge in law.LABELLING:
            for a, b in (edge, edge[::-1]):
                block = formation.rotation(a, b, k)[:3, :3]
                cosine = (np.trace(block).real - 1) / 2
                gamma = math.acos(np.clip(cosine, -1, 1))
                spectra.append(gamma)
        expected = math.pi * ((1 + math.sqrt(5)) / 2) * math.sqrt(float(x * (4 + x))) / 20
        np.testing.assert_allclose(spectra, expected, atol=2e-12, rtol=0)
        rows.append({"negatives": k, "words": multiplicity, "squared_contrast": str(x),
                     "gap": expected, "ratio": None if not k else float(inertia_ratio(x, ctx).mid)})
    return rows


def archive_census(path=CENTER):
    raw = path.read_bytes()
    if hashlib.sha256(raw.replace(b"\r\n", b"\n")).hexdigest() != CENTER_SHA:
        raise ValueError("Central observer extract differs from its archived digest")
    (owner,) = json.loads(raw)["owners"]
    history = owner["history"]
    if [r["sweep"] for r in history] != list(range(1, 1001)):
        raise ValueError("Missing or reordered sweep")
    halves = np.zeros((2, len(law.LABELLING), BANK_SIZE + 1), dtype=int)
    for i, record in enumerate(history):
        banks = record["sign_banks"]
        if len(banks) != 33 or any(type(v) is not int or not 0 <= v <= 255 for v in banks):
            raise ValueError("Invalid center booking record")
        for seam, byte in enumerate(banks[:30]):
            halves[i // 500, seam, byte.bit_count()] += 1
    if np.any(halves.sum(axis=2) != 500):
        raise ValueError("Incomplete internal seam history")
    return {"center_sha256": CENTER_SHA, "owner": owner["owner"], "seam_order": law.LABELLING,
            "counts_per_half_seam_and_k": halves.tolist(),
            "total_by_k": halves.sum(axis=(0, 1)).tolist()}
