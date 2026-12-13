"""Conditional quasienergy bounds from binary returns on the signed ten."""

from fractions import Fraction as F
from hashlib import sha256
import json
from math import comb
from pathlib import Path

from ...research.free_records.box import cli
from . import escape, memory

UNIT = 10**12
CAPS = (185, 27, 26, 21, 22)  # thousandths, in sweep order
ERROR = F(1, 10**5)
RESERVE = F(160, 10**6)
COUNTS = (4, 8, 12, 16, 20)


def coefficients():
    # H = (cos(delta) - .81) |sum_j p[j] exp(i j delta)|².
    p = [2, 4, 5, 4, 2]
    corr = [sum(a * b for a, b in zip(p, p[j:])) for j in range(5)] + [0, 0]
    arc = [
        F(corr[abs(j - 1)] + corr[j + 1], 2) - F(81, 100) * corr[j] for j in range(6)
    ]
    # In powers of z=exp(i delta), 4s = 2 - z - 1/z.
    # Laurent coefficient j of (4s)^k is (-1)^j binom(2k,k-j).
    phase = [
        sum(
            F(2 * (-1) ** j * comb(2 * k, k - j), k * k * comb(2 * k, k))
            for k in range(max(1, j), 6)
        )
        for j in range(6)
    ]
    return arc, phase


def certify(returns):
    """Only the 5 x 36 binary success frequencies enter these bounds."""
    if len(returns) != len(CAPS):
        raise ValueError("Five sweep stops required")
    # Hermitian perturbation in the measured 6 x 6 form. One diagonal
    # entry and five complex off-diagonal entries per row.
    assert F(283, 100) ** 2 > 8
    assert (1 + 5 * F(283, 100)) * (ERROR + F(1, 2 * UNIT)) < RESERVE
    caps = [F(v, 1000) for v in CAPS]
    for bank, cap in zip(returns, caps, strict=True):
        threshold = UNIT * (1 - cap**2 + RESERVE)
        assert threshold.denominator == 1
        escape.certify([UNIT - x for x in bank], int(threshold))

    def peak(m):
        return m + 2 * sum((m - j) * caps[j - 1] for j in range(1, m))

    def lower_cos(t):
        return 1 - t**2 / 2 + t**4 / 24 - t**6 / 720

    def mean_lower(c):
        return c[0] - 2 * sum(abs(x) * v for x, v in zip(c[1:], caps, strict=True))

    width = 2 * (lower_cos(F(1, 4)) + lower_cos(F(3, 4)))
    arc, phase = coefficients()
    # cos(pi/5) = (1 + sqrt(5))/4.
    assert (4 * F(81, 100) - 1) ** 2 > 5
    assert peak(6) / 36 < F(232, 1000)
    assert peak(4) / width**2 < F(456, 1000)
    assert mean_lower(arc) / (F(19, 100) * 17**2) > F(77, 10000)
    assert mean_lower(phase) > 16 * F(3787, 10000) ** 2
    return dict(
        single_line_upper=0.232,
        one_radian_arc_upper=0.456,
        fifth_circle_lower=0.0077,
        squared_phase_lower=str(mean_lower(phase)),
        rms_per_count_lower=0.3787,
        arc_laurent=[str(a) for a in arc],
        phase_laurent=[str(a) for a in phase],
    )


def read(mounted=False):
    raw = Path(escape.__file__).with_suffix(".json").read_bytes()
    record = json.loads(raw)
    previous = json.loads(Path(memory.__file__).with_suffix(".json").read_bytes())
    assert sha256(raw).hexdigest() == previous["input_sha256"]
    assert memory.source(mounted)[0]["manifest_sha256"] == record["manifest"]
    counts = [r["count"] for r in record["release"] if "return_block" in r]
    assert tuple(counts) == COUNTS
    # Source amplitudes predict probabilities. The decoder receives no amplitudes.
    banks = [escape.tomography(a) for a in memory.moments(record)[1:]]
    return dict(
        manifest=record["manifest"],
        escape_sha256=sha256(raw).hexdigest(),
        holders=record["holders"],
        layers=record["layers"],
        counts=counts,
        probability_error=float(ERROR),
        matrix_reserve=float(RESERVE),
        norm_caps_thousandths=list(CAPS),
        return_trillionths=banks,
        bounds=certify(banks),
    )


if __name__ == "__main__":
    cli(read, __file__)
