"""Independent products, feedback and the limit of the visit-103 witness."""

import json
from fractions import Fraction as F
from math import log, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import pair_interruptions as record


def test_both_holders():
    report = record.report()
    assert report == json.loads(Path(record.__file__).with_suffix(".json").read_text())
    assert sqrt(log(2 * 4 * 352 / 0.001) / (2 * report["trials"])) + 1e-10 < float(
        record.E
    )
    assert sum(row[0] for row in report["charges"].values()) == 352
    for q, row in report["charges"].items():
        _, gap, blind, tight, feedback = row
        assert gap >= 53233 and blind < 688000000 and feedback > 70000000
        assert tight < {"1": 8600000, "3": 100000, "4": 40000}[q]
        assert F(999915, 10**6) ** 102 < 1 - F(tight, record.UNIT)


def test_all_record_sets_by_independent_recurrence():
    report = record.report()
    for q in (1, 3, 4):
        # Two charge orders including their ledgers. Add the common phase too.
        g = np.pi / 4
        step = expm(-1j * np.array([[g, -g], [-g, g + q * q / 108]]))
        hit = np.array(
            [abs(np.linalg.matrix_power(step, j)[1, 0]) ** 2 for j in range(258)]
        )
        bias = 1 - 2 * hit
        # All partitions by the last segment, carrying both extrema.
        extrema = np.ones((104, 2))
        for t in range(1, 104):
            prefix = extrema[:t] * bias[t:0:-1, None]
            extrema[t] = [prefix.min(), prefix.max()]
        forced = (1 - prefix[1:].max()) / 2
        assert forced - hit[103] > report["charges"][str(q)][1] / record.UNIT
        # At 257 an unobserved mixture of fixed-date copies can fool one rate.
        if q in (1, 4):
            contrasts = bias[1:257] * bias[256:0:-1] - bias[257]
            assert min(contrasts) < -1e-5 and max(contrasts) > 0.006
        # At 103, letting the next detector depend on the answer also fools it.
        v = hit[101]
        interrupted = 2 * hit[1] * (1 - hit[1])
        lo = (1 - v) * interrupted + v * (1 - hit[2])
        hi = (1 - v) * hit[2] + v * (1 - interrupted)
        assert lo < hit[103] - 0.07 and hit[103] + 0.07 < hi
