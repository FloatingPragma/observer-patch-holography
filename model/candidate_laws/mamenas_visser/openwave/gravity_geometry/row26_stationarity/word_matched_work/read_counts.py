"""Infer work and both chart volumes from the published observer counts."""
import gzip
import hashlib
import json
from importlib import import_module
from math import atan2, hypot, log, pi, sin, sqrt
import sys

import numpy as np

from . import __main__ as study
from ..conditioned_stress import control_work


SHA256 = "4604af06f9d8c391444fb6e6994cfe6d3f7b1824ee4602e399ad3a47738fb300"


def ranges(panel, reads):
    c = study.controller
    for mask, ruler in zip(c.STOP_WORDS, panel, strict=True):
        if len(ruler) != 2:
            raise ValueError("Missing a seam class")
        for arm in ruler:
            cycles = arm["cycle_counts"]
            if len(cycles) != 2 or sum(r[0] for r in cycles) != c.RANGES:
                raise ValueError("Lost a ranging cohort")
            for row in cycles:
                n, tick, signs = row
                if any(type(v) is not int or v < 0 for v in (n, tick, *signs)):
                    raise ValueError("Invalid stopped-clock count")
                reads.decode(row, mask)
            if sum(r[1] for r in cycles) / c.RANGES != arm["range"]:
                raise ValueError("Range differs from the observed tick count")


def work_calibration(meter):
    n = control_work.CLOCK_STARTS
    plus = meter["plus"]
    if len(plus) != 2 or any(type(v) is not int or not 0 <= v <= n for v in plus):
        raise ValueError("Invalid work clock counts")
    x, y = (2*v/n - 1 for v in plus)
    allowance = sqrt(study.controller.FAMILY_LOG / (2*n))
    angle_error = 4 * allowance
    # The simultaneous quadrature intervals fit in this disk. Require its
    # entire angular span to fit the published fixed-width calibration.
    if hypot(x, y) * sin(angle_error) < sqrt(8) * allowance:
        raise ValueError("Work clock visibility cannot resolve the published interval")
    gap = atan2(y, x) / control_work.EXPOSURE
    error = angle_error / control_work.EXPOSURE
    np.testing.assert_allclose(meter["gap"], gap, atol=1e-12, rtol=0)
    np.testing.assert_allclose(meter["gap_interval"], [gap-error, gap+error], atol=1e-12, rtol=0)
    if gap <= error or gap + error >= pi / control_work.EXPOSURE:
        raise ValueError("Work clock is unresolved")


def source_counts(bank, reference):
    flags = np.asarray(bank["word_flag_counts"])
    veto = bank["veto_by_mask"]
    if (flags.shape != (3, 4096, 4) or flags.dtype.kind not in "iu" or flags.min() < 0
            or flags.max() > study.STARTS or len(veto) != 63
            or any(type(v) is not int or not 0 <= v <= study.STARTS for v in veto)):
        raise ValueError("Incomplete word or veto bank")
    if int(flags.sum()) + sum(veto) != study.STARTS:
        raise ValueError("Lost source starts")
    before = int(flags[1:].sum())
    words = flags[2].sum(axis=1)
    after = int(words.sum())
    if (after <= 0 or before != bank["original_kept_count"] or after != bank["word_matching_count"]
            or flags[2, :, 1].sum() != bank["matched_plus_kept_after_matching"]):
        raise ValueError("Work or clock attached to a different cohort")
    tv = np.abs(words/after - reference).sum()/2
    bound = sqrt((len(words)*log(2) + study.controller.FAMILY_LOG)/(2*after))
    np.testing.assert_allclose([bank["matched_word_reference_total_variation"],
                                bank["matched_word_reference_total_variation_bound"]],
                               [tv, bound], atol=1e-12, rtol=0)
    if tv >= bound:
        raise ValueError("Matching fails on the measured twelve-tag distribution")
    return before, after


def check(data, reads, bench):
    c = study.controller
    if set(data["stations"]) != {str(seed) for seed in study.SEEDS}:
        raise ValueError("Missing work station")
    laws = bench.signs()[0]
    for station in data["stations"].values():
        work_calibration(station["work_meter"])
        scales = station["calibration"]
        ranges(scales, reads)
        banks = station["banks"]
        keys = {str(a) for a in study.ARMS}
        if set(banks) != keys:
            raise ValueError("Missing preparation")
        cohorts = {key: source_counts(bank, bench.P0) for key, bank in banks.items()}
        volumes = []
        for field, matched in (("unmatched_stopped_counts", False), ("matched_stopped_counts", True)):
            panels = station[field]
            if set(panels) != keys:
                raise ValueError("Missing clock preparation")
            for panel in panels.values():
                ranges(panel, reads)
            sizes = {key: after if matched else before for key, (before, after) in cohorts.items()}
            volumes.append(study.volume_ranges(panels, scales, sizes, laws, reads))
        for a in c.STRAINS:
            plus, minus = str(a), str(-a)
            raw, held = [[c.difference(x, y) for x, y in zip(v[plus], v[minus], strict=True)]
                         for v in volumes]
            work = study.compare((banks[plus], banks[minus]), held, station["work_meter"])
            saved = station["contrasts"][plus]
            for got, expected in ((raw, saved["ordinary_chart_volume_contrasts"]),
                                  (held, saved["matched_chart_volume_contrasts"]),
                                  (work["matched_plus_cost_per_matched_word_difference"],
                                   saved["matched_plus_cost_per_matched_word_difference"])):
                np.testing.assert_allclose(got, expected, atol=1e-12, rtol=0)
            if not (raw[0][0] > 0 > raw[1][1] and all(lo <= 0 <= hi for lo, hi in held)
                    and work["matched_plus_cost_per_matched_word_difference"][0] > 0):
                raise ValueError("Work and volume readings do not establish the stated contrast")


def main():
    payload = gzip.decompress(study.RECEIPT.read_bytes())
    if hashlib.sha256(payload).hexdigest() != SHA256:
        raise ValueError("Stored observer bank differs from the published acquisition")
    bench = study.controller.source_bench()
    sys.path.insert(0, str(study.controller.SOURCE))
    try:
        reads = import_module("readouts")
    finally:
        sys.path.remove(str(study.controller.SOURCE))
    check(json.loads(payload), reads, bench)
    print("Both stations reproduce the archived work contrast and both volume comparisons from their counts.")


if __name__ == "__main__":
    main()
