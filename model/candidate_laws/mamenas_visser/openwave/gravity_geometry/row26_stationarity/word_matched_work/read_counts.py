"""Infer work and both chart volumes from the published observer counts."""
import gzip
import hashlib
import json
from importlib import import_module
import sys

import numpy as np

from . import __main__ as study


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


def check(data, reads, laws):
    c = study.controller
    for station in data["stations"].values():
        scales = station["calibration"]
        ranges(scales, reads)
        banks = station["banks"]
        volumes = []
        for field, matched in (("unmatched_stopped_counts", False), ("matched_stopped_counts", True)):
            panels = station[field]
            sizes = {}
            for key, panel in panels.items():
                ranges(panel, reads)
                bank = banks[key]
                flags = np.asarray(bank["word_flag_counts"])
                if flags.shape != (3, 4096, 4) or flags.dtype.kind not in "iu" or flags.min() < 0:
                    raise ValueError("Incomplete source words")
                if int(flags.sum()) + sum(bank["veto_by_mask"]) != study.STARTS:
                    raise ValueError("Lost source starts")
                sizes[key] = int(flags[2 if matched else 1:].sum())
                denominator = bank["word_matching_count" if matched else "original_kept_count"]
                if sizes[key] != denominator or flags[2, :, 1].sum() != bank["matched_plus_kept_after_matching"]:
                    raise ValueError("Work or clock attached to a different cohort")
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
    check(json.loads(payload), reads, bench.signs()[0])
    print("Both stations reproduce the archived work contrast and both volume comparisons from their counts.")


if __name__ == "__main__":
    main()
