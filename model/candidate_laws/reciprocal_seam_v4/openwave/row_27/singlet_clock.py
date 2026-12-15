"""A timed branch and a held repeat test on the prepared nine-holder guide."""

from fractions import Fraction as F
import json
from math import log
from pathlib import Path

from ..row_26 import nested_screen as source

OUT = Path(__file__).with_suffix(".json")
CUTS = {"GHI": ("GH", "GI", 2), "BFA": ("BF", "AB", 4)}


def spectrum(w):
    """Per-colour eigenvalues in 10, both 8s, and 1, on this line only."""
    x = w - F(4, 9)
    return F(1, 27) - x / 15, F(1, 27) + x / 12, F(1, 27) - 2 * x / 3


def panel(w):
    sym, mix, alt = spectrum(w)
    assert min(sym, mix, alt) > 0 and 10 * sym + 16 * mix + alt == 1
    return dict(
        switch=w,
        wait_0_1_censored=[F(1, 3), w / 2, F(2, 3) - w / 2],
        capped_wait=F(4, 3) - w / 2,
        repeat_flip=w / 2,
        odd_then_equal=w / 8,
        odd_then_both_singletons=w / 24,
        log_mix_over_sym=round(log(mix / sym), 12),
        log_mix_over_alt=round(log(mix / alt), 12),
    )


def report():
    data = json.loads(source.OUT.read_bytes())
    assert data["manifest_sha256"] == source.reg.DIGEST
    records = {}
    for name, (first, second, start) in CUTS.items():
        arms = data["regions"][name]["panels"]
        lo, ref, hi = [panel(F(row["price_change_probability"])) for row in arms]
        dw = hi["switch"] - lo["switch"]
        records[name] = dict(
            contacts=[first, second],
            local_records=[start, start + 1],
            low=lo,
            reference=ref,
            high=hi,
            high_minus_low_wait=-dw / 2,
            high_minus_low_odd_then_equal=dw / 8,
            gap_slopes_per_t=[F(81, 20) * 4 * dw, F(81, 4) * 4 * dw],
        )
    return dict(
        manifest_sha256=source.reg.DIGEST,
        scope="Prepared source. Censored waiting in local records and class modular gaps, without proper time.",
        records=records,
    )


if __name__ == "__main__":
    print(json.dumps(report(), default=str, allow_nan=False, indent=2))
