"""A reference from tags on separate trials, without prices or a turn model."""

import json
from pathlib import Path
import sys

import numpy as np

from model.candidate_laws.duet.openwave.free_signal import lottery
from model.candidate_laws.duet.receipts import same

OUT = Path(__file__).with_suffix(".json")


def orient(ticks, bit, k, tag, heard):
    """Train only on trials lacking the ordered pair of face addresses."""
    calibration = heard < 2
    cells = 2 * ticks + bit
    score = 2 * 1j**k * np.where(tag == 0, 1, np.where(tag == 3, -1, 0))
    # The reference components are even integers. Zero reference gives zero score.
    counts = np.bincount(cells[calibration], minlength=int(cells.max()) + 1)
    sums = np.zeros(len(counts), complex)
    np.add.at(sums, cells[calibration], score[calibration])
    unit = sums / np.where(sums == 0, 1, np.abs(sums))
    rotated = score * np.conj(unit[cells])
    table = [
        [j // 2, j % 2, int(n), int(z.real), int(z.imag)]
        for j, (n, z) in enumerate(zip(counts, sums, strict=True))
        if n
    ]
    return rotated, (sums[cells] != 0), table


def compare(mask, supported, sign, rotated):
    """Null variance conditions on the unsigned measurements and learned directions."""
    real = rotated[mask].real
    signed = sign[mask] * rotated[mask].imag
    n = len(signed)
    total = float(signed.sum())
    variance = float(signed @ signed)
    standardized = total / np.sqrt(variance)
    # Signs are independent fair coins under the no-source-response null.
    # cosh(x) <= exp(x^2/2) and Chernoff give a finite two-sided bound.
    bound = min(1.0, 2 * np.exp(-0.5 * standardized**2))
    return dict(
        eligible=n,
        supported=int((mask & supported).sum()),
        real=float(real.sum()),
        signed=total,
        angle=float(np.arctan2(total, real.sum())),
        per_opening=total / lottery.N,
        null_variance=variance,
        null_se_per_opening=float(np.sqrt(variance) / lottery.N),
        null_sd_units=float(standardized),
        null_tail_bound=float(bound),
        mean_per_selected=float(total / n),
        sample_se_selected=float(np.std(signed, ddof=1) / np.sqrt(n)),
    )


def collect(data):
    if not __debug__:
        raise RuntimeError("Enable assertions")
    kept = data["kept"]
    ticks, bit, k, tag, heard, sign = (
        data[key][kept] for key in ("ticks", "bit", "k", "tag", "heard", "s")
    )
    assert np.all(np.isin(sign, [-1, 1]))
    rotated, supported, table = orient(ticks, bit, k, tag, heard)
    held = heard == 2
    primary = compare(held, supported, sign, rotated)
    # Only the following breakdown gets to see whether both releases happened.
    delivered = data["stage"][kept] == 2
    assert not np.any(delivered & ~held)
    late = compare(delivered, supported, sign, rotated)
    control = compare(held & ~delivered, supported, sign, rotated)
    for field in ("signed", "real", "eligible", "supported", "null_variance"):
        assert abs(late[field] + control[field] - primary[field]) < 2e-10
    # Check the proposed angle after decoding. For a true angle theta,
    # E[I cos(theta) - R sin(theta)] = 0 even with noisy references.
    theta = 5 / 18
    z = rotated[delivered]
    residual = sign[delivered] * z.imag * np.cos(theta) - z.real * np.sin(theta)
    late.update(
        perpendicular=float(residual.mean()),
        perpendicular_se=float(residual.std(ddof=1) / np.sqrt(len(z))),
    )
    return dict(
        seed=lottery.SEED,
        openings=lottery.N,
        kept=int(kept.sum()),
        train=int((heard < 2).sum()),
        references=table,
        addresses=primary,
        delivered=late,
        undelivered=control,
    )


def verify(data):
    receipt = collect(data)
    assert same(receipt, json.loads(OUT.read_text()))
    return receipt


if __name__ == "__main__":
    data, _ = lottery.sample()
    if sys.argv[1:] == ["--write"]:
        OUT.write_text(json.dumps(collect(data), indent=2) + "\n")
    else:
        print(verify(data)["addresses"])
