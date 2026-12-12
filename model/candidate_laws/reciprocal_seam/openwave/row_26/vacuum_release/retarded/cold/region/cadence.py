"""Check whether fixed integer clocks can convert the late marked history into stress."""

import argparse
import json
import math as m
from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.region import (
    pair,
)
from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.source.history.after import (
    drive,
)


def bounds():
    cap = (m.sqrt(2 / 3) * m.asinh(1) + (2 / m.sqrt(3) - 1) * m.sqrt(6) / 9) / 108
    early = drive.bounds()
    assert cap < 0.00706 and early["tail"] < 0.214
    lo = (
        2
        * drive.H
        / 3
        * m.exp(-24 * cap)
        * (0.5 / m.tan(1 / 81) - (24 * cap) ** 3 * m.tan(1 / 81) / 12 - early["tail"])
    )
    hi = early["upper"]
    assert 4 * m.pi < 12.74 < lo < hi < 15.27 < 6 * m.pi
    ball = m.pi / pair.disks.C
    data = pair.fetch(pair.COLD / "source/history/after")["fine"]["windows"]
    recorded = {k: v["gain"] for k, v in data.items() if k.isdigit()}
    return dict(
        d0_upper=cap,
        gain_lower=lo,
        gain_upper=hi,
        period_in_comparisons=[lo / (2 * m.pi), hi / (2 * m.pi)],
        ball_target=ball,
        gains=recorded,
        against_field_ball={k: g / ball for k, g in recorded.items()},
        interval_for_four_per_pitch=[lo / ball, hi / ball],
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--verify", action="store_true")
    obj = bounds()
    if p.parse_args().verify:
        pair.disks.check(obj, pair.fetch(pair.HERE, "cadence"))
        print("Verified clock comparison and analytic gain brackets.")
    else:
        print(json.dumps(obj, indent=2, allow_nan=False))
