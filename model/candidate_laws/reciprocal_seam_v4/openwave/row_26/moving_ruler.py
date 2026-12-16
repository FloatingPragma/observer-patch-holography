"""Exact arithmetic on the printed raw position laws at sweep 44."""

from fractions import Fraction as F
import json
from pathlib import Path

OUT = Path(__file__).with_suffix(".json")
WIDE = OUT.with_name("wide_push.json")
WIRE = OUT.parent.parent / "rest_reference" / "step.json"
UNIT = 10**15
FIRST = 105
ANCHOR = 64
SHIFT = F(3, 10000)
LINK = F(9, 10**6)
CHECK = F(5, 10**6)


def ceiling_times():
    """Prompt additive round-trip times, in ten-thousandths of a write."""
    live = [49990 * i - 89 * min(i, 52) for i in range(200)]
    blank = [49990 * i - 89 * min(max(0, i - 53), 52) for i in range(200)]
    assert live[-1] == blank[-1]
    return live, blank


def evaluate(trial):
    p, q = (trial["end"][k] for k in ("live", "blank"))
    assert len(p) == len(q) == 200
    assert trial["near"] >= FIRST and trial["first_sweep_bounds"][1] >= FIRST
    d = sum(i * (x - y) for i, (x, y) in enumerate(zip(p, q, strict=True))) / 199
    assert d > 0 and abs(199 * d - trial["raw"][44]) < F(1, 10**11)
    mass = sum(p[1:FIRST])
    tent = sum(p[i] * min(i, FIRST - i) for i in range(1, FIRST))
    loss = sum(
        p[i] * min(LINK * i, LINK * (FIRST - i), CHECK + LINK * abs(i - ANCHOR))
        for i in range(1, FIRST)
    )
    live, blank = ceiling_times()
    alternative = (
        sum(x * r - y * s for x, y, r, s in zip(p, q, live, blank, strict=True))
        / live[-1]
    )
    return dict(
        common=d,
        station=d / mass,
        link=d / tent,
        step_shift=d - SHIFT * mass,
        tent_shift=d - LINK * tent,
        held_floor=d - loss,
        ceiling_shift=alternative,
    )


def report():
    db = json.loads(WIDE.read_text(), parse_float=F)
    wire = json.loads(WIRE.read_text())
    assert (
        wire["manifest_sha256"] == db["manifest"]
        and wire["archive_sha256"] == db["archive"]
    )
    rows = [evaluate(t) for t in db["trials"]]
    limits = {k: max(r[k] for r in rows) for k in ("station", "link")}
    live, blank = ceiling_times()
    return dict(
        release=db["release"],
        level=db["level"],
        manifest=db["manifest"],
        holders=[wire["holders"][i] for i in (0, ANCHOR, FIRST, 199)],
        unit=UNIT,
        ceiling=dict(
            units_per_write=10000, full=live[-1], live_64=live[64], blank_64=blank[64]
        ),
        infima={k: round(x * UNIT) for k, x in limits.items()},
        trials=[
            dict(
                phase=t["phase"],
                cells=t["cells"],
                **{k: round(x * UNIT) for k, x in r.items()},
            )
            for t, r in zip(db["trials"], rows, strict=True)
        ],
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
