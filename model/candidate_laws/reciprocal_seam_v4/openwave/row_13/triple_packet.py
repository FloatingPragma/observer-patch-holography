"""A sharp, persistent, separated comparison at the touching launch price."""

import json
from pathlib import Path

from flint import acb, arb, ctx

from . import work_order

OUT = Path(__file__).with_suffix(".json")
MATCH = (112, 266, 387)
CHEAP = (111, 266, 387)
CLOSE = (220, 221, 222)
SHIFT = (221, 222, 223)
TWIN = (110, 265, 385)
SLOPES = (5, -21, 9)
BOXES = (64, 58, 60)
WRITES = 10**6
SWEEPS = (1, 2, 97, 99, 47307, 47309)
SCALE = 10**11


def phase(x):
    return acb(0, x).exp()


def mode(rate, radius, center, slots):
    """One rank. Match both phases on every interior link. Omit only the two exits."""
    b, g = arb(rate) / 108, arb.pi() / 4
    d = b / 2
    h = (d * d + g * g).sqrt()
    u, t = acb(h.cos(), d * h.sin() / h), acb(0, g * h.sin() / h)
    a, f = phase(-g - d), phase(-g + d)
    # Matrix after factoring out the electric phase on the output.
    A, B, C, D = a * u, a * t, f * t, f * u.conjugate()
    v, right, left, ratios = [acb(1)], [acb(1)], [], []
    for i in range(-radius, radius):
        pick = acb(0, -1) * phase(7 * b * i) / right[-1]
        ratio = (pick - A) / B
        left.append(pick)
        ratios.append(ratio)
        right.append(D + C / ratio)
    left.append(acb(1))
    # Transform the required incident ratio back to the G/A clock cut.
    for k, ratio in enumerate(ratios):
        j = center - radius + k
        start = int(slots[j])
        before = right[k] if slots[j - 1] < start else 1
        after = left[k + 1] if slots[j + 1] < start else 1
        v.append(v[-1] * ratio * phase(start * b) * before / after)
    norm = sum(abs(z) ** 2 for z in v).sqrt()
    miss = abs(v[-1] * (acb(0, -1) * phase(7 * b * radius) - right[-1]))
    return [z / norm for z in v], (2 * (1 + abs(v[-1])) + miss) / norm


def up(x):
    return int((x * SCALE).upper().ceil().unique_fmpz()) + 1


def packet(rate, radius, home, slots):
    """Only the test computation uses modes. The observer starts one sharp stock."""
    launch = [acb(0)] * (2 * radius + 1)
    envelope = [arb(0)] * (2 * radius + 1)
    loss = arb(0)
    restored = [acb(0)] * len(SWEEPS)
    for offset in range(-29, 30):
        r = radius - abs(offset)
        v, defect = mode(rate, r, home + offset, slots)
        weight = v[r - offset].conjugate()
        loss += abs(weight) * defect
        for k, n in enumerate(SWEEPS):
            restored[k] += abs(weight) ** 2 * phase(-arb(7) * n * rate * offset / 108)
        for k, z in enumerate(v):
            i = radius + offset - r + k
            launch[i] += weight * z
            envelope[i] += abs(weight) * abs(z)
    launch[radius] -= 1
    init = sum(abs(z) ** 2 for z in launch).sqrt()
    tail = sum(z * z for i, z in enumerate(envelope) if abs(i - radius) > 20).sqrt()
    return dict(start=up(init), per_sweep=up(loss), beyond_20=up(tail)), restored


def check(rows):
    count = (WRITES + 6) // 7
    total = sum(r["start"] + count * r["per_sweep"] for r in rows)
    assert 10000 * total < 54 * SCALE
    assert 100000**2 * sum(r["beyond_20"] ** 2 for r in rows) < (445 * SCALE) ** 2
    assert (540 + 445) * 1006**2 < 1000**3


def returns(rows, restored):
    """Bracket the exact tagged return using only three one-rank amplitudes."""
    result = {}
    for n, (x, y, z) in zip(SWEEPS, zip(*restored, strict=True), strict=True):
        error = (
            sum(r["start"] + n * r["per_sweep"] for r in rows)
            * arb("1.006") ** 2
            / SCALE
        )
        amplitude = abs(x * y * z)
        assert amplitude > error
        result[str(7 * n)] = [
            -up(-((amplitude - error) ** 2)),
            min(SCALE, up((amplitude + error) ** 2)),
        ]
    return result


def read():
    holders, slots, manifest = work_order.chart()
    result = dict(manifest=manifest, writes=WRITES, units_per_one=SCALE)
    with ctx.workdps(180):
        for name, sites in zip(
            ("touching", "same", "lower", "shift", "twin"),
            (CLOSE, MATCH, CHEAP, SHIFT, TWIN),
            strict=True,
        ):
            rungs = sum((i - 221) * b for i, b in zip(sites, SLOPES, strict=True))
            entry = dict(
                sites=list(sites),
                holders=[holders[i] for i in sites],
                relative_rungs=rungs,
            )
            if sites not in (CLOSE, SHIFT):
                pairs = [
                    packet(rate, d, i, slots)
                    for rate, d, i in zip(SLOPES, BOXES, sites, strict=True)
                ]
                rows, restored = zip(*pairs, strict=True)
                check(rows)
                entry.update(
                    rank_bounds=list(rows), return_bounds=returns(rows, restored)
                )
            result[name] = entry
    return result


if __name__ == "__main__":
    OUT.write_text(json.dumps(read(), indent=2) + "\n")
