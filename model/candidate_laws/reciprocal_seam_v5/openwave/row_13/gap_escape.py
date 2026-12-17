"""A single extra parked sweep and the two neutral middle seats on the released ten."""

import json
from hashlib import sha256
from math import acos, cos, pi

import numpy as np

from . import rank_meeting as m

o = m.o
STOPS = (0, 3, 4, 8, 16, 32)


def limits():
    angle = acos(0.501) - pi / 4
    return {
        "paired": cos(angle / 2) ** 2,
        "coherent_lines": cos((angle - 0.0064) / 2) ** 2,
        "if_one_certain": cos(angle) ** 2,
        "same_arm_two_dates": (1 + 0.501) / 2,
    }


def masks(g):
    w, _, _, cuts = g.data
    centre = (w[:, 4] == 4) & (w[:, 5] == 4)
    neutral = centre & (cuts[:, 3] == 0)
    assert centre.sum() == 28 and neutral.sum() == 16
    return np.repeat(centre, 5), np.repeat(neutral, 5)


def probabilities(x, flags):
    return np.stack([(abs(x[ok]) ** 2).sum(axis=0) for ok in flags])


def report():
    ref = json.loads((o.c.profile.HERE / "profile.json").read_bytes())
    assert ref["manifest"] == o.c.guide.stream.PIN
    assert sha256(o.c.profile.ARCHIVE.read_bytes()).hexdigest() == ref["guide_sha256"]
    phases = [ref[a]["duration_and_phase"][1] / ref["unit"] for a in "NP"]
    assert abs(phases[0] - phases[1]) < 0.01279
    g = o.c.profile.source.guide(False)
    layers = o.schedule()
    full = [g.layer(row) for row in layers]
    flags = masks(g)
    n = m.starts(g, ref, "N", 4)[:, 0]
    p, split = m.starts(g, ref, "P", 5).T
    x = np.column_stack([n, p, split])
    held = x
    closed = x
    for row in layers:
        held = g.layer(tuple(i for i in row if i != 8)) @ held
        closed = g.layer(tuple(i for i in row if i not in (3, 5))) @ closed
    assert (
        np.linalg.norm(held[:, :2] - x[:, :2] * np.exp(-1j * np.array(phases))) < 2e-9
    )
    readings = {
        "manifest": ref["manifest"],
        "guide_sha256": ref["guide_sha256"],
        "homes": o.c.guide.PATH,
        "layers": layers,
        "unit": o.UNIT,
        "columns": ["N", "P", "split_P", "N_extra", "P_extra", "split_P_extra"],
        "rows": ["both_upper", "both_upper_neutral_sides"],
        "split_P_flanks_held_4": o.c.profile.record(probabilities(closed, flags)[:, 2]),
        "stops": {},
    }
    x = np.column_stack([x, held])
    for stop in range(max(STOPS) + 1):
        if stop in STOPS:
            readings["stops"][str(stop)] = o.c.profile.record(probabilities(x, flags))
        if stop == 3:
            odd = ((x.conj() * (x - g.gates[3][0] @ x)).sum(0) / 2).real
            field = g.y @ abs(x) ** 2
            price = (x.conj() * (g.generator(layers[3]) @ x)).sum(0).real
            assert max(abs(price - field - pi / 2 * odd)) < 1e-12
            readings["D_odd_field_total"] = o.c.profile.record([odd, field, price])
        if stop < max(STOPS):
            x = full[stop % 4] @ x
    return readings


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
