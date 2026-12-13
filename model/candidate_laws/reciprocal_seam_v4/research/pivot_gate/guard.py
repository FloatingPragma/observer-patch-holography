"""Only admit the outer switch when its two squared readings are unchanged."""

from collections import defaultdict
import json

import numpy as np

from .circuit import Q, transfer
from .detector import chart, cell, delivery, detect, operator_state_tables, validate

SETTINGS = {
    "unguarded": (False, (0, 0, 0, 0, 0)),
    "vacuum": (True, (0, 0, 0, 0, 0)),
    "by_charge": (True, (1, 1, 1, 0, -3)),
    "matched": (True, (1, 1, 1, 3, -3)),
}


def cost(w):
    return w.f * w.f + w.g * w.g


def pair(w, guard):
    """Two pivots. The price test is invariant under the outer switch."""
    dest = transfer(w)
    if guard and cost(w) != cost(dest):
        return w
    assert transfer(dest) == w
    return dest


def paths(g, setting, relative=False):
    guard, preloads = SETTINGS[setting]
    arrived = []
    blocked = []
    initial = []
    groups = defaultdict(lambda: np.zeros((5, 5)))
    for i, f in zip(cell.LABELS, preloads, strict=True):
        start = validate(g, i)._replace(f=f)
        tail, links = cell.reference(i)
        held = [z - f for z in links]
        assert held[0] + f == Q[i] and -held[-1] - f == Q[tail[-1]]
        assert all(held[j + 1] - held[j] == Q[k] for j, k in enumerate(tail[:-1]))
        initial.append(cost(start) + sum(x * x for x in held))
        dest = pair(start, guard)
        if dest.right == 0:
            assert dest == start and pair(dest, guard) == start
            continue
        arrived.append(i)
        for k in cell.LABELS:
            if (k <= 3) != (i <= 3):
                continue
            turn = dest._replace(right=k)
            end = pair(turn, guard)
            if end.left == 0:
                blocked.append((i, k))
                continue
            assert end.middle == start.middle and end.left == k
            draw = Q[i] - Q[k]
            assert (end.f, end.g) == (f - draw, -draw)
            if guard:
                assert cost(start) == cost(dest) == cost(end)
            groups[end.f - (f if relative else 0), end.g, draw][k - 1, i - 1] = 1
    return arrived, blocked, initial, groups


def replay(mounted=False):
    g, _ = chart(mounted)
    charts, trials = operator_state_tables()
    c = delivery.CHART
    charts = np.array(charts)
    raw = trials @ charts[:, None]
    arms = raw, charts.conj().transpose(0, 2, 1)[:, None] @ raw
    blades = np.asarray([np.asarray(b, complex) for _, b in cell.probe_blades()])
    original = delivery.parent()
    out = {}
    for name in SETTINGS:
        row = {}
        for relative in (False, True):
            arrived, blocked, initial, groups = paths(g, name, relative)
            mask = sum(groups.values())
            p = np.stack([detect(a * mask, groups, blades) for a in arms], axis=-1)
            mass = np.stack(
                [np.sum(abs(a * mask) ** 2, axis=(-2, -1)) / 5 for a in arms], axis=-1
            )
            assert p.min() > -1e-12 and np.max(p - mass[..., None, :]) < 1e-12
            row["relative" if relative else "absolute"] = dict(
                **delivery.strengths(p[c]), max_shift=float(np.max(abs(p - original)))
            )
            # No arrival pointer. The idle input at L also reaches the terminal blade.
            if len(arrived) < 5:
                idle = np.diag([int(i not in arrived) for i in cell.LABELS])
                groups[0, 0, 0] += idle
                q = np.stack(
                    [detect(a[c] * mask + idle, groups, blades) for a in arms], axis=-1
                )
                row["unmarked"] = delivery.strengths(q)
        out[name] = dict(
            f=list(SETTINGS[name][1]),
            initial_squared=initial,
            arrived=arrived,
            blocked_return=blocked,
            min_both=float(mass.min()),
            max_both=float(mass.max()),
            **row,
        )
    return dict(
        chart=c,
        table_sha256=delivery.TABLE_HASH,
        probabilities=original.size,
        settings=out,
    )


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mounted", action="store_true")
    print(json.dumps(replay(parser.parse_args().mounted), indent=2))
