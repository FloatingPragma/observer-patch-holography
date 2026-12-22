"""Predict the current or the landing from earlier visits with interference hidden."""

from collections import Counter
import json
from pathlib import Path
import sys
import numpy as np
from ...unison_tally.meters import require
from ..ledger import rows_at, audit
from ...unison_counterflow.node import obs, Band
from ...unison_counterflow.predict import depart
from ...unison_return_field.replay import delivered
from .law import settings, LAW, PANELS
from .balance import reunion
from .routes import candidates, inspect
from hashlib import sha256

U = 1000000


def forecast(E, p, x, q, g, turn, reverse):
    direction = int(np.sign(turn * p)) * (-1 if reverse else 1)
    if direction == 0:
        return
    momentum = obs(abs(p))
    total = obs(E)
    if momentum.l < 1e-5 or momentum.h >= total.l:
        return
    d = obs(1 - x if direction == 1 else x)
    force = direction * q * obs(g)
    W = d * (force - d / 2)
    square = momentum * momentum + W * (2 * total + W)
    if square.l > 0 and (total + W).l > 0:
        t = d * (2 * total + W) / (momentum + square.root())
        if t.h < 1:
            return direction, None
        if t.l <= 1:
            return
    z = depart(total, momentum, 0, Band(1), force)
    if z is None or z[0].h >= d.l or z[0].l < 1e-5:
        return
    return 0, direction * q * z[0]


def match(a, h, current):
    if a is None:
        return False
    if a[0] != h:
        return False
    return h != 0 or (a[1] - obs(current)).admits(0)


def challenge(data, near, arm):
    r, n = data.shape[:2]
    edges = data[:, :, 6:84].reshape(r, n, 3, 26)
    ctrl = data[:, :, 84:90].reshape(r, n, 3, 2)
    clock = data[:, :, 90:102].reshape(r, n, 3, 4)
    meter = data[:, :, 102:-2].reshape(r, n, 3, 12)
    total = edges[:, :, :, 10].sum(axis=2)
    # One occupant on the last record. Only public settings, no subsequent
    # service, transfer, collision timing, powers or actuator result.
    usable = (
        (edges[:-1, :, :, 10] == U)
        & (total[:-1, :, None] == U)
        & (near > np.arange(n)[:, None])
        & (edges[:-1, :, :, 8] > 10)
        & (edges[:-1, :, :, 8] < U - 10)
        & (ctrl[1:, :, :, 0] == 0)
    )
    c = Counter()
    states = list(candidates(near, data, arm))
    examples = []
    for t, i, k in np.argwhere(usable):
        if t < 1:
            continue
        j = near[i, k]
        l = list(near[j]).index(i)
        if total[t, j] != U:
            continue
        # The mobile charge totals omit stored units.
        q = int(np.sign(data[t, i, 2]))
        require(q != 0 and q == np.sign(data[t, j, 2]), "polarity")
        p = edges[t, i, k]
        qs = states[t][i, j]
        faces = {int(np.sign(z[0])) for z in qs}
        if len(faces) > 1:
            c["unresolved"] += 1
            continue
        if faces == {0}:
            c["null"] += 1
            continue
        u = next(iter(faces))
        c["dark" if u < 0 else "bright"] += 1
        g, b = edges[t + 1, i, k, [14, 25]] / U
        require(abs(b) == 1, "free pilot")
        inputs = (p[11] / U, p[16] / U, p[8] / U, q, g, b)
        active = forecast(*inputs, True)
        blind = forecast(*inputs, False)
        if not active or not blind:
            continue
        if active[0] == blind[0] != 0:
            continue
        if active[0] == blind[0] == 0 and (active[1] - blind[1]).admits(0):
            continue
        # No probe tap was opened before both forecasts.
        old = clock[t, i, k]
        require(np.array_equal(old, clock[t, j, l]), "taps")
        require(inspect(qs, p, old), f"tap {i} {j} {t} {qs} {old} {p}")
        measured = old[:2] @ old[2:] / U**2
        right, left = data[t + 1, j, 3 + l], data[t + 1, i, 3 + k]
        h = 2 if right and left else int(right > 0) - int(left > 0)
        cur = -edges[t + 1, j, l, 3] / U
        if u > 0:
            c["ordinary"] += 1
            c["ordinary_match"] += int(match(blind, h, cur))
            continue
        c["issued"] += 1
        a = match(active, h, cur)
        d = match(blind, h, cur)
        require(not (a and d), "tie of forecasts")
        if a:
            c["active"] += 1
        elif d:
            c["disabled"] += 1
        else:
            c["neither"] += 1
        if active[0] and blind[0]:
            c["opposite"] += 1
        if q < 0:
            c["negative"] += 1
        if meter[t, i, k, 4] or meter[t, j, l, 4]:
            c["fresh"] += 1
        minus = qs == {(-1, 0, 0, 0)}
        if minus:
            c["minus"] += 1
        if len(qs) == 1:
            c["unique_lift"] += 1
        if len(examples) < 4 or (not a and not d) or minus:
            pred = lambda z: z[0] if z[0] else z[1].values()
            examples.append(
                dict(
                    i=int(i),
                    j=int(j),
                    mark=[int(data[t, x, 0]) for x in (i, j)],
                    q=q,
                    fringe=measured,
                    states=sorted(qs),
                    inputs=inputs,
                    active=pred(active),
                    disabled=pred(blind),
                    hit=h,
                    current=cur,
                )
            )
    return dict(
        counts=dict(c), examples=examples, reunion=reunion(data, near, states, arm)
    )


def read(info, tape, name, arm):
    near = np.array(info["neighbors"])
    data = np.stack(
        [rows_at(tape["lab"][:, i], "release") for i in range(len(near))], axis=1
    )
    predictions = challenge(data, near, arm)
    flow = audit(info, tape, "release", name)
    return dict(flow=flow, **predictions), {}


def report(root, panel):
    result = {}
    for hand in ("spindle", "loom"):
        raw = (root / panel / hand / "manifest.json").read_bytes()
        print(panel, hand, sha256(raw).hexdigest(), flush=True)
    for name, key, spec, a, b in delivered(root / panel, LAW, settings(panel), read):
        print(name, key, a["counts"], a["reunion"]["counts"], flush=True)
        result[name + key] = a
    (root / (panel + ".json")).write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    for panel in sys.argv[2:] or PANELS:
        report(Path(sys.argv[1]), panel)
