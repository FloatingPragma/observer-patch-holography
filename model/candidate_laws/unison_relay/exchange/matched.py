"""Paired third-write field costs from the existing L0 exchange deliveries."""

import json

import numpy as np

from ...unison_loom import balance
from ...unison_reply import front, packet
from ..echo.clock import commitment
from . import acquire, steer

TOL = 1e-9
FIELDS = ("source_first", "midpoint", "kinetic", "potential", "field")


def check(x, y):
    error = float(np.max(abs(np.subtract(x, y))))
    if not np.isfinite(error) or error > TOL:
        raise ValueError(f"mismatched comparison, error {error}")
    return error


def prepare(arm, q, s):
    """Verify the hypotheses for central links and the signed probe release."""
    i, t, h = arm
    local = steer.read(i, t, h, q, s)
    mesh = front.field.layout(i)
    if tuple(mesh.pair[0]) != (1, 2) or mesh.port[3] != 1:
        raise ValueError("different source or probe port")
    expected = np.ones(20, int)
    expected[[1, 2, 4, 14]] += [-s, s, q, -q]
    np.testing.assert_array_equal(i["initial_loads"], expected)
    w = front._words(i)[:3]
    g = front._gains(mesh, w, t["lab"][:3])
    # steer.read checks full turns and g[0:2]. A nonzero source resets
    # both source hands. Zero is used only for the departure comparison.
    np.testing.assert_array_equal(np.flatnonzero(h[0]), [1, 2] if s else [])
    if local[0][1] == 0 and g[2, 3] != q:
        raise ValueError("wrong 4 to 3 exchange")
    return w, t, h[:3], g[2], local[0][1] == 0


def central(c, f):
    """Analytic block-scalar prediction from two source hypotheses and f.

    No fourth reading, detector or error enters this calculation.
    """

    def kick(x):
        angles = c.T @ x
        return (12 / 25) * c @ (np.sin(angles / 3) + np.sin(angles / 2))

    # Positive source. For the opposite arm all these quantities negate.
    j = np.zeros(len(c))
    j[0] = 1
    e = j - kick(j / 3)
    x = (j + e) / 3
    r = e - kick(x)
    plus, minus = f + r, f - r
    u, v = x + plus / 3, -x + minus / 3
    a, b = c.T @ u, c.T @ v
    real = np.column_stack(
        (3 * (np.cos(a / 3) - np.cos(b / 3)), 2 * (np.cos(a / 2) - np.cos(b / 2)))
    )
    mixed = float((plus @ kick(u) - minus @ kick(v)) / 12)
    return 2 * e, 2 * r, real, mixed


def compare(c, low, high):
    """Positive minus negative. Selection ends before looking at the costs."""
    w, t, h, f, _ = low
    v, u, k, g, _ = high
    if not (
        np.array_equal(w[1:], v[1:])
        and np.array_equal(t["lab"][:3], u["lab"][:3])
        and np.array_equal(h, k)
    ):
        return None
    np.testing.assert_array_equal(f, g)
    err = check(
        (u["lo"] - u["hi"])[:3],
        (t["lo"] - t["hi"])[:3],
    )
    dm = (u["lo"][2] + u["hi"][2] - (t["lo"][2] + t["hi"][2])) / 2
    dc = u["close"][2] - t["close"][2]
    predicted_m, predicted_c, predicted_real, mixed = central(c, f)
    errors = [check(dm, predicted_m), check(dc, predicted_c)]
    active = np.flatnonzero(f)
    kinetic = float(f @ dc / 6)
    result = dict(
        edges=active.tolist(),
        gains=f[active].tolist(),
        source_first=float(f @ dm / 6),
        midpoint=float(f @ (dm + dc) / 12),
        kinetic=kinetic,
        potential=None,
        field=None,
        contrast_error=err,
    )
    # The fourth rate is recorded before the fourth field step. No
    # agreement on the fourth appointments or comparisons is required.
    if min(len(u["rate"]), len(t["rate"])) >= 4:
        change = (u["rate"][3] - t["rate"][3])[:, [0, 2]]
        errors.append(check(change, predicted_real))
        result["potential"] = float(-6 / 25 * change.sum())
        result["field"] = kinetic + result["potential"]
        # Conditional staggered correction uses the analytic loop kick.
        result["staggered_model"] = result["field"] - mixed
    result["prediction_error"] = max(errors)
    return result


def summary(rows):
    return dict(
        matched=len(rows),
        by_q={str(q): sum(r["q"] == q for r in rows.values()) for q in (1, -1)},
        fourth=sum(r["field"] is not None for r in rows.values()),
        missing=[int(n) for n, r in rows.items() if r["field"] is None],
        nonzero={
            key: sum(r[key] is not None and abs(r[key]) > TOL for r in rows.values())
            for key in FIELDS
        },
        min_abs_field=min(
            (abs(r["field"]) for r in rows.values() if r["field"] is not None),
            default=None,
        ),
    )


def report():
    seals = json.loads(acquire.BOOK.read_bytes())["cases"]
    panels = [dict(trials=0, departures=0, rows={}) for _ in range(2)]
    for (key, panel, n, q, s), (name, arm) in zip(
        acquire.cases(), acquire.load(), strict=True
    ):
        if name != key or commitment(*arm) != seals[key]["seals"][4]["active_sha256"]:
            raise ValueError("bad receiver 4 commitment")
        if s == -1:
            triplet = {}
        triplet[s] = prepare(arm, q, s)
        if s != 1:
            continue
        data = panels[panel]
        data["trials"] += 1
        on_43 = all(v[-1] for v in triplet.values())
        data["departures"] += int(on_43)
        i = arm[0]
        c = balance.loops(i, balance.design(i)[0])
        if not np.all(abs(c).sum(axis=0) == 5):
            raise ValueError("different ring size")
        row = compare(c, triplet[-1], triplet[1])
        if row is not None:
            data["rows"][str(n)] = dict(q=q, on_43=on_43, **row)
    for data in panels:
        rows = data["rows"]
        data["all"] = summary(rows)
        data["on_43"] = summary({n: r for n, r in rows.items() if r["on_43"]})
    return dict(
        receipt=packet.digest(acquire.BOOK),
        tolerance=TOL,
        trial_0=panels[1]["rows"]["0"],
        resolution=panels[0],
        fresh=panels[1],
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
