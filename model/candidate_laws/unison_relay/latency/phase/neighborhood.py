"""Price a switch from agreed words and test what earlier local records miss."""

import json
import numpy as np
from ....chime import memory
from ....unison_loom import balance
from ....unison_reply import front, packet
from ...local_reply import journal
from . import fresh, remote, runs, transfer

RINGS = (0, 7, 10)


def compare_records(before, after, add):
    """Compare payloads directly, including previous commitments, then check roots."""
    i, t, h = before
    j, u, g = after
    for key in ("neighbors", "partners", "faces", "ballots", "initial_loads"):
        if i[key] != j[key]:
            raise ValueError("opening")
    if min(len(h), len(g)) < 4 or i["stop_flags"][:4] != j["stop_flags"][:4]:
        raise ValueError("early stop")
    w, v = front._words(i), front._words(j)
    cols = memory.chart(i)[2]
    x = list(journal.roots(i, t, h, 4))
    y = list(journal.roots(j, u, g, 4))
    if x[:3] != y[:3]:
        raise ValueError("changed earlier")
    np.testing.assert_array_equal(t["lab"][:3], u["lab"][:3])
    for k in ("hi", "lo"):
        delta = np.zeros((3, 30))
        if k == "lo":
            delta[2, 7] = add * np.sqrt(6)
        np.testing.assert_allclose(u[k][:3] - t[k][:3], delta, rtol=0, atol=1e-14)
    for a in [3, *i["neighbors"][3]]:
        np.testing.assert_array_equal(w[:3, a], v[:3, a])
        np.testing.assert_array_equal(h[:3, a], g[:3, a])
        for k in ("close", "lo", "hi", "rate"):
            ids = i["faces"][a] if k == "rate" else cols[a]
            np.testing.assert_array_equal(t[k][:3, ids], u[k][:3, ids])
        if x[3][a] != y[3][a]:
            raise ValueError("changed commitment")

    # The incoming third roots also agree on write four at 3.
    for a, b in [(w, v), (h, g), (t["lab"], u["lab"])]:
        np.testing.assert_array_equal(a[3, 3], b[3, 3])
    for k in ("lo", "hi"):
        np.testing.assert_array_equal(t[k][3, cols[3]], u[k][3, cols[3]])
    rate = u["rate"][3] - t["rate"][3]
    np.testing.assert_array_equal(rate[[0, 10]], 0)
    r = rate[7]
    force = (-4 * r[1] + 6 * r[3]) / 25
    edges = [2, 27, 3]
    actual = u["close"][3, edges] - t["close"][3, edges]
    np.testing.assert_allclose(actual, [force, force, 0], rtol=0, atol=1e-12)
    return dict(
        root_at_three=x[3][3].hex(),
        changed_roots=[a for a in range(20) if x[3][a] != y[3][a]],
        changed_at_four=x[4][3] != y[4][3],
        ring=r.tolist(),
        force=float(force),
        electric=actual.tolist(),
    )


def collect(i, lab, words):
    """Choose one endpoint per seam by distance, before reading a word."""
    depth = journal.distances(i["neighbors"], 3)
    mesh = front.field.layout(i)
    orientation = balance.loops(i, balance.design(i)[0]).astype(int)[:, RINGS]
    far = []
    curl = np.zeros(3, int)
    for e in np.flatnonzero(orientation.any(axis=1)):
        low, high = map(int, mesh.pair[e])
        a, b = sorted((low, high), key=depth.get)
        if depth[a] > 2:
            raise ValueError("outside support")
        if depth[a] == 2:
            far.append([low, high])
        code = int(words[a, list(lab[a]).index(b)])
        gain = (1 if a == low else -1) * (code // 3 % 3 - code // 27)
        curl += gain * orientation[e]
    if sorted(far) != [[0, 1], [7, 17], [9, 18]]:
        raise ValueError("ring coverage")
    return curl.tolist()


def price(pair, table):
    """At fixed calibration use only ring currents from the phase zero delivery."""
    i, t, _ = pair[0]
    curl = collect(i, t["lab"][2], front._words(i)[2])
    (row,) = [r for r in table if r["curl"] == curl]
    # Audit against the full dynamical calculation and the next meters.
    full = transfer.switch(*pair)
    lo, hi = row["field"]
    if not lo - 1e-12 <= full["total"] <= hi + 1e-12:
        raise ValueError("field interval")
    return dict(
        curl=curl,
        interval=row["field"],
        cost=full["total"],
        kinetic=full["kinetic"],
        potential_meter=full["loop_estimate"],
    )


def report():
    table_file = runs.HERE / "bound.json"
    table = json.loads(table_file.read_bytes())["result"]["rows"]
    original = [arm for k, arm in fresh.load() if k in ("11-0", "11-2")]
    base = price(original, table)
    settings = {}
    controls = dict(remote.load())
    for name, add in [("small", 0.1), ("large", 1.0)]:
        arms = [controls[f"{name}-{j}"] for j in (0, 2)]
        checks = [
            compare_records(x, y, add) for x, y in zip(original, arms, strict=True)
        ]
        follow = price(arms, table)
        change = np.subtract(checks[1]["ring"], checks[0]["ring"])
        shift = -6 / 25 * (change[0] + change[2])
        np.testing.assert_allclose(
            [
                follow["cost"] - base["cost"],
                follow["potential_meter"] - base["potential_meter"],
            ],
            shift,
            rtol=0,
            atol=1e-11,
        )
        settings[name] = dict(
            arms=checks,
            writes=[len(a[2]) for a in arms],
            reading=follow,
            ring_contrast=float(shift),
        )
    return dict(
        reference=packet.digest(fresh.BOOK),
        receipt=packet.digest(remote.BOOK),
        table=packet.digest(table_file),
        original=base,
        settings=settings,
        independent_meter_sd=float(6 / 25 * np.sqrt(8 / remote.law.field.S)),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
