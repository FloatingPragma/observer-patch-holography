"""Compare delivered paired release signs to an unread meeting test.

The direct arm predicts actual Thread readings. The swapped arm enters
only as a component of an alternative detector law. No new sign is drawn.
"""

import json
from math import fsum, log

import numpy as np

from ..chime import ports
from ..unison_loom import connection, reader as field
from ..unison_shuttle.current.read import layers
from ..unison_shuttle.cycles.paths import arrangements
from ..unison_spindle.law import STEP
from ..unison_weave.law import TEST
from . import run

KEY = "L3-1503001"
PAD = 1e-7
LIMIT = log(200)


def meetings(info, tape, native, *, include_arms=False):
    mesh, left, right, a, b, out = arrangements(info, tape["lab"])
    alternate = connection.Mesh(info) if native else None
    tag = np.arange(mesh.n)
    h = np.tile(field.RESET[None, :, None], (mesh.n, 1, 2))
    initial = np.asarray(info["initial_loads"], int)
    for t in range(22):
        z = np.sqrt(field.S) * (tape["lo"][t] - tape["hi"][t]) / 2
        turn = field.pulses(ports.H[mesh.port], z)
        if native:
            c = np.expm1(1j * z)[:, None, None]
            turn = np.eye(5) + c * ports.P[mesh.port] + c.conj() * ports.Q[mesh.port]
        if t == 0:
            link = turn.copy()
            electric = np.zeros_like(link)
        h = STEP @ h
        gain = out[t] - a[t]
        pending = {}
        changed = np.zeros(mesh.n, bool)
        end = np.zeros(mesh.n, int)
        for e in layers(mesh, left[t], right[t]):
            i, j = mesh.pair[e].T
            h[i] = turn[e] @ h[i]
            h[j] = field.adjoint(turn[e]) @ h[j]
            # A strict meeting is even, so the interaction retains the
            # direct tags. Only the hypothetical second column exchanges.
            for k in e[abs(a[t, e] - b[t, e]) == 2]:
                u, v = mesh.pair[k]
                ltag, rtag = tag[u], tag[v]
                assert initial[ltag] == a[t, k] and initial[rtag] == b[t, k]
                assert np.allclose(h[[u, v], :, 0], h[[u, v], :, 1], rtol=0, atol=1e-11)
                x, y = h[u, :, 0], h[v, :, 0]
                h[u, :, 1], h[v, :, 1] = link[k].conj().T @ y, link[k] @ x
                overlap = float(abs(np.vdot(y, h[v, :, 1])) ** 2)
                incident = None
                if include_arms:
                    incident = (x.copy(), h[u, :, 1].copy(), int(mesh.port[k]))
                pending[int(k)] = (ltag, rtag, overlap, incident)
            end[i], end[j] = out[t, e], b[t, e] - gain[e]
            changed[i] |= gain[e] != 0
            changed[j] |= gain[e] != 0
            moved = e[((a[t, e] + b[t, e]) % 2 == 1) & (gain[e] != 0)]
            u, v = mesh.pair[moved].T
            tag[u], tag[v] = tag[v], tag[u]
            h[u], h[v] = field.adjoint(link[moved]) @ h[v], link[moved] @ h[u]
        ask = changed & (end == 1)
        address = np.argsort(tag)
        for k, (a0, b0, f, incident) in sorted(pending.items()):
            j = address[[a0, b0]]
            assert ask[j].all()
            p = abs(np.einsum("ni,nik->nk", TEST[j % 2].conj(), h[j])) ** 2
            row = dict(
                t=t + 1,
                edge=k,
                meeting=mesh.pair[k].tolist(),
                slot=[int(left[t, k]) + 1, int(right[t, k]) + 1],
                origin=[int(a0), int(b0)],
                release=j.tolist(),
                overlap=f,
                direct=p[:, 0].tolist(),
                swap=p[:, 1].tolist(),
            )
            if include_arms:
                row.update(incident=incident, arms=h[j].copy())
            yield row
        h[ask] = field.RESET[:, None]
        if native:
            link, electric = alternate.step(link, electric, gain)
        else:
            _, grad = field.loops_and_gradient(mesh, link)
            electric += gain[:, None, None] * field.Y - field.H * grad
            link = link @ field.drift(electric)


def comparison(rows):
    ans = np.array([r["sign"] for r in rows]) == 1
    d = np.array([r["direct"] for r in rows])
    s = np.array([r["swap"] for r in rows])
    if not np.all((np.minimum(d, s) > PAD) & (np.maximum(d, s) < 1 - PAD)):
        raise ArithmeticError("unresolved marginal")

    def joint(p, sign, shift=0):
        return np.prod(np.where(sign, p, 1 - p) + shift, axis=-1)

    def bound(e):
        numerator = joint(d, ans, e)
        alternative = (joint(d, ans, -e) + joint(s, ans, -e)) / 2
        return fsum(map(log, numerator / alternative))

    # Sum over the four possible paired readings, without generating any.
    outcomes = np.array([[False, False], [False, True], [True, False], [True, True]])
    p = joint(d[:, None, :], outcomes)
    q = (p + joint(s[:, None, :], outcomes)) / 2
    expected = fsum((p * np.log(p / q)).ravel())
    low, high = bound(-PAD), bound(PAD)
    return dict(
        actual=bound(0),
        low=low,
        high=high,
        expected=expected,
        threshold=LIMIT,
        padding=PAD,
        direct_exceeds=low > LIMIT,
    )


def report():
    folder = run.HERE / "phase"
    phase = run.HERE / "phase.json"
    case = json.loads(phase.read_bytes())["cases"][KEY]

    def read(home):
        info, tape, signs, seals = run.receive(KEY, home, folder)
        assert (
            case["checked"]
            and case["active"] == seals[0]["active_sha256"] == seals[1]["active_sha256"]
        )
        return list(meetings(info, tape, home == 1279)), signs

    rows, h = read(0)
    other, copy = read(1279)
    np.testing.assert_array_equal(h, copy)
    assert len(rows) == len(other) == 157
    registry = {(r["t"], r["j"]): r for r in case["releases"]}
    assert len(registry) == len(case["releases"]) == 314
    error = 0.0
    for row, check in zip(rows, other, strict=True):
        for key in ("t", "edge", "meeting", "slot", "origin", "release"):
            assert row[key] == check[key]
        for key in ("overlap", "direct", "swap"):
            error = max(error, float(np.max(abs(np.array(row[key]) - check[key]))))
        t = row["t"]
        row["sign"] = []
        for o, j, p in zip(row["origin"], row["release"], row["direct"], strict=True):
            r = registry.pop((t, j))
            assert r["origin"] == o and r["sign"] == h[t - 1, j] and abs(r["sign"]) == 1
            row["sign"].append(int(h[t - 1, j]))
            error = max(error, abs(r["p"] - p))
    if registry or error > PAD:
        raise ValueError("failed matching")
    overlaps = [r["overlap"] for r in rows]
    minus = [(1 - x) / 2 for x in overlaps]
    return dict(
        plan=run.booking.digest(run.HERE / "COLLISION_PLAN.md"),
        phase=run.booking.digest(phase),
        active=case["active"],
        pairs=len(rows),
        relocated=sum(
            i != j
            for r in rows
            for i, j in zip(r["meeting"], r["release"], strict=True)
        ),
        max_error=error,
        log_ratio=comparison(rows),
        predicted_only=dict(
            mean_overlap=fsum(overlaps) / len(rows),
            minus_range=[min(minus), max(minus)],
        ),
        contacts=rows,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
