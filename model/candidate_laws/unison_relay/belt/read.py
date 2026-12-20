"""Independent scale, sender's signal and release currents. All inputs are delivered records."""

from math import sqrt
import json
import numpy as np
from scipy.stats import norm
from ...unison_reply import packet, front
from ..radar import read as radar
from . import runs

T = runs.END
W = runs.W
M = int(W @ W)
SD = sqrt(3 / (M * T))


def scale(t):
    return float(np.mean(t["close"][:T] @ W) / M)


def sender(t):
    return radar.local(t)


def validate(i, t, h, g, s, q, mode, flip):
    d, _ = radar.calibration()
    np.testing.assert_array_equal(d[list(runs.SIDE)].sum(0), W)
    np.testing.assert_array_equal(front.field.layout(i).pair, runs.PAIRS)
    w = front._words(i)
    f = front._gains(front.field.layout(i), w, t["lab"])
    if len(h) <= T or h[g - 1, 11] == 0:
        raise ValueError("missing reply")
    reply = radar.template(11, g, s, mode)[1] if not flip else (9 if q > 0 else 10)
    wanted = np.zeros_like(f[:T])
    wanted[0] = q * W
    if flip:
        wanted[0, 25] *= -1
    wanted[0, 0] = s
    wanted[g - 1, reply] = -d[11, reply]
    np.testing.assert_array_equal(f[:T], wanted)
    changes = w[:, :, -1] // 3 % 3 - np.array(i["initial_loads"])
    np.testing.assert_array_equal(np.cumsum(f @ W), changes[:, list(runs.SIDE)].sum(1))
    np.testing.assert_array_equal(changes[-1] + np.array(i["initial_loads"]), 1)
    return f, reply


def free(t, h, f):
    change = (f[T:] @ W).astype(int)
    j = np.flatnonzero(change)
    assert change.sum() == -1 and len(j)
    stock = np.cumsum(change)
    assert np.all((stock >= -2) & (stock <= 0))
    # Count nonzero individual edge transfers, even if they cancel within one write.
    hits = np.count_nonzero(f[T:, runs.CUT], axis=1)
    return dict(
        duration=len(h) - T,
        current=change.tolist(),
        crossings=int(hits.sum()),
        first=int(np.flatnonzero(hits)[0]) + 1,
        first_net=int(j[0]) + 1,
        first_change=int(change[0]),
        last=float(t["close"][-1] @ W / M),
    )


def report():
    book = json.loads(runs.BOOK.read_bytes())["cases"]
    counts = []
    controls = {}
    trials = {}
    active = []
    shifts = []
    for case, (key, (i, t, h)) in zip(runs.cases(), runs.load(), strict=True):
        name, n, q, s, g, mode, flip, j, step = case
        if name != key:
            raise ValueError("inventory")
        counts.append(len(h))
        if n > 0:
            # The sender gets the declared gate and the pulse recorded in its first word.
            x = sender(t)
            code = int(front._words(i)[0, 1, 0])
            pulse = code // 3 % 3 - code // 27
            if t["lab"][0, 1, 0] != 2 or pulse != s:
                raise ValueError("pulse")
            score = radar.gains(x, 11, g, pulse)
            m = scale(t)
        f, exit_edge = validate(i, t, h, g, s, q, mode, flip)
        if n < 0 or flip:
            continue
        if n == 0:
            controls[q, s, g, mode] = (t, exit_edge)
            continue
        if n not in trials:
            trials[n] = {}
        trials[n][q] = dict(
            m=m,
            decision=int(m > 0.5) - int(m < -0.5),
            kinetic=(m * m - SD**2) / 2,
            score=score,
            free=free(t, h, f),
        )
        active.append((n, q, t, h, f))
    # The A-B difference receives the same noise in every family.
    for q in runs.POL:
        for g in (5, 6, 33):
            for s in (-1, 1):
                a = controls[q, s, g, "A"][0]
                b = controls[q, s, g, "B"][0]
                both, e = controls[q, s, g, "both"]
                np.testing.assert_allclose(
                    sender(both), sender(a if e == 9 else b), atol=1e-8, rtol=0
                )
                delta = a["close"][:T, 0] - b["close"][:T, 0]
                onset = int(np.flatnonzero(abs(delta) > 1e-8)[0]) + 1
                if onset != g + 3:
                    raise ValueError("return")
                shifts.append(
                    dict(
                        q=q,
                        g=g,
                        s=s,
                        exit=e,
                        first=onset,
                        shift=float(delta[onset - 1]),
                        prior=float(np.max(abs(delta[: onset - 1]))),
                    )
                )
    by_q = []
    for q in runs.POL:
        r = [row[q] for row in trials.values()]
        m = np.array([x["m"] for x in r])
        end = np.array([x["free"]["last"] for x in r])
        by_q.append(
            dict(
                q=q,
                mean=float(m.mean()),
                kinetic=float(np.mean([x["kinetic"] for x in r])),
                correct=sum(x["decision"] == q for x in r),
                covered=int(np.sum(abs(m - q) <= norm.ppf(0.975) * SD)),
                terminal_average=float(end.mean()),
                terminal_pred=q - 1 / M,
                terminal_minus_held=float(np.mean(end - m)),
                first_change=sum(x["free"]["first_change"] for x in r),
                first_crossings=sum(x["free"]["first"] == 1 for x in r),
                crossings=sum(x["free"]["crossings"] for x in r),
                elapsed=sum(x["free"]["duration"] for x in r),
            )
        )
    # Triple comparisons are not independent. Use one score per family.
    scores = np.array([x[0]["score"] for x in trials.values()])
    release = []
    for k in range(0, len(active), 3):
        (n, _, m, _, fm), (_, _, a, _, fa), (_, _, p, _, fp) = active[k : k + 3]
        err = max(float(abs(sender(t) - sender(a)).max()) for t in (m, p))
        if err > 1e-8:
            raise ValueError("changed sender")
        # On cut, inspect first-gate return response on actual contacts below.
        driven = (p["close"][:T] + m["close"][:T]) / 2 - a["close"][:T]
        if np.max(abs(driven)) > 1e-8:
            raise ValueError("even effect")
        delta = np.array([len(f) - len(fa) for f in (fm, fp)])
        release.append(
            dict(
                n=n,
                sender_error=err,
                first_changed=[bool(np.any(f[T] != fa[T])) for f in (fm, fp)],
                changed_duration=delta.tolist(),
            )
        )
    # Positive control that the signal overlaps all the measured source channels.
    a = controls[0, 1, 5, "A"][0]
    b = controls[0, 1, 5, "B"][0]
    crossing = (a["close"][:T] - b["close"][:T])[:, runs.CUT]
    peaks = np.max(abs(crossing), axis=0)
    r0 = controls[0, 1, 5, "A"][0]
    r1 = controls[0, -1, 5, "A"][0]
    primary = (r0["close"][:T] - r1["close"][:T])[:, runs.CUT] / 2
    return dict(
        receipt=packet.digest(runs.BOOK),
        arms=len(counts),
        writes=sum(counts),
        seals=20 * len(counts),
        distinct=len({v["seals"][1]["active_sha256"] for v in book.values()}),
        support=dict(
            return_peak=peaks.tolist(),
            outbound_peak=np.max(abs(primary), axis=0).tolist(),
            prior_peak=max(r["prior"] for r in shifts),
        ),
        sd=SD,
        by_q=by_q,
        returned=shifts,
        log_gain=scores.sum(0).tolist(),
        preferred=(scores > 0).sum(0).tolist(),
        release=release,
        rows=[list(z.values()) for z in trials.values()],
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
