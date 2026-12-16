"""Earliest heralded tag returns, on the same clocks as the wide pulse."""

import json
from pathlib import Path
from itertools import combinations

import numpy as np

from . import wide_push as w


OUT = Path(__file__).with_suffix(".json")


def age(j, k, ranks, period):
    """Schedule the next actual gate on each leg, without assuming a length law."""
    clock = ranks[j]
    visits = []
    for edge in (*range(j, k), *range(k - 1, j - 1, -1)):
        clock += (ranks[edge] - clock) % period
        visits.append(clock + 1 - ranks[j])
        clock += 1
    return visits[k - j - 1], visits[-1]


def stock(phase, direction=1):
    """The source-blank sector guarantees a positive chance to launch at every edge."""
    layers, prefix = w.calendar()
    v, _ = w.prepare(w.DISTANCES[0], phase)
    for key in prefix[::-1]:
        v = w.gate(len(v), tuple(key))[0].conj() @ v
    out = []
    # The extra sweep lets observers interrogate the terminal guide too.
    for t in range(w.STOP + 1):
        ready = np.zeros(len(v) - 1)
        if t == w.STOP:
            old = json.loads(w.OUT.read_text())
            for trial in old["trials"]:
                if trial["phase"] == phase:
                    np.testing.assert_allclose(
                        trial["end"]["blank"], abs(v) ** 2, rtol=0, atol=1e-13
                    )
        for g in layers:
            ready[g] = 1 - abs(v[np.array(g) + int(direction < 0)]) ** 2
            v = w.gate(len(v), tuple(g))[0] @ v
        out.append(ready)
    return np.asarray(out)


def arrival_bounds(phase, c):
    q = stock(phase)
    size = q.shape[1]
    period = len(w.calendar()[0])
    # All-trial return, including unsuccessful insertions. One link.
    lower = c * q / 8
    lower[:, -1] *= 2
    tick, slot = np.unravel_index(np.argmin(lower), lower.shape)
    reverse = c * stock(phase, -1) / 8
    reverse[:, 0] *= 2
    return dict(
        phase=phase,
        minimum_reverse=float(reverse.min()),
        period=period,
        number=q.size,
        smallest_blank_one=float(q.min()),
        minimum_joint_bound=float(lower.min()),
        sweep=int(tick),
        slot=int(slot),
        holder=w.step.SITES[slot],
        first_min=float(lower[0].min()),
        after_44_min=float(lower[-1].min()),
        anchor_min=float(lower[:, :64].min()),
        links=size,
    )


def span_check(ranks, period):
    """Use only adjacent readings to set lengths and offsets. Withhold every longer link."""
    n = len(ranks) + 1
    waits = np.array(
        [1] + [(ranks[i] - ranks[i - 1]) % period for i in range(1, n - 1)] + [1]
    )
    back = {j: ranks[n - 2 - j] for j in range(n - 1)}
    plus = waits[:-1]
    minus = period - waits[1:]
    length2 = np.r_[0, np.cumsum(plus + minus)]
    offset2 = np.r_[0, np.cumsum(minus - plus)]
    assert min(np.diff(length2)) > 0
    # Timestamps of the departure and return contacts themselves.
    post_failure = []
    examples = []
    for i, j in combinations(range(n), 2):
        a, b = age(i, j, ranks, period)
        x, y = age(n - 1 - j, n - 1 - i, back, period)
        assert b == y == 1 + period * (j - i)
        flight = waits[i] + a - 1
        home = b - a - waits[j]
        assert (
            flight == y - x - (period - waits[i]) and home == period - waits[j] + x - 1
        )
        S = offset2[j] - offset2[i]
        D = length2[j] - length2[i]
        assert 2 * flight + S == 2 * home - S == D
        if j == i + 2:
            post_failure.append(b - 1 - 2 * (a - 1) - period)
        if (i, j) in (
            (0, 1),
            (1, 2),
            (0, 2),
            (0, 64),
            (0, n - 1),
            (64, 104),
            (104, 105),
            (71, 75),
        ):
            examples.append(
                dict(
                    slots=[i, j],
                    f=int(flight),
                    r=int(home),
                    out_wait=int(waits[i]),
                    far_wait=int(waits[j]),
                    offset=float(S / 2),
                    length=float(D / 2),
                )
            )
    db = json.loads(w.OUT.read_text())
    shifts = []
    for z in db["trials"]:
        diff = np.subtract(z["end"]["live"], z["end"]["blank"])
        shifts.append(float(length2 @ diff / length2[-1]))
    return dict(
        wait_right=waits.tolist(),
        length_twice=length2.tolist(),
        offset_twice=offset2.tolist(),
        contact_residuals={
            str(k): post_failure.count(k) for k in sorted(set(post_failure))
        },
        trials=examples,
        band=float((length2[81] - length2[64]) / length2[-1]),
        unit_span_64=float(length2[64] / length2[-1]),
        shifts=shifts,
        nonadjacent_pairs=(n - 1) * (n - 2) // 2,
    )


def idle(ranks, period):
    """A late insertion and an early one act on different writes of one holder."""
    i, j = 71, 73
    layers, prefix = w.calendar()
    assert ranks[i - 1] + 1 == 2 and ranks[i] + 1 == 1 and ranks[j] + 1 == 3
    pair = w.aligned(w.prepare(22, 1), True)
    b = float(np.linalg.norm(w.incoming()) ** 2)
    probs = []
    for t, g in enumerate(layers, 1):
        if t > 2:
            assert i not in g and i - 1 not in g
        pair = w.apply(pair, g)
        if t >= 2:
            v, y = pair
            z = y.reshape(len(v), len(v), -1)
            q = 1 - (
                abs(v[i]) ** 2
                + np.linalg.norm(z[i]) ** 2
                + np.linalg.norm(z[:, i]) ** 2
            ) / (1 + b)
            probs.append(float(q))
    a, r = age(i, j, ranks, period)
    assert (a + 5, r + 5) == (7, 16)
    assert max(probs) - min(probs) < 1e-14
    return dict(
        home=w.step.SITES[i],
        far=w.step.SITES[j],
        launch_after=[2, 3, 4, 5],
        q=probs,
        return_rates=[x / 32 for x in probs],
        first_far=a + 5,
        far_ready=a + 6,
        home_hit=r + 5,
        half_corrected=[(r + 5 - t - 1) / 2 for t in range(2, 6)],
    )


def report():
    chart = w.step.wire(False)
    layers = chart["layers"]
    ranks = {j: t for t, g in enumerate(layers) for j in g}
    p, n = len(layers), len(w.step.SITES)
    lag = []
    for i, j in combinations(range(n), 2):
        relay, home = age(i, j, ranks, p)
        assert 1 <= relay < home
        lag.append(home - 1 - p * (j - i))
    assert set(lag) == {0}
    samples = []
    for i, j in (
        (0, 1),
        (0, 2),
        (0, 64),
        (0, 199),
        (71, 73),
        (71, 75),
        (104, 105),
        (198, 199),
    ):
        a, b = age(i, j, ranks, p)
        samples.append(
            dict(
                left=i,
                right=j,
                send=w.step.SITES[i],
                relay=w.step.SITES[j],
                first=ranks[i] + 1,
                outward=a,
                return_write=b,
                interval=b - 1,
                given_launch=2.0 ** (-2 * (j - i) - int(j != n - 1)),
            )
        )
    c = float(1 / (1 + np.linalg.norm(w.incoming()) ** 2))
    return dict(
        scope="Earliest joint event. Positive colour launch and endpoint records on separate copies.",
        release=chart["release"],
        seed=chart["seed"],
        level=4,
        manifest=chart["manifest_sha256"],
        archive=chart["archive_sha256"],
        pairs=len(lag),
        worst_calendar_residual=max(map(abs, lag)),
        blank=c,
        anchor=64 / 199,
        with_departures=span_check(ranks, p),
        idle_control=idle(ranks, p),
        trials=[arrival_bounds(phase, c) for phase in (1, -1)],
        examples=samples,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
