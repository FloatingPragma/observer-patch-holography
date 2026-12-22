"""Score actual free transfers and the conditional fair-pair expectation at release."""

import json
import numpy as np
from ...unison_reply import packet, front
from . import runs, mirror_runs

T = runs.END
W = runs.W
S = np.array(runs.SIDE)


def forecast(loads, closing, h, rank):
    """Predict the visits and the mean from the preceding close. No future winners."""
    if h.any():
        raise ValueError("previous detector still active")

    def priority(e):
        a, b = runs.PAIRS[e]
        delta = int(loads[a]) - int(loads[b])
        return (
            delta * closing[e] - abs(delta) / 2,
            max(rank[a], rank[b]),
            min(rank[a], rank[b]),
        )

    visits = [[] for _ in range(20)]
    start = loads.astype(float) - 1
    before = sum(start[S])
    for e in sorted(range(30), key=priority, reverse=True):
        a, b = runs.PAIRS[e]
        visits[a].append(b)
        visits[b].append(a)
        start[a] = start[b] = (start[a] + start[b]) / 2
    return np.array(visits), float(sum(start[S]) - before)


def score(arm, q):
    i, t, h = arm
    prev = front._words(i)[T - 1, :, -1] // 3 % 3
    trials = []
    for k in (1, 0, -1):
        lab, mean = forecast(
            prev, t["close"][T - 1] + (k - 1) * q * W, h[T - 1], i["ballots"]
        )
        trials.append(mean)
        if k == 1:
            np.testing.assert_array_equal(lab, t["lab"][T])
    return trials


def match(case, a, b):
    name, n, q, s, g, *_ = case
    i, t, h = a
    j, u, k = b
    if i["ballots"] != j["ballots"] or n <= 0:
        raise ValueError(name)
    np.testing.assert_array_equal(np.array(i["initial_loads"]) + j["initial_loads"], 2)
    f = front._gains(front.field.layout(i), front._words(i), t["lab"])
    r = front._gains(front.field.layout(j), front._words(j), u["lab"])
    m = min(len(f), len(r))
    diff = np.flatnonzero(np.any(f[:m] + r[:m], axis=1))
    end = int(diff[0]) if len(diff) else m
    if end <= T or (not len(diff) and len(f) != len(r)):
        raise ValueError("unexplained movement")
    np.testing.assert_array_equal(t["lab"][T], u["lab"][T])
    # Contact choices depend on the orientation of the two offers only.
    for channel in ("lo", "hi"):
        np.testing.assert_allclose(
            t[channel][: end + 1], -u[channel][: end + 1], atol=1e-8, rtol=0
        )
    np.testing.assert_allclose(t["close"][:end], -u["close"][:end], atol=1e-8, rtol=0)
    # The actual loop errors are common. Imaginary parts have opposite means,
    # so their differences do not cancel unless the physical term vanishes.
    np.testing.assert_allclose(
        t["rate"][: end + 1, :, [0, 2]],
        u["rate"][: end + 1, :, [0, 2]],
        atol=1e-8,
        rtol=0,
    )
    if diff.size:
        if not np.any(h[end - 1] != k[end - 1]) or np.array_equal(
            t["lab"][end], u["lab"][end]
        ):
            raise ValueError(
                "charge-conjugation break without preceding sign and order"
            )
    sign = np.flatnonzero(np.any(h[:m] != k[:m], axis=1))
    observed = int(f[T] @ W)
    for currents, orientation in ((f, 1), (r, -1)):
        assert sum(currents[T:] @ W) == -orientation
        assert np.all(np.isin(np.cumsum(currents[T:] @ W) * orientation, [0, -1, -2]))
        assert int(currents[T] @ W) == orientation * observed
    mu = score(a, q)
    np.testing.assert_array_equal(mu, -np.array(score(b, -q)))
    return dict(
        n=n,
        q=q,
        g=g,
        s=s,
        first=observed,
        mean=mu,
        sign=int(sign[0]) + 1 if sign.size else None,
        breach=end + 1 if diff.size else None,
        duration=len(f) - T,
        mirror=len(r) - T,
        terminal=t["close"][-1] @ W / 6,
        reverse_terminal=u["close"][-1] @ W / 6,
    )


def report():
    fresh = {
        key: a
        for c, (key, a) in zip(runs.cases(), runs.load(), strict=True)
        if c[1] > 0
    }
    data = []
    for case, (key, b) in zip(mirror_runs.cases(), mirror_runs.load(), strict=True):
        if key != case[0]:
            raise ValueError("pair")
        data.append(match(case, fresh[key], b))
    obs = np.array([r["first"] for r in data]).reshape(-1, 3)
    expect = np.array([r["mean"] for r in data]).reshape(-1, 3, 3)
    shifts = expect[:, :, 0] - expect[:, :, 1]
    assert (shifts[::2] == 0).all()
    # Columns are q=-1,0,1 respectively. Same signs on the reversed movement
    # require reversing the order of columns and the sign of the integrated load.
    summary = []
    for idx, q in enumerate(runs.POL):
        a = data[idx::3]
        summary.append(
            dict(
                q=q,
                first=int(sum(obs[:, idx])),
                opposite=int(-sum(obs[:, 2 - idx])),
                mean=expect[:, idx, :].sum(axis=0).tolist(),
                changed=int(np.count_nonzero(shifts[:, idx])),
                first_charge_even=float(
                    np.mean((obs[:, idx] + obs[:, 2 - idx]) / 2 - obs[:, 1])
                ),
                loss=np.sum(
                    (obs[:, idx, None] - expect[:, idx, :]) ** 2, axis=0
                ).tolist(),
                breaks=sum(r["breach"] is not None for r in a),
                unequal_duration=sum(r["duration"] != r["mirror"] for r in a),
                initial=float(q * q / 2),
                predicted=float((6 * q - 1) ** 2 / 72),
                actual=float(np.mean([r["terminal"] ** 2 - 0.5 for r in a]) / 2),
            )
        )
    return dict(
        baseline=packet.digest(runs.BOOK),
        mirror=packet.digest(mirror_runs.BOOK),
        runs=len(data),
        seals=len(data) * 20,
        writes=sum(r["mirror"] + T for r in data),
        distinct=len(
            {
                v["seals"][0]["active_sha256"]
                for v in json.loads(mirror_runs.BOOK.read_bytes())["cases"].values()
            }
        ),
        by_q=summary,
        breaks=sum(r["breach"] is not None for r in data),
        earliest=min(
            (r["breach"] for r in data if r["breach"] is not None), default=None
        ),
        rows=data,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
