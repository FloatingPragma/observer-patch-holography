"""One sign, followed by the withheld transfer and separate closing meters."""

from collections import defaultdict
import json
from math import log

import numpy as np
from scipy.stats import binomtest

from ..unison_reply import front, packet
from ..unison_reply.cut_clock import clock, meters, run
from . import acquire


def guess(j, answer):
    if answer not in (-1, 1) or j not in (1, 3):
        raise ValueError("missing detector or unplanned control")
    plus = {s: float(clock.theory(acquire.WAIT, s)[0, j]) for s in (-1, 1)}
    return max(plus, key=lambda s: answer * plus[s])


def closing(x):
    """Three instruments, in order 1–2, 2–9 and 9–18. No polarity label."""
    y = np.asarray(x)
    if y.shape != (3,):
        raise ValueError("three release meters needed")
    return float((y - 0.5).sum() / 6)


def certify(arm):
    i, t, h = arm
    if not run.eligible(("quiet", acquire.WAIT, None, None, None), h):
        raise ValueError("different terminal")
    mesh = front.field.layout(i)
    w = front._words(i)
    f = front._gains(mesh, w, t["lab"])
    g = meters.cut(mesh)
    s = int(f[0, 6])
    if (
        abs(s) != 1
        or i["initial_loads"] != run.start_load(s).tolist()
        or list(np.argsort(i["ballots"])[::-1]) != run.RANK
    ):
        raise ValueError("opening mismatch")
    if i["strict_repairs"] != 7 or np.count_nonzero(h[:-1]) != 12:
        raise ValueError("wrong reset or strict count")
    np.testing.assert_array_equal(mesh.pair[[0, 6, 26]], [[1, 2], [2, 9], [9, 18]])
    expected = np.zeros_like(f)
    expected[0] = s * g
    expected[-1, [0, 6, 26]] = 1
    np.testing.assert_array_equal(f, expected)
    for x, y in run.CUT:
        if (t["lab"][0, x, 0], t["lab"][0, y, 0]) != (y, x):
            raise ValueError("cut edge was not first")
    for home, path in {
        1: [(2, 12)],
        2: [(1, 28), (9, 22)],
        9: [(18, 52), (2, 58)],
        18: [(9, 68)],
    }.items():
        actual = [
            (int(v), int(c))
            for v, c in zip(t["lab"][-1, home], w[-1, home])
            if c // 27 != c // 3 % 3
        ]
        if path != actual:
            raise ValueError(("wrong encounter", home, actual))
    np.testing.assert_allclose(
        abs(t["lo"] - t["hi"]) / np.sqrt(12), 2 * np.pi, atol=1e-11, rtol=0
    )
    return s


def compare(arms):
    a, b = arms[-1], arms[1]
    ia, ta, ha = a
    ib, tb, hb = b
    np.testing.assert_array_equal(ta["lab"], tb["lab"])
    np.testing.assert_array_equal(front._words(ia)[1:], front._words(ib)[1:])
    np.testing.assert_allclose(
        ta["lo"] - ta["hi"], tb["lo"] - tb["hi"], rtol=0, atol=1e-10
    )
    np.testing.assert_allclose(ta["rate"], tb["rate"], rtol=0, atol=1e-9)
    np.testing.assert_allclose(
        tb["close"] - ta["close"],
        np.tile(2 * meters.cut(front.field.layout(ia)), (len(ha), 1)),
        rtol=0,
        atol=1e-9,
    )
    return dict(
        equal_signs=bool(np.array_equal(ha, hb)),
        changed=np.flatnonzero(ha[-1] != hb[-1]).tolist(),
        contrast=closing(tb["close"][-1, [0, 6, 26]])
        - closing(ta["close"][-1, [0, 6, 26]]),
    )


def count(n, total):
    return dict(
        correct=n,
        total=total,
        tail=float(binomtest(n, total, alternative="greater").pvalue),
    )


def score(groups):
    rows = []
    pp = np.random.default_rng(202612201).integers(2, size=64)
    for (seed, j), arms in groups.items():
        chosen = int(2 * pp[len(rows)] - 1)
        i, t, h = arms[chosen]
        answer = int(h[-1, 9])
        forecast = guess(j, answer)
        actual = certify((i, t, h))
        if actual != chosen or certify(arms[-chosen]) != -chosen:
            raise ValueError("incorrect first gain")
        estimate = closing(t["close"][-1, [0, 6, 26]])
        rows.append(
            dict(
                seed=seed,
                phase=j,
                sign=answer,
                prediction=forecast,
                first_gain=actual,
                withheld=estimate,
                **compare(arms),
            )
        )
    n = len(rows)
    if n != 64:
        raise ValueError("missing trial")
    return dict(
        polarity=count(sum(r["prediction"] == r["first_gain"] for r in rows), n),
        direction=count(
            sum((r["withheld"] - 0.25) * r["prediction"] > 0 for r in rows), n
        ),
        sign_matches=sum(r["equal_signs"] for r in rows),
        changed_at_9=sum(9 in r["changed"] for r in rows),
        max_contrast_error=max(abs(r["contrast"] - 1 / 3) for r in rows),
        rows=rows,
    )


def controls(rows):
    def probability(r, opts):
        p = clock.theory(acquire.WAIT, r["first_gain"], **opts)[0, r["phase"]]
        return float(p if r["sign"] == 1 else 1 - p)

    def ll(opts):
        return sum(log(probability(r, {}) / probability(r, opts)) for r in rows)

    return {
        key: ll(opts)
        for key, opts in dict(
            reverse={"polarity": -1},
            erased={"dephase": True},
            zero={"polarity": 0},
            skip={"extra_turns": -1},
        ).items()
    }


def ordinary(pair):
    def summary(arm):
        i, t, h = arm
        return (
            h,
            t["lab"],
            front._gains(front.field.layout(i), front._words(i), t["lab"]),
        )

    a, b = map(summary, (pair["reply"], pair["relay"]))
    return dict(
        writes=[len(a[0]), len(b[0])],
        **{
            k: not np.array_equal(x, y)
            for k, x, y in zip(("sign", "order", "gain"), a, b)
        },
    )


def report():
    groups = {k: defaultdict(dict) for k in ("reply", "relay")}
    random = defaultdict(dict)
    for which, seed, s, j, arm in acquire.load():
        if s:
            groups[which][seed, j][s] = arm
        else:
            random[seed][which] = arm
    result = {k: score(group) for k, group in groups.items()}
    result["relay"]["llr"] = controls(result["relay"]["rows"])
    result["ordinary"] = {str(k): ordinary(pair) for k, pair in random.items()}
    result["capture"] = packet.digest(acquire.BOOK)
    return result


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
