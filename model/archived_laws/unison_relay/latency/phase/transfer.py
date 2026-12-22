"""Forecast a change in destination, the electric kick and the next ring traces."""

import json
import numpy as np
from scipy.stats import binom
from ....unison_reply import front, packet
from ... import trace
from ..wake import read as wake
from . import fresh, read, runs


def reference():
    return next(
        arm for name, event, a, arm in runs.references() if name == "202612337-2"
    )


def earlier(original, trial):
    i, t, h = original
    j, u, g = trial
    for k in ("initial_loads", "ballots", "partners", "faces", "neighbors"):
        if j[k] != i[k]:
            raise ValueError("opening")
    np.testing.assert_array_equal(front._words(i)[:2], front._words(j)[:2])
    for k in t:
        np.testing.assert_array_equal(t[k][:2], u[k][:2])
    same = g[:2].copy()
    same[1, 4] = h[1, 4]
    np.testing.assert_array_equal(h[:2], same)
    if g[1, 4] not in (-1, 1):
        raise ValueError("sign")
    lab = u["lab"][2]
    expected = [4, 8, 2] if g[1, 4] < 0 else [8, 4, 2]
    if list(lab[3]) != expected or not all(lab[r, -1] == 3 for r in [4, 8]):
        raise ValueError("unexpected order")
    w = front._words(j)
    arrived, site = read.tag(trial, 9, 2)
    if site != 3 or arrived != [[2, 9, 2, 68], [2, 2, 3, 68]]:
        raise ValueError("other double")
    transfers, end = read.tag(trial, 9, 3)
    return [int(c // 27) for c in w[2, [4, 8], -1]], end, transfers[2:]


def field(arm):
    i, t, _ = arm
    m = front.field.layout(i)
    # Decode from the opening and three signed currents, with no meter outputs.
    w = front._words(i)[:3]
    gains = front._gains(m, w, t["lab"][:3])
    angle = (t["lo"][0] - t["hi"][0]) / np.sqrt(12)
    links = wake.heat.decode(m, angle)
    E = np.zeros_like(links)
    for f in gains:
        _, grad = wake.reader.loops_and_gradient(m, links)
        E += f[:, None, None] * wake.reader.Y - wake.reader.H * grad
        links = links @ wake.reader.drift(E)
    pred = wake.reader.loops_and_gradient(m, links)[0]
    return gains[-1], E, pred


def switch(a, b):
    t, u = a[1], b[1]
    g, E, p = field(a)
    f, F, q = field(b)
    delta = np.zeros(30)
    delta[3], delta[27] = 1, -1
    np.testing.assert_array_equal(f - g, delta)
    np.testing.assert_allclose(
        F - E, delta[:, None, None] * wake.reader.Y, rtol=0, atol=1e-12
    )
    np.testing.assert_array_equal(u["rate"][2], t["rate"][2])
    error = u["close"][2] - t["close"][2] - delta
    np.testing.assert_allclose(error, 0, rtol=0, atol=1e-11)
    kin = float((np.vdot(F, F) - np.vdot(E, E)).real / 10)
    obs = float(delta @ (t["close"][2] + u["close"][2]) / 12)

    def potential(x):
        return float(-6 / 25 * x[:, [0, 2]].sum())

    result = dict(
        kinetic=kin,
        electric_estimate=obs,
        potential=potential(q - p),
        total=kin + potential(q - p),
        electric_error=float(max(abs(error))),
    )
    if min(len(t["rate"]), len(u["rate"])) >= 4:
        actual = u["rate"][3] - t["rate"][3]
        np.testing.assert_allclose(actual, q - p, rtol=0, atol=1e-11)
        rings = sorted(a[0]["faces"][3])
        if np.flatnonzero(abs(actual).max(axis=1) > 1e-10).tolist() != rings:
            raise ValueError("support")
        result.update(
            rings=rings,
            measured=actual[rings].tolist(),
            loop_estimate=potential(actual),
            loop_error=float(abs(actual - (q - p)).max()),
        )
    return result


def report():
    ref = reference()
    p, q = [float(trace.probabilities(ref, j, origin=2)[1, 4]) for j in (0, 2)]
    records = iter(fresh.load())
    trials = []
    for k in range(fresh.N):
        left, a = next(records)
        right, b = next(records)
        if (left, right) != (f"{k}-0", f"{k}-2"):
            raise ValueError("pair")
        before, x, path = earlier(ref, a)
        other, y, alt = earlier(ref, b)
        if before != other:
            raise ValueError("eligibility changed")
        s, t = int(a[2][1, 4]), int(b[2][1, 4])
        if t < s:
            raise ValueError("reversed sign")
        np.testing.assert_array_equal(a[1]["lo"][2], b[1]["lo"][2])
        np.testing.assert_array_equal(a[1]["hi"][2], b[1]["hi"][2])
        fixed = [i for i in range(20) if i != 3]
        np.testing.assert_array_equal(a[1]["lab"][2, fixed], b[1]["lab"][2, fixed])
        row = dict(
            index=k,
            signs=[s, t],
            inputs=before,
            destinations=[x, y],
            steps=[path, alt],
            writes=[len(a[2]), len(b[2])],
        )
        if before == [1, 1]:
            # Both receiving endpoints have larger labels than 3.
            tape = a[1]
            won = bool(np.all(tape["lo"][2, [3, 27]] < tape["hi"][2, [3, 27]]))
            if (x != y) != (s != t and won):
                raise ValueError("destination prediction")
            if x != y:
                if (x, y) != (4, 8):
                    raise ValueError("reverse")
                row["cost"] = switch(a, b)
        trials.append(row)
    if next(records, None) is not None:
        raise ValueError("trailing rows")

    def compare(n, p, value):
        return dict(
            n=n,
            observed=value,
            probability=p,
            central_99=list(map(int, binom.interval(0.99, n, p))),
        )

    eligible = [r for r in trials if r["inputs"] == [1, 1]]
    moves = [r["cost"] for r in eligible if "cost" in r]
    measured = [x for x in moves if "loop_error" in x]
    return dict(
        receipt=packet.digest(fresh.BOOK),
        probabilities=[p, q],
        signs=compare(
            len(trials), q - p, sum(x["signs"][0] != x["signs"][1] for x in trials)
        ),
        switches=compare(len(eligible), (q - p) / 4, len(moves)),
        fourth=len(measured),
        stops=sum(min(r["writes"]) == 3 for r in trials),
        estimates={
            k: float(np.mean([r[k] for r in measured]))
            for k in (
                "kinetic",
                "electric_estimate",
                "potential",
                "loop_estimate",
                "total",
            )
        }
        if measured
        else {},
        trials=trials,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
