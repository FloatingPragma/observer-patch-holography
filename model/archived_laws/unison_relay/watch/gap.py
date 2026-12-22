"""Predict the first carried sign after the long interval, conditional on the agreed prefix."""

import json
from math import pi, sqrt

import numpy as np

from ...chime import ports
from ...unison_loom import balance, reader
from ...unison_reply import front, packet
from ..belt import clock, interval_runs, mail_runs, runs


def active(words):
    after = words // 3 % 3
    return np.any(after != words // 27, axis=-1) & (after[..., -1] == 1)


def end(words, home):
    """First active read at home after the first burst, in one-based writes."""
    for k in range(35, len(words)):
        if active(words[k, home]):
            return k + 1
    raise ValueError("absent read")


def crossing_angle(c, gains, edge):
    """Central link from earlier transfers. Opening links are full turns."""
    angle = np.zeros(30)
    electric = np.zeros(30)
    for gain in gains:
        v = angle @ c
        electric += gain - (12 / 25) * c @ (np.sin(v / 3) + np.sin(v / 2))
        angle += electric / 3
    return angle[edge]


def forecast(path, rate=1.0, final_only=False):
    ray = reader.RESET.copy()
    step = clock.turn(rate)
    for rotation in path[:-1]:
        ray = rotation @ (step @ ray)
    ray = path[-1] @ ((clock.turn(1.0) if final_only else step) @ ray)
    return float(abs(ray[0] - 1j * ray[3]) ** 2 / 2)


def predict(home, chart, code, lab, contrasts):
    """Word, visit and offer prefixes end on B. No sign, seed or hidden clock."""
    donor = home + 1
    b = len(code)
    if (
        home not in (1, 11)
        or b != end(code, home)
        or len(lab) != b
        or len(contrasts) != b
    ):
        raise ValueError("expected a prefix ending at the first read")
    np.testing.assert_allclose(abs(contrasts[0]), 2 * pi, rtol=0, atol=1e-12)
    mesh = reader.layout(chart)
    d = balance.design(chart)[0]
    c = balance.loops(chart, d)
    index = {tuple(pair): e for e, pair in enumerate(mesh.pair)}
    edge = index[home, donor]
    gains = front._gains(mesh, code, lab)
    cut = d[list(runs.SIDE)].sum(axis=0)
    q = int(gains[0] @ cut / 6)
    np.testing.assert_array_equal(gains[0], q * cut)
    np.testing.assert_array_equal(cut @ c, 0)
    if cut[edge] or q not in (-1, 0, 1):
        raise ValueError("cut")

    # The first sign is at the receiving home. Each undo must read the
    # donor and leave its hand there until the next move.
    arrivals = np.flatnonzero(active(code[:, home])) + 1
    resets = np.flatnonzero(active(code[:, donor])) + 1
    a = int(arrivals[0])
    np.testing.assert_array_equal(arrivals, [a, a + 4, a + 8, a + 12, b])
    # An initial cut can touch 12. Require the reset pattern from A onwards.
    np.testing.assert_array_equal(resets[resets >= a], arrivals[:-1] + 1)
    r = int(resets[-1])
    expected = np.zeros(b, dtype=int)
    expected[arrivals - 1] = 1 if home == 1 else -1
    expected[arrivals[:-1]] = -expected[arrivals[0] - 1]
    np.testing.assert_array_equal(gains[:, edge], expected)
    for who in (home, donor):
        incident = np.flatnonzero(d[who])
        np.testing.assert_array_equal(gains[a - 1 :, incident[incident != edge]], 0)
    age = b - r
    if a not in (4, 5, 6) or age not in (82, 83, 84):
        raise ValueError("unexpected span")

    def rotations(k, site, peers):
        u = np.eye(5, dtype=complex)
        for peer in peers:
            e = index[min(site, peer), max(site, peer)]
            z = contrasts[k, e] * (1 if site < peer else -1)
            u = ports.pulse(mesh.port[e], z) @ u
        return u

    # r is one-based. Array index r is the first tick after the reset.
    path = [rotations(k, donor, lab[k, donor]) for k in range(r, b - 1)]
    left = list(lab[-1, donor])
    right = list(lab[-1, home])
    incoming = rotations(b - 1, donor, left[: left.index(home) + 1])
    outgoing = rotations(b - 1, home, right[right.index(donor) + 1 :])
    phi = crossing_angle(c, gains[:-1], edge)
    back = np.diag(np.exp(-phi * reader.Y.diagonal()))
    path.append(outgoing @ back @ incoming)
    site = [rotations(k, home, lab[k, home]) for k in range(a + 12, b)]
    if len(path) != age or len(site) != age + 1:
        raise ValueError("path")
    predictions = dict(
        nominal=forecast(path),
        stopped=forecast(path, 0),
        final_only=forecast(path, 0, final_only=True),
        fewer=forecast(path, 1 - 1 / age),
        more=forecast(path, 1 + 1 / age),
        fresh=forecast(path[-1:]),
        no_link=forecast([*path[:-1], outgoing @ incoming]),
        stay=forecast(site),
        fair=0.5,
    )
    donor_order = lab[r:b, donor]
    return dict(
        home=home,
        q=q,
        first=a,
        reset=r,
        read=b,
        turns=age,
        phase=float(phi),
        visit_changes=int(np.any(donor_order[1:] != donor_order[:-1], axis=1).sum()),
        at_crossing=bool(np.any(donor_order[-1] != donor_order[-2])),
        plus=predictions,
    )


def predictions(info, tape):
    chart = {k: info[k] for k in ("level", "faces", "neighbors", "partners")}
    words = front._words(info)
    for home in (1, 11):
        b = end(words, home)
        contrast = (tape["lo"][:b] - tape["hi"][:b]) / sqrt(12)
        yield predict(home, chart, words[:b], tape["lab"][:b], contrast)


def score(rows):
    outcomes = np.array([row["sign"] == 1 for row in rows])
    p = np.array([row["plus"]["nominal"] for row in rows])
    totals = {}
    for key in rows[0]["plus"]:
        z = np.array([row["plus"][key] for row in rows])
        if not np.all((0 < z) & (z < 1)):
            raise ValueError("non-interior probability")
        likelihood = np.log(np.where(outcomes, z, 1 - z))
        gain = np.log(np.where(outcomes, p, 1 - p)) - likelihood
        expected = p * np.log(p / z) + (1 - p) * np.log((1 - p) / (1 - z))
        totals[key] = dict(
            log_score=float(likelihood.sum()),
            gain=float(gain.sum()),
            expected_gain=float(expected.sum()),
            wins=int(sum(gain > 0)),
        )
    return dict(count=len(rows), positive=int(sum(outcomes)), models=totals)


def power(rows, key, observed):
    """Bound the log likelihood ratio distribution on a 0.0002-nat grid.

    Each of the 48 contributions lies between its floor and that floor
    plus a grid step. Bernoulli masses use ordinary floating arithmetic.
    """
    scale = 5000
    mass = np.ones(1)
    offset = 0
    for row in rows:
        p = row["plus"]["nominal"]
        q = row["plus"][key]
        a, b = np.floor(scale * np.log([p / q, (1 - p) / (1 - q)])).astype(int)
        offset += min(a, b)
        next_mass = np.zeros(len(mass) + abs(a - b))
        for shift, weight in ((max(0, a - b), p), (max(0, b - a), 1 - p)):
            next_mass[shift : shift + len(mass)] += mass * weight
        mass = next_mass
    if abs(mass.sum() - 1) > 1e-11:
        raise ValueError("lost probability")
    cumulative = np.cumsum(mass)

    def bounds(x):
        def lower(k):
            i = int(np.floor(x * scale)) - offset - k
            return 0.0 if i < 0 else float(cumulative[min(i, len(mass) - 1)])

        return [lower(len(rows)), lower(0)]

    lo, hi = bounds(0.0)
    return dict(nominal_wins=[1 - hi, 1 - lo], at_or_below_observed=bounds(observed))


def panel(source):
    rows = []
    for key, (i, t, h) in source.load():
        forecasts = list(predictions(i, t))
        for row in forecasts:
            if source is interval_runs and row["turns"] == 83:
                raise ValueError("interval code")
            sign = int(h[row["read"] - 1, row["home"]])
            if sign not in (-1, 1) or h[row["reset"] - 1, row["home"] + 1] == 0:
                raise ValueError("missing detector")
            rows.append(dict(run=key, sign=sign, **row))
    sites = {}
    for home in (1, 11):
        group = [row for row in rows if row["home"] == home]
        results = score(group)
        sites[str(home)] = dict(
            all=results,
            power={
                k: power(group, k, results["models"][k]["gain"])
                for k in ("stopped", "fewer", "more")
            },
            visit_changes=sum(row["visit_changes"] for row in group),
            at_crossing=sum(row["at_crossing"] for row in group),
            by_q={
                str(q): score([row for row in group if row["q"] == q]) for q in runs.POL
            },
        )
    return dict(receipt=packet.digest(source.BOOK), sites=sites, rows=rows)


def report():
    return dict(interval=panel(interval_runs), mail=panel(mail_runs))


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
