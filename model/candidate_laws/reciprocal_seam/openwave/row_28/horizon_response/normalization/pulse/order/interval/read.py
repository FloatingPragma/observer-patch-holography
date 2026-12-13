"""Four terminal settings, a physical return current and one sending clock."""

from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import cos, exp, log, sin, sqrt
from pathlib import Path

import numpy as np

from ...pair import read as pair
from ...returns import read as relay

HERE = Path(__file__).resolve().parent
f = pair.f
reply = relay.reply
EPS = 1e-10  # per sender mean
ETA = 1e-7  # trigger on a single doubly subtracted quadrature


def catalogue(c):
    """First responses of every individual catalogue impulse. Integer arithmetic."""
    g = c.astype(object)
    axis = 6 * np.eye(c.shape[1], dtype=object) - g.T @ g
    starts = pair.ground.SOURCES
    walk = g[starts].T
    fronts = {}
    for age in range(1, c.shape[1] + 1):
        matrix = -(g @ walk)
        for k, origin in enumerate(starts):
            for dest, amplitude in enumerate(matrix[:, k]):
                if dest != origin and amplitude and (origin, dest) not in fronts:
                    fronts[origin, dest] = (age, int(amplitude))
        walk = axis @ walk
    return fronts


def bound(c):
    fronts = catalogue(c)
    rates = {k: abs(Q(path, 9**age)) for k, (age, path) in fronts.items()}
    who = min(rates, key=rates.get)
    weakest = rates[who]
    n = max(age for age, _ in fronts.values())
    assert fronts[who][0] == n
    assert max(rates.values()) <= Q(1, 9)
    # Bounds in inverse squared light ticks. M eigenvalues in (0,12].
    assert np.abs(c.T @ c).sum(axis=1).max() <= 12
    # alpha = 2 sigma^2/729 >= 18/(729 sqrt(8)) > 1/120.
    # Therefore 1-S >= alpha / (2(1+alpha)) > 1/242.
    passive = Q(3, (242 * 2 * n) ** 2)
    # -log(cos^2 t) >= t^2 on |t|<pi/2.
    ideal = 3 * ((weakest / 9) ** 2 / (2 * n)) ** 2
    # Even accepting every joint logical flag except one rare combination
    # of the two copies costs one nonzero atom. Allow serial timing.
    two_c5 = 3 * (Q(1, 484**2 * 4 * n)) ** 2
    two_ideal = 3 * ((weakest / 9) ** 4 / (64 * 4 * n)) ** 2
    # Two returned quadratures have length 6 V |H sin(H/9)|.
    # V>0.95, sinc>0.99. Even 3/5 H^2 is a strict lower bound.
    minimum = Q(3, 5) * weakest**2
    return dict(
        individual_ordered_contacts=len(fronts),
        silent=len(pair.ground.SOURCES) * (len(c) - 1) - len(fronts),
        counts={
            str(k): j for k, j in sorted(Counter(a for a, _ in fronts.values()).items())
        },
        weakest=list(who),
        age=n,
        numerator=fronts[who][1],
        transfer=str(weakest),
        min_two_quadrature_reply=str(minimum),
        c5_inverse_light_tick_squared=str(passive),
        ideal_inverse_light_tick_squared=str(ideal),
        two_flags_c5=str(two_c5),
        two_flags_ideal=str(two_ideal),
    )


def apparatus():
    split = pair.gate()
    initial = pair.prepared()
    # On either possible +1 input the exchange of the visitor with W
    # writes the same current when both passes have been recorded.
    for i in (1, 2, 3):
        term = pair.ball.swap_term(i, 5, 2)
        assert (term.left, term.right, term.flux) == (5, i, -2)
    return split, initial


def trial(field, split, psi):
    """Compute full and logical double pass for four powers of the same drive."""
    table = []
    for phase in range(4):
        # pair.propagate inserts the quarter-turn operator between splitters.
        # Powers make the diagonal phases on the two intermediate orders.
        delta = np.exp(-1j * np.array([(field + 2) ** 2, (field - 2) ** 2]) / 108)
        diag = np.array([[-1j, 1j], [1, 1j]]) ** phase
        gates = [
            (u.conj().T @ np.diag(delta * p) @ u)[:, 0]
            for u, p in zip(split, diag, strict=True)
        ]
        keep = np.kron(pair.UNIT, np.diag(np.array(gates)[:, 0]))
        move = pair.ball.exchange(np.pi)
        g = psi.reshape(4, 4)
        final = g @ keep.T @ move.T @ keep.T @ move.T
        if phase < 2:
            other = pair.propagate(field, phase, split, psi)[2]
            np.testing.assert_allclose(other, final.ravel(), atol=2e-14, rtol=0)
        code = final[np.ix_(pair.CODE, pair.CODE)]
        table.append([np.vdot(final, final).real, 2 * np.vdot(code, code).real])
    return np.array(table)


def contacts(var, mu, setup):
    grid, w = np.polynomial.hermite.hermgauss(20)
    full, s = (
        sum(
            weight * trial(mu + sqrt(2 * var) * z, *setup)
            for weight, z in zip(w, grid, strict=True)
        )
        / sqrt(np.pi)
    ).T
    assert abs(full.sum() - 19 / 8) < 2e-14
    np.testing.assert_allclose(
        2 * s - 1, 4 * (full - np.roll(full, 2)) / 3, atol=2e-14, rtol=0
    )
    return full, s


def decode(means):
    """Only the sender's four differences enter. No propagation, variance or age."""
    den = sum(means)
    if abs(den) < 8 * EPS:
        raise ValueError("No resolved return")
    return np.array(
        [
            (1 + (19 / 6) * (x - y) / den) / 2
            for x, y in zip(means, np.roll(means, 2), strict=True)
        ]
    )


def uncertainty(means):
    # Each difference has error at most 2 EPS, the denominator 8 EPS.
    # |(x-y)/den|<=6/19 from positivity of the decoded probabilities.
    return (19 / 12) * (4 + 8 * 6 / 19) * EPS / (abs(sum(means)) - 8 * EPS)


def arrival(outward, back, var, wait=0, block=False):
    """Independent banks at each stop. Read only after a possible round trip."""
    for duration in range(len(outward)):
        for a in range(duration + 1):
            b = duration - a - wait
            if b < 0:
                continue
            # Opposite drive difference at quarter and three quarters.
            signal = (
                0
                if block
                else 3
                * float(back[b])
                * exp(-2 * var / 729)
                * sin(-2 * float(outward[a]) / 9)
            )
            # Eight means enter the live/blank opposite-drive response.
            if abs(signal) > ETA + 8 * EPS:
                return a, b, duration
            assert abs(signal) < ETA - 8 * EPS
    return None


def contrast(response, var, mu):
    """Live minus blank for the two opposite-setting differences."""
    scale = 3 * response * exp(-2 * var / 729)
    # 1 - cos(2 mu/27) loses the smaller quadrature at weak drive.
    return scale * 2 * sin(mu / 27) ** 2, scale * sin(2 * mu / 27)


def measure(row, c, setup):
    j = row["edge"]
    var = row["variance"]
    outbound = reply.responses(c, 71, j, 10)
    back = reply.responses(c, j, 71, 10)
    a, b, age = arrival(outbound, back, var)
    assert a == b == row["count"] and outbound == back
    assert arrival(outbound, back, var, block=True) is None
    mu = -3 * float(outbound[a])
    live, code = contacts(var, mu, setup)
    blank, quiet = contacts(var, 0, setup)
    start, base = [-4 * float(back[b]) * x for x in (live, blank)]
    readings = decode(start)
    empty = decode(base)
    np.testing.assert_allclose(readings, code, atol=5e-14, rtol=0)
    np.testing.assert_allclose(empty, quiet, atol=5e-14, rtol=0)
    for k, name in enumerate(("plain", "quarter")):
        assert abs(readings[k] - row[name]["live"]["balance"]) < 1e-12
    z = (start - np.roll(start, 2)) - (base - np.roll(base, 2))
    stable = contrast(float(back[b]), var, mu)
    np.testing.assert_allclose(z[:2], stable, atol=1e-14, rtol=0)
    assert abs(z[1]) > ETA + 8 * EPS
    watch = []
    # Calibrate using the first independent 71 impulse, no marker transport.
    local = reply.responses(c, 71, 71, age + 2)
    for delay in range(3):
        measured = arrival(outbound, back, var, delay)
        assert measured == (a, b, age + delay)
        k = measured[-1]
        trial = -3 * local[k]
        signed = trial.numerator * relay.PRECISION // trial.denominator
        assert relay.decode(signed) == [k]
        watch.append(dict(wait=delay, value=str(trial), age=k))
    return dict(
        receiver=j,
        owner=row["receiver"],
        first_contact=a,
        return_age=age,
        watch=watch,
        live=list(map(f, start)),
        blank=list(map(f, base)),
        contrast=list(map(f, stable)),
        decoded=list(map(f, readings)),
        conditional_error=f(uncertainty(start)),
        logs=[f(-log(q)) for q in readings[:2]],
        pulse_only=f(-2 * log(cos(mu / 27))),
    )


def uniform(results):
    """All common phase settings. Use enclosures at the printed precision."""
    vec = []
    for row in results:
        assert row["conditional_error"] < 8e-8
        vec.append([2 * Q(str(p)) - 1 for p in row["decoded"][:2]])
    # Allow a full 1e-7 per decoded component. Thus a 3e-7 norm
    # uncertainty and <7e-7 on a dot product or signed area.
    a, b = vec

    def length(u):
        return sum(z * z for z in u)

    for u, low, high in [(a, 988786, 988788), (b, 988643, 988645)]:
        assert Q(low, 10**6) ** 2 < length(u) < Q(high, 10**6) ** 2
    dot = sum(x * y for x, y in zip(a, b, strict=True))
    cross = a[0] * b[1] - b[0] * a[1]
    err = Q(7, 10**7)
    assert dot > err and (abs(cross) + err) / (dot - err) < Q(32, 10000)
    radius = Q(989, 1000)
    # Derivatives bounded by 2/(1-V^2) and 1/sqrt(1-V^2).
    assert Q(147, 1000) ** 2 < 1 - radius**2
    eta = 2 * Q(15, 100000) / (1 - radius**2) + Q(32, 10000) / Q(147, 1000)
    assert 1 / (1 - eta) < Q(26, 25)
    return dict(
        visibility_upper=str(radius),
        visibility_difference="3/20000",
        phase_difference="2/625",
        log_ratio_bound=str(eta),
        max_duration_ratio="26/25",
    )


def read():
    src = pair.HERE / "record.json"
    data = json.loads(src.read_bytes())
    assert data == pair.read()
    edges, _, c = pair.ground.setup()
    assert edges[71][0] == relay.S
    setup = apparatus()
    answer = [measure(row, c, setup) for row in data["receivers"]]
    return dict(
        release=data["release"],
        manifests=data["manifests"],
        sites=data["sites"],
        sender=list(edges[71]),
        pair_sha256=sha256(src.read_bytes()).hexdigest(),
        mean_error=EPS,
        threshold=ETA,
        results=answer,
        aperture=bound(c),
        common=uniform(answer),
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))
