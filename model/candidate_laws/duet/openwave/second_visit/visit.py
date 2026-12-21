"""Exact two-visit predictions including every refusal, hold and competing loss."""

from dataclasses import dataclass, replace
import json
from math import exp, log, pi, sqrt
from pathlib import Path
import sys

import numpy as np

from model.candidate_laws.duet.openwave.collective_modes import triplet
from model.candidate_laws.duet.receipts import same

OUT = Path(__file__).with_suffix(".json")
AGES = (1, 2, 4, 8, 12, 16)
GROUND = np.diag([1.0, 0.0]).flatten()
TRACE = np.eye(2).flatten()


def check(x, y, atol=1e-10):
    np.testing.assert_allclose(x, y, atol=atol, rtol=0)


@dataclass(frozen=True)
class Reading:
    p0: float
    p1: float
    upper: float
    angle: float

    @property
    def slope(self):
        return log(self.p1 / self.p0)

    def shift(self, work):
        return np.array([self.p0, self.p1, self.upper]) * exp(-work * self.slope)


def calibrate():
    """Use only observations at the first visit. No readings after refund."""
    observed = []
    for sign in (1, -1):
        sim, op, launch, counts = triplet.start(sign, both=True)
        # P(at least k waits before the first local mark). Both score-one
        # directions have the same ready probability.
        _, (_, w) = sim.readiness_amplitudes(sim.store_levels(6))
        f = np.array([np.linalg.norm(w**k * sim.hands[6]) ** 2 for k in range(4)])
        m = np.array([f[:2], f[1:3]])
        c = np.linalg.solve(m, f[2:])
        p, q = sorted(1 - np.roots([1, -c[1], -c[0]]))
        assert 0 < p < q < 1
        readers, _ = triplet.effects(sim, op)
        raw, hazard = triplet.responses(sim, sign, readers)
        _, a, _, _, _ = triplet.fit(raw[:11, :3])
        observed.append(
            dict(
                hazard=hazard,
                determinant=float(np.linalg.det(a)),
                trace=float(np.trace(a)),
                waits=f.tolist(),
            )
        )
    check(observed[0]["waits"], observed[1]["waits"])
    step = triplet.clock(observed)
    d = hazard * 165 / 65
    values = Reading(float(p), float(q), float(d), step["signed_step"])
    check(values.slope, values.angle)
    check(sqrt(p * q) / (1 - sqrt((1 - p) * (1 - q))), step["attenuation"])
    # Do not feed last-place error from the first tomography solve through
    # every age or compare it as though it were a physical uncertainty.
    values = replace(values, angle=round(values.angle, 8))
    for v in observed:
        v["determinant"] = round(v["determinant"], 8)
        v["trace"] = round(v["trace"], 8)
    return values, dict(
        launch=launch,
        first=observed,
        readings=vars(values),
        price_slope=values.slope,
        hazard=hazard,
    )


def conjugate(u):
    """Row-major density coordinates."""
    return np.kron(u, u.conj())


def turn(s):
    # Active plane at port 0, after fixing the second basis vector's phase.
    proj = np.array([[2, sqrt(6)], [sqrt(6), 3]]) / 5
    return np.eye(2) + (np.exp(-1j * s * pi / 6) - 1) * proj


def filters(values, cost):
    p, q, d = values.shift(cost)
    r = np.diag([sqrt(p), sqrt(q) * np.exp(-1j * values.angle)])
    w = np.diag(np.sqrt(1 - np.array([p, q])))
    return conjugate(r), conjugate(w), d


def inverse(step):
    assert np.max(abs(np.linalg.eigvals(step))) < 1 - 1e-8
    return np.linalg.inv(np.eye(len(step)) - step)


def first(s, values):
    """Unnormalized incoming columns for return tags 4 and {0,3} at 6."""
    r, w, d = filters(values, 0)
    mark = r @ inverse(w)
    u = conjugate(turn(s))
    h = 13 * d / 165
    # A hold rotates both hands in opposite directions. Keep the spectator
    # count modulo 12 so its refund tag stays correlated with the traveller.
    advance = np.roll(np.eye(12), 1, axis=0)
    step = (1 - 6 * h) * np.kron(np.eye(12), mark) + h * np.kron(
        advance, mark @ u.conj().T
    )
    initial = np.kron(np.eye(12)[0], mark @ u @ GROUND)
    retain = np.array(
        [1 - (1 + 1 / sqrt(5)) / 2 * np.sin((k - 1) * pi / 12) ** 2 for k in range(12)]
    )
    refund = h * np.kron(np.stack([retain, 1 - retain]), u)

    def read(x):
        return (refund @ x).reshape(2, 4)

    out = {0: read(inverse(step) @ initial)}
    check(sum(out[0] @ TRACE), 1 / 5)
    x = initial
    for n in range(1, max(AGES) + 1):
        if n in AGES:
            out[n] = read(x)
            check(sum(out[n] @ TRACE), h * (1 - 5 * h) ** (n - 1))
        x = step @ x
    return out


def second(s, values, upper):
    """At 0 the traveller is active. At 6 use an upper or active peer."""
    r, w, d = filters(values, 0.5)
    u = turn(s)
    if upper:
        pr, pw, pu = np.array([[d]]), np.array([[1 - d]]), np.ones((1, 1))
        trace = np.ones(1)
    else:
        pr, pw, pu = r, w, conjugate(u)
        trace = TRACE
    eye, peer = np.eye(4), np.eye(len(pr))
    r0, w0 = np.kron(r, peer), np.kron(w, peer)
    r6, w6 = np.kron(eye, pr), np.kron(eye, pw)
    both = r0 @ r6
    hold = np.kron(conjugate(u.conj().T), pu)
    ext = values.upper
    # Out of 250 units touching either home, 85 are exclusive to each
    # and 80 touch both. First sum steps with no tick at 0.
    no = (85 * w0 + 85 * w6 + (85 - 4 * ext) * r6 + 80 * w0 @ (r6 + w6)) / 250
    live = ((85 - 56 * ext) * r0 + 80 * r0 @ w6 + 50 * both + 13 * hold @ both) / 250
    miss = (56 * ext * r0 + 4 * ext * r6) / 250
    total = np.kron(TRACE, trace)
    check(total @ (no + live + miss + 17 / 250 * both), total)
    # All three joint choices see the same input. The move turns once
    # more. The two reserve transfers keep the sign at 0.
    low, high = [np.diag(values.shift(x)[:2]).flatten() for x in (0, 1)]
    rows = np.stack([TRACE, low @ conjugate(u), low, high])
    pay = np.kron(rows, trace) @ both * (17 / 250)
    wait = inverse(no)
    step = live @ wait
    finish = pay @ wait
    all_ages = finish @ inverse(step)
    check(all_ages, pay @ inverse(no + live))
    effects = {0: all_ages}
    for m in range(1, max(AGES) + 1):
        if m in AGES:
            effects[m] = finish
        finish = finish @ step
    return effects


def kernel(s, values):
    d = second(s, values, True)
    t = second(s, values, False)
    # Return tags 0/3 have a half-ground and half-upper peer. The final
    # tag of the new single is marginalized, so cross blocks drop out.
    return {
        m: np.stack([d[m], 0.5 * (d[m] + t[m] @ np.kron(np.eye(4), GROUND[:, None]))])
        for m in d
    }


def row(x, effect, erase=False):
    if erase:
        x = x * [1, 0, 0, 1]
    hits = (effect @ x[:, :, None])[:, :, 0]
    check(hits.imag, 0)
    out = np.vstack([hits.real.sum(axis=0), hits.real])
    assert (out[:, 0] > 0).all()
    out[:, 1:] /= out[:, :1]
    assert (out > 0).all() and (out < 1).all()
    return out


def collect():
    if not __debug__:
        raise RuntimeError("Use assertions")
    values, calibration = calibrate()
    results = {}
    for s in (1, -1):
        inbound = first(s, values)
        k = kernel(s, values)
        states = {n: np.real(x @ TRACE) for n, x in inbound.items()}
        exact = {}
        for n, x in inbound.items():
            for m, f in k.items():
                response = row(x, f)
                check(response[:, 2] / response[:, 3], exp(values.slope))
                exact[f"{n}/{m}"] = response.tolist()
        first_age = np.array(exact["1/0"])[1:, 0] / states[1]
        assert first_age[0] > first_age[1] + 0.01
        rivals = {"erase": k}
        for name, mult in [
            ("faster", exp(values.slope / 2)),
            ("reserve", 7 / 6),
            ("stopped", 0),
        ]:
            rivals[name] = kernel(s, replace(values, angle=mult * values.angle))
        controls = {}
        for name, alt in rivals.items():
            controls[name] = {}
            for n, m in ((0, 0), (1, 8), (8, 8), (1, 16)):
                change = row(inbound[n], alt[m], name == "erase")[0] - np.array(
                    exact[f"{n}/{m}"][0]
                )
                controls[name][f"{n}/{m}"] = change.tolist()
        results[str(s)] = dict(
            tags={str(n): x.tolist() for n, x in states.items()},
            joint_given_tag_at_n1=first_age.tolist(),
            outcomes=exact,
            changes=controls,
        )
    return dict(calibration=calibration, signs=results)


def verify():
    data = collect()
    assert same(data, json.loads(OUT.read_text()))
    return data


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        OUT.write_text(json.dumps(collect(), indent=2) + "\n")
    else:
        print(verify()["calibration"])
