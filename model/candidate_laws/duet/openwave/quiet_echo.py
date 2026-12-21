"""A free signal through quiet turns with stationary spectators and no payments."""

from fractions import Fraction as F
import json
from math import pi
from pathlib import Path

import numpy as np

from .. import candidate as law
from ..quantum.instrument import event, pair_branches
from ..receipts import same
from . import current
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")
SOURCE, RELAY, LISTENER = 0, 6, 15
LOAD = F(str(law.OFFER_WEIGHTS[0])) / 30
# Fixed outward intervals in units of 1e-18. Checked below by residual enclosure.
BOUNDS = {
    "population": ((151085, 151095), (-1426, -1423)),
    "phase": ((29520, 29530), (-281, -279)),
}
IDENTITY = np.eye(9)
TRACE = np.eye(3).ravel()


def lift(a):
    return np.kron(a, a.conj())


def turn(sim, edge, h, bit):
    a, b = sim.mesh.pair[edge]
    assert h in (a, b)
    sign = 1 if h == a else -1
    port = int(sim.mesh.port[edge])
    return law.pulse(port, sign * (2 * bit - 1) * pi / 6)[:3, :3]


def kernels(sim):
    """Unobserved offers until a question of 15, then maps for each of its replies."""
    u = float(touch(sim, {LISTENER}))
    p, (r, w) = sim.readiness_amplitudes(sim.store_levels(SOURCE))
    ready = lift(np.diag(r[:3]))
    total = ready + lift(np.diag(w[:3]))
    q = p[4]
    skip, ask_r, ask_w = [np.zeros((81, 81), complex) for _ in range(3)]
    specs = (
        (sim.mesh.pair, 2, "load"),
        (sim.face_homes, 5, "face"),
        (sim.mesh.pair, 2, "reserve"),
    )
    for chance, (sets, n, kind) in zip(law.OFFER_WEIGHTS, specs, strict=True):
        mass = chance / len(sets) / n
        for i, sites in enumerate(sets):
            hits = LISTENER in sites
            for bit in range(n):
                a, b = SOURCE in sites, RELAY in sites
                plain = np.kron(total if a else IDENTITY, total if b else IDENTITY)
                active = plain
                if kind == "load" and (a or b):
                    if a and b:
                        ua = lift(turn(sim, i, SOURCE, bit))
                        ub = lift(turn(sim, i, RELAY, bit))
                        active = (
                            plain
                            + np.kron(ua @ ready, ub @ ready)
                            - np.kron(ready, ready)
                        )
                    else:
                        h = SOURCE if a else RELAY
                        delta = (lift(turn(sim, i, h, bit)) - IDENTITY) @ ready
                        correction = (
                            np.kron(delta, IDENTITY) if a else np.kron(IDENTITY, delta)
                        )
                        active = plain + (1 if hits else q) * correction
                if hits:
                    ask_r += (mass / u) * active
                    ask_w += (mass / u) * plain
                else:
                    skip += mass * active
    return p, skip, ask_r, ask_w, u


def intervals(sim):
    """An independent grouping by affected homes, enclosing exact turns and amplitudes."""
    turns = current.frame()[0]
    iv = turns[0, 1][0, 0].ctx

    def number(f):
        return iv.mpf(f.numerator) / f.denominator

    def adj(v):
        return np.vectorize(lambda z: iv.mpc(z.real, -z.imag), otypes=[object])(v)

    g, m = iv.exp(-iv.mpf(3) / 16), iv.exp(-iv.mpf(2) / 16)
    d = iv.exp(((3 + iv.sqrt(5)) / 2 - 3) / 16)
    p = [g, m, m]
    r = np.array(
        [iv.sqrt(x) * iv.exp(1j * iv.mpf(k) / 16) for x, k in zip(p, (3, 2, 2))]
    )
    w = np.array([iv.sqrt(1 - x) for x in p])
    ready = np.kron(r, adj(r))
    total = ready + np.kron(w, w.conj())
    idle = np.ones(9, dtype=object)
    # Probabilities partitioned by contacts with 0 and 6, then by contact with 15.
    weights = {}
    for pairs, chance in zip(
        (sim.mesh.pair, sim.face_homes, sim.mesh.pair), law.OFFER_WEIGHTS, strict=True
    ):
        for sites in pairs:
            key = tuple(int(h in sites) for h in (SOURCE, RELAY, LISTENER))
            weights[key] = weights.get(key, F()) + F(str(chance)) / len(pairs)
    u = number(touch(sim, {LISTENER}))
    plain = [np.zeros(81, dtype=object) for _ in range(2)]
    for (a, b, hit), chance in weights.items():
        plain[hit] += np.kron(total if a else idle, total if b else idle) * number(
            chance
        )
    skip = np.diag(plain[0])
    on_wait = np.diag(plain[1] / u)
    eye = np.eye(9, dtype=object)
    shared = number(LOAD) / 2
    # Local source contacts with D on 0–1 and 0–4. Relay contact with D on 6–16.
    # The two connecting edges 0–6 and 6–15 have ports 0 and 5 respectively.
    on_ready = on_wait.copy()

    def channel(v):
        return np.kron(v, adj(v))

    for sign in (1, -1):
        transforms = {k: channel(turns[k, sign][:3, :3]) for k in (0, 1, 5)}
        t = transforms[0] * ready
        v = channel(turns[0, -sign][:3, :3]) * ready
        skip += (np.kron(t, v) - np.diag(np.kron(ready, ready))) * shared
        skip += np.kron((transforms[1] + transforms[5] - 2 * eye) * ready, eye) * (
            d * shared
        )
        skip += np.kron(eye, (transforms[1] - eye) * ready) * (d * shared)
        on_ready += np.kron(eye, (transforms[5] - eye) * ready) * (shared / u)
    alpha = 1 / (1 / g + 2 / m)
    b = np.diag([alpha / x for x in p]).ravel()
    read = np.kron(np.eye(3, dtype=object).ravel(), np.diag(p).ravel())
    tau = 6 * (2 - iv.sqrt(3)) / 25
    gain = -number(LOAD) / u * tau * (m - g) ** 2 * alpha
    return iv, skip, on_ready, on_wait, u, b, read, gain


def hermitian(x):
    pair = x.reshape((3, 3, 3, 3))
    return ((pair + pair.transpose(1, 0, 3, 2).conj()) / 2).ravel()


def bound(inputs, x, first, joint, diff, arm):
    """Certify (I-skip) solves using trace norm contraction of the omitted-offer channel."""
    iv, a, ask, w, u, b, read, gain = inputs

    def exact(v):
        return np.array([iv.mpc(float(t.real), float(t.imag)) for t in v])

    def residual(v, rhs):
        return sum(abs(t) for t in v - a @ v - rhs * u) / u

    initial = np.kron(exact(x.ravel()), b)
    y = exact(first)
    err = residual(y, initial)
    out = []
    for estimate, turn, scale in ((joint, ask, 1), (diff, ask - w, 2)):
        z = exact(estimate)
        radius = residual(z, turn @ y) + scale * err
        assert radius < iv.mpf("1e-12")
        true_value = ((read @ z).real + radius * iv.mpf([-1, 1])) * gain
        # A stable outward grid. Both endpoints independently checked.
        unit = 10**18
        left, right = BOUNDS[arm][len(out)]
        assert left < true_value * unit < right and left * right > 0
        out.append([left / unit, right / unit])
    return out


def native_prefix(sim, x, b, p):
    """Two offers at each edge, marginalized over both native settings and all answers."""
    keep = [5 * i + j for i in range(3) for j in range(3)]
    contrasts = []
    for edge in ((SOURCE, RELAY), (RELAY, LISTENER)):
        steps = []
        for bit in (0, 1):
            matrices, outcome = pair_branches(sim, event(sim, edge, bit))
            assert outcome["outcome"] == "quiet" and len(matrices) == 4
            steps.extend(k[np.ix_(keep, keep)] for k in matrices.values())
        pair = np.kron(x, b)
        for count in (1, 2):
            pair = sum(k @ pair @ k.conj().T for k in steps) / 2
            marginal = np.trace(pair.reshape(3, 3, 3, 3), axis1=0, axis2=2)
            # Remove roundoff in the analytically zero trace before taking the small difference.
            outgoing = marginal - np.trace(marginal) * b
            if count == 1:
                assert np.max(np.abs(marginal)) < 1e-12 * np.max(np.abs(x))
        x = outgoing
        value = float((p[:3] @ x.diagonal()).real)
        assert value < -1e-14
        contrasts.append(value)
    return contrasts


def read(graph):
    sim = law.ExponentialRepair(np.ones(20, int), *graph)
    sim.reserve2.fill(6)
    sim.energy2 = sim.total()
    sim.check()
    assert touch(sim, {LISTENER}) == F(11, 80)
    assert {
        tuple(e): int(sim.mesh.port[i])
        for i, e in enumerate(sim.mesh.pair)
        if SOURCE in e or RELAY in e
    } == {
        (0, 1): 1,
        (0, 4): 5,
        (0, 6): 0,
        (6, 15): 5,
        (6, 16): 1,
    }
    p, a, ask, w, u = kernels(sim)
    b = np.diag(1 / p[:3])
    b /= np.trace(b)
    g, m = p[:2]
    alpha = 1 / sum(1 / p[:3])
    rate = float(LOAD) / u
    link = event(sim, (RELAY, LISTENER), 0)
    tau = 1 - abs(turn(sim, link.index, LISTENER, 0)[0, 0]) ** 2
    gain = -rate * tau * (m - g) ** 2 * alpha
    before = u * np.linalg.inv(np.eye(81) - a)
    read = np.kron(TRACE, np.diag(p[:3]).ravel())
    eq = np.kron(b.ravel(), b.ravel())
    np.testing.assert_allclose(before @ eq, eq, rtol=0, atol=1e-12)
    for mat in ask, w:
        np.testing.assert_allclose(mat @ eq, eq, rtol=0, atol=1e-12)
    inputs = intervals(sim)
    rows = []
    for name, x in (
        ("population", np.diag([1, -1, 0])),
        ("phase", np.array([[0, -1j, 0], [1j, 0, 0], [0, 0, 0]])),
    ):
        first = hermitian(before @ np.kron(x.ravel(), b.ravel()))
        joint = hermitian(before @ ask @ first)
        diff = hermitian(before @ (ask - w) @ first)
        j_bounds, d_bounds = bound(inputs, x, first, joint, diff, name)
        j = float(gain * (read @ joint).real)
        k = float(gain * (read @ diff).real)
        assert j_bounds[0] < j < j_bounds[1] and d_bounds[0] < k < d_bounds[1]
        rows.append(
            dict(
                arm=name,
                prefix=native_prefix(sim, x, b, p),
                joint=j,
                joint_bounds=j_bounds,
                third=k,
                third_bounds=d_bounds,
            )
        )
    return dict(
        rows=rows,
        first=float(3 * alpha),
        first_two=float(alpha * (g + 2 * m)),
        tilt=tau,
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    assert (law.BETA, law.MINIMUM2) == (1 / 16, 6)
    assert law.OFFER_WEIGHTS == (0.65, 0.25, 0.10)
    assert abs(law.GAMMA - (3 + np.sqrt(5)) / 2) < 1e-12
    data = read(law.graph())
    # Signed ratio -third/joint is strictly larger on the phase launch.
    pop, phase = [BOUNDS[r["arm"]] for r in data["rows"]]
    assert (-pop[1][0]) * phase[0][1] < (-phase[1][1]) * pop[0][0]
    return dict(path=[SOURCE, RELAY, LISTENER], rank=2, **data)


def verify():
    data = collect()
    recorded = json.loads(RECEIPT.read_text())
    if not same(data, recorded):
        raise ValueError("Quiet echo receipt changed")
    for row, saved in zip(data["rows"], recorded["rows"], strict=True):
        for key in ("joint", "third", "prefix"):
            np.testing.assert_allclose(row[key], saved[key], rtol=1e-5, atol=0)
        for key in ("joint_bounds", "third_bounds"):
            assert row[key] == saved[key]
    return data


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
