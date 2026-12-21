"""One free visit, three detectors, and a recurrence identified at only one exit."""

from copy import deepcopy
from fractions import Fraction
from itertools import product
import json
from math import atan2, cos, pi, sin, sqrt
from pathlib import Path
import sys

import numpy as np
from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.openwave import cycle
from model.candidate_laws.duet.openwave.calorimeter import flight
from model.candidate_laws.duet.openwave.first_return import check
from model.candidate_laws.duet.openwave.release import touch
from model.candidate_laws.duet.quantum.instrument import Branch, event, pair_branches
from model.candidate_laws.duet.receipts import same

OUT = Path(__file__).with_suffix(".json")
N = 51
COLUMNS = ("15.0.ground", "15.0.one", "15.1.ground", "15.1.one", "16.ground", "0.ready")
FIT = np.array([0, 4, 8])
HELD = (12, 16, 20, 32, 50)


def start(sign, *, both=False):
    graph, adj, bound = flight.apparatus()
    loads = np.ones(20, int)
    loads[0] += sign
    loads[[15, 16]] -= sign
    if both:
        loads[[1, 4]] -= sign
    initial = law.ExponentialRepair(loads, *graph)
    initial.reserve2[:] = 6
    initial.reserve2[[0, 6]] = 7
    initial.energy2 = initial.total()
    initial.hands[:] = np.eye(5)[4]
    initial.hands[0] = np.eye(5)[0]
    op = event(initial, (0, 6), int(sign < 0))
    probability = 0.0
    for w in range(3):
        sim = deepcopy(initial)
        key = (0, 0, w, 4)
        rec, answers = sim.compare(op, Branch(key))
        probability += np.prod(
            [a["probabilities"][k] for a, k in zip(answers, key, strict=True)]
        )
        assert rec["outcome"] == "odd" and rec["port"] == 0
        assert np.all(sim.reserve2 == 6)
    # Before the first joint approval touching 0 or 6, all unrelated
    # approvals are unfunded or quiet on upper hands. Sum all refusals.
    sharp = [
        initial.readiness_amplitudes(initial.store_levels(h))[0][0 if h == 0 else 4]
        for h in range(20)
    ]
    approved = 0.0
    counts = {}
    for (kind, count, choices), weight in zip(
        (("load", 30, 2), ("face", 12, 5), ("reserve", 30, 2)),
        law.OFFER_WEIGHTS,
        strict=True,
    ):
        for k, bit in product(range(count), range(choices)):
            setting = law.Opportunity(kind, k, bit)
            sites = initial.actors(setting)
            if {0, 6}.intersection(sites):
                approved += (
                    weight / (count * choices) * np.prod([sharp[h] for h in sites])
                )
            else:
                before = deepcopy(initial).apply(setting)
                assert before["before"] == before["after"]
            trial = deepcopy(sim)
            r = trial.apply(setting)
            result = r["outcome"]
            counts[result] = counts.get(result, 0) + 1
            if result == "strict":
                assert trial.actors(setting) in ((6, 15), (6, 16))
                assert max(abs(trial.cycles.T @ trial.electric)) <= 2
                assert law.sphere._consent(trial.load, np.array(adj).T, bound) == (
                    1 if sign > 0 else 2
                )
            elif result == "odd":
                assert k == op.index
                assert (r["before"] == r["after"]) == (bit == op.choice)
            else:
                assert r["before"] == r["after"]
                assert kind != "load" or 6 not in trial.actors(setting)
    assert counts["strict"] == 4 and counts["odd"] == 2 and sum(counts.values()) == 180
    bank = [1 << i for i in range(20)]
    for _ in range(bound):
        bank = [
            m | bank[a] | bank[b] | bank[c]
            for m, (a, b, c) in zip(bank, adj, strict=True)
        ]
    assert all(v == (1 << 20) - 1 for v in bank)
    weight = probability * float(Fraction(13, 1200)) / approved
    return sim, op, float(weight), counts


def effects(sim, op):
    """Detector effects on the arriving triplet after its ready filter.

    Pull them back through every native terminal work and phase answer.
    """
    p, (r, _) = sim.readiness_amplitudes(sim.store_levels(6))
    assert abs(p[4] - p[3]) < 1e-12
    leg = np.eye(5, dtype=complex)[:, :3] / r[:, None]
    peer = (np.eye(5)[4] / r)[:, None]
    sharp = []
    for j, bit in product((15, 16), (0, 1)):
        stop = event(sim, (6, j), bit)
        branches, rec = pair_branches(sim, stop)
        assert rec["outcome"] == "strict"
        outputs = np.zeros((3, 3, 3), complex)
        back = np.kron(leg, peer)
        for key, k in branches.items():
            if key[:2] != (0, 0):
                continue
            m = k @ back
            if key[-1] == 4:
                assert np.max(abs(m)) < 1e-12
            else:
                outputs[key[-1] % 3] += m.conj().T @ m
        check(outputs.sum(axis=0), np.eye(3))
        if j == 15:
            sharp.extend(outputs[:2])
        elif bit == 0:
            sharp.append(outputs[0])
        else:
            check(sharp[-1], outputs[0])
    ret = event(sim, (0, 6), 1 - op.choice)
    branches, _ = pair_branches(sim, ret)
    after = deepcopy(sim)
    rec = after.apply(ret)
    assert rec["outcome"] == "odd" and rec["after"]["reserve2"] == [7, 7]
    prices = np.array([cycle.binary(after, v.astype(complex), 0) for v in np.eye(5)])
    observable = np.kron(np.diag(prices), np.eye(5))
    back = np.kron(peer, leg)
    effect = np.zeros((3, 3), complex)
    for key, k in branches.items():
        if key[:2] == (0, 0):
            m = k @ back
            effect += m.conj().T @ observable @ m
    sharp.append(effect)
    return np.array(sharp), prices[:3]


def launch_turn(sign):
    return law.pulse(0, -sign * pi / 6)[:3, :3]


def calibration(sign, prices):
    """A separate static calibration, no travelling-clock parameter."""
    u = launch_turn(sign)
    projector = (u - np.eye(3)) / (np.exp(-1j * sign * pi / 6) - 1)
    check(projector @ projector, projector)
    check(projector.conj().T, projector)
    check([projector.trace(), projector[0, 0]], [1, 2 / 5])
    basis = np.eye(3, dtype=complex)[:, :2]
    basis[1:, 1] = u[1:, 0] / np.linalg.norm(u[1:, 0])
    check(u @ basis, basis @ (basis.conj().T @ u @ basis))
    reference = []
    for bit in (0, 1):
        w = law.pulse(5, (2 * bit - 1) * pi / 6)[:3, :3]
        reference.extend(cycle.density(x.conj()) for x in w[:2])
    reference.extend([np.diag([1, 0, 0]), u.conj().T @ np.diag(prices) @ u])
    blocks = basis.conj().T @ np.array(reference) @ basis

    def row(a):
        return [a[0, 0].real, a[1, 1].real, a[0, 1].real, a[0, 1].imag]

    mat = np.array([row(np.eye(2))] + [row(x) for x in blocks[:3]])
    targets = np.array([row(x) for x in blocks])
    return np.linalg.solve(mat.T, targets.T), reference


def compare_words(sim, op, readers):
    """Spot-check conditional effects directly on positive native branches."""
    for word in ("", "H", "WRHHW"):
        cur = deepcopy(sim)
        for symbol in word:
            if symbol == "H":
                r, _ = cur.compare(op, Branch((0, 0)))
                assert r["outcome"] == "odd" and r["before"] == r["after"]
            else:
                r, _ = cur.compare(
                    event(cur, (6, 16), 0), Branch((int(symbol == "W"), 1))
                )
                assert r["outcome"] == "waiting"
        _, (ready, _) = cur.readiness_amplitudes(cur.store_levels(6))
        v = (ready * cur.hands[6])[:3]
        v /= np.linalg.norm(v)
        predicted = np.trace(readers @ cycle.density(v), axis1=1, axis2=2)
        actual = []
        for j, bit in ((15, 0), (15, 1), (16, 0)):
            totals = np.zeros(5)
            trial = event(cur, (6, j), bit)
            for w in range(3):
                _, a = deepcopy(cur).compare(trial, Branch((0, 0, 2, w)))
                assert a[3]["home"] == a[5]["home"] == j
                totals += a[3]["probabilities"][w] * np.array(a[5]["probabilities"])
            actual.append(totals[0] + totals[3])
            if j == 15:
                actual.append(totals[1])
        cur.compare(event(cur, (0, 6), 1 - op.choice), Branch((0, 0)))
        actual.append(cycle.binary(cur, cur.hands[0], 0))
        check(actual, predicted)


def responses(sim, sign, readers, variant="native"):
    ratio = Fraction(13, 1200) / touch(sim, {6})
    assert ratio == Fraction(13, 165)
    p, (r, w) = sim.readiness_amplitudes(sim.store_levels(6))
    hazard = 5 * float(ratio) * p[4]
    alpha = hazard / (5 * (1 - hazard))
    u = launch_turn(sign)
    step = np.outer(r, r.conj()) / (1 - np.outer(w, w))
    step = step[:3, :3]
    check(np.diag(step), np.ones(3))
    if variant == "erased":
        step[0, 1:] = 0
        step[1:, 0] = 0
    if variant == "no_clock":
        step = abs(step)
    if variant == "no_holds":
        alpha = 0.0
    x = cycle.density(u[:, 0])
    raw = []
    for _ in range(N):
        x = x * step
        raw.append(np.trace(readers @ x, axis1=1, axis2=2).real)
        x = (1 - alpha) * x + alpha * (u.conj().T @ x @ u)
    return np.array(raw), float(hazard)


def fit(y):
    """Only receiver 15 at ages 1–3,5–7,9–11. No calibrated axes."""
    diff = np.diff(y, axis=0)
    x = diff[FIT]
    assert np.linalg.svd(x, compute_uv=False)[-1] > 2.6e-5
    A = np.linalg.solve(x, diff[FIT + 1])
    roots = np.linalg.eigvals(A)
    z = roots[np.argmax(roots.imag)]
    b = roots[np.argmin(abs(roots.imag))].real
    assert z.imag > 0 and abs(z) < 1 and 0 < b < 1
    intercept = y[1] - y[0] @ A
    prediction = [y[0]]
    for _ in range(N - 1):
        prediction.append(intercept + prediction[-1] @ A)
    return np.array(prediction), A, z, float(b), float(np.linalg.cond(x))


def panel(sign):
    sim, op, launch, counts = start(sign)
    readers, prices = effects(sim, op)
    compare_words(sim, op, readers)
    table, operators = calibration(sign, prices)
    check(readers, operators)
    data, hazard = responses(sim, sign, readers)
    y, A, z, b, cond = fit(data[:11, :3])
    predicted = np.column_stack([np.ones(N), y]) @ table
    error = np.max(abs(data - predicted))
    assert error < 1e-9
    # This reduction acts directly on observed probabilities, independently
    # of the age-independent detector offsets or normalization at each exit.
    wave = data[2:] - (1 + b) * data[1:-1] + b * data[:-2]
    residual = wave[2:] - 2 * z.real * wave[1:-1] + abs(z) ** 2 * wave[:-2]
    assert np.max(abs(residual)) < 1e-11
    # First two samples specify the complex coefficient in each channel.
    c = wave[0] + 1j * (z.real * wave[0] - wave[1]) / z.imag
    assert min(abs(c)) > 1e-8
    controls = {}
    for mode in ("erased", "no_holds", "no_clock"):
        alt, h = responses(sim, sign, readers, mode)
        assert h == hazard
        controls[mode] = dict(
            max_change=float(np.max(abs(alt - data))),
            age_16=alt[15].tolist(),
            rank=int(
                np.linalg.matrix_rank(np.diff(alt[:11, :3], axis=0)[FIT], tol=1e-12)
            ),
        )
    assert controls["erased"]["rank"] <= 1 and controls["no_holds"]["rank"] <= 2
    assert controls["no_clock"]["max_change"] > 0.2
    result = dict(
        sign=sign,
        launch=launch,
        settings=counts,
        hazard=hazard,
        sharp_at_0=prices[:2].tolist(),
        fit_condition=cond,
        determinant=float(np.linalg.det(A)),
        trace=float(np.trace(A)),
        map=A.tolist(),
        real_root=b,
        complex_root=[float(z.real), float(z.imag)],
        modulus=float(abs(z)),
        angle=float(np.angle(z)),
        wave_coefficients=[[float(a.real), float(a.imag)] for a in c],
        measured=data.tolist(),
        held={str(n): predicted[n - 1].tolist() for n in HELD},
        controls=controls,
    )
    return result


def clock(panels):
    # The calibrated holding projector has ground weight 2/5. Opposite
    # signs have transposed rotations and a shared wait response.
    a = panels[0]["hazard"] / (5 * (1 - panels[0]["hazard"]))
    t = pi / 6
    nz = 2 * (2 / 5) - 1
    det = 1 - 2 * a * (1 - a) * (1 - cos(t))
    d, e = [sqrt(r["determinant"] / det) for r in panels]
    assert abs(d - e) < 1e-10
    t0, t1 = [r["trace"] for r in panels]
    axis = 1 - a * (1 - cos(t)) * (1 - nz**2)
    plane = 2 - a * (1 - cos(t)) * (1 + nz**2)
    x = ((t0 + t1) / 2 - axis) / (d * plane)
    y = (t0 - t1) / (-4 * d * a * nz * sin(t))
    assert abs(x * x + y * y - 1) < 1e-9
    return dict(hold_probability=a, attenuation=d, signed_step=atan2(y, x))


def cross_readout(panels):
    """Learn the detector map on doubles without a port calibration."""
    plus, minus = [np.array(p["measured"]) for p in panels]
    diff = np.diff(plus, axis=0)[FIT]
    weights = np.linalg.solve(diff[:, :3], diff[:, 3:])
    base = plus[0, 3:] - plus[0, :3] @ weights
    assert np.max(abs(plus[:, :3] @ weights + base - plus[:, 3:])) < 1e-9
    early = fit(minus[:11, :3])[0]
    forecast = early @ weights + base
    error = np.max(abs(forecast - minus[:, 3:]), axis=0)
    assert max(error[:2]) < 1e-9 and error[2] > 0.012
    # Use only the common ground read at 16 to correct the refund.
    h = panels[0]["hazard"]
    alpha = h / (5 * (1 - h))
    p0, p1 = panels[0]["sharp_at_0"]

    def G(x):
        return base[1] + x @ weights[:, 1]

    corrected = []
    inverse = []
    for source, opposite in ((plus, minus), (minus, plus)):
        y = fit(source[:11, :3])[0]
        other = opposite[:11, :3]
        A = fit(other)[1]
        b = other[1] - other[0] @ A
        g = (G(y @ A + b) - (1 - alpha) * G(y)) / alpha
        difference = G(y @ A + b) - G(y)
        if not inverse:
            design = np.column_stack([np.ones(N), G(y), difference])[FIT]
            coef = np.linalg.solve(design, plus[FIT, 5])
            constant, slope, cross = coef
            inferred_h = 5 * slope / (cross + 5 * slope)
            assert abs(inferred_h - h) < 1e-9
            assert abs(constant - p1) < 1e-9 and abs(slope - (p0 - p1)) < 1e-9
            # No angular data in this conversion from the ground and
            # first-excited tick probabilities to the exponential slope.
            beta = np.log(constant / (constant + slope))
            price = -np.log(constant + slope) / beta
            g0, g1 = np.array([constant + slope, constant]) * np.exp(beta / 2)
            decay = sqrt(g0 * g1) / (1 - sqrt((1 - g0) * (1 - g1)))
            inversion = dict(
                coefficients=np.round(coef, 8).tolist(),
                price_slope=round(float(beta), 8),
                price=round(float(price), 7),
                decay=round(decay, 8),
                condition=round(float(np.linalg.cond(design)), 3),
                hazard=round(float(inferred_h), 8),
                first_mark=np.round(inferred_h * np.array([1, 2, 2]) / 5, 8).tolist(),
            )
        learned = constant + slope * G(y) + cross * difference
        assert np.max(abs(learned - source[:, 5])) < 1e-9
        inverse.append({str(n): round(float(learned[n - 1]), 8) for n in HELD})
        ready = p1 + (p0 - p1) * g
        assert np.max(abs(ready - source[:, 5])) < 1e-9
        corrected.append({str(n): round(float(ready[n - 1]), 8) for n in HELD})
    return dict(
        weights=np.round(weights, 8).tolist(),
        offset=np.round(base, 8).tolist(),
        vacancy_held_16=np.round(forecast[15], 8).tolist(),
        refund_maximum_error=round(float(error[2]), 8),
        corrected_refund=corrected,
        inferred_exit=inversion,
        inferred_refund=inverse,
    )


def collect():
    if not __debug__:
        raise RuntimeError("Use assertions")
    panels = [panel(sign) for sign in (1, -1)]
    step = clock(panels)
    cross = cross_readout(panels)
    empirical = cross["inferred_exit"]
    assert abs(step["signed_step"] - empirical["price_slope"]) < 1e-8
    assert abs(step["attenuation"] - empirical["decay"]) < 1e-8
    assert abs(empirical["price"] - 3.5) < 1e-7
    assert abs(step["signed_step"] - 1 / 16) < 1e-9
    # Keep all primary probabilities. Round only derived numbers sensitive
    # to last-place differences in the inversion on different BLAS builds.
    for panel_data in panels:
        for name in ("map", "wave_coefficients", "complex_root"):
            panel_data[name] = np.round(panel_data[name], 8).tolist()
        for name in (
            "real_root",
            "modulus",
            "angle",
            "trace",
            "determinant",
            "fit_condition",
        ):
            panel_data[name] = round(
                panel_data[name], 8 if name != "fit_condition" else 3
            )
        for n, v in panel_data["held"].items():
            panel_data["held"][n] = np.round(v, 8).tolist()
    step = {k: round(v, 8) for k, v in step.items()}
    return dict(columns=list(COLUMNS), panels=panels, clock=step, cross_readout=cross)


def verify():
    d = collect()
    assert same(d, json.loads(OUT.read_text()))
    return d


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        OUT.write_text(json.dumps(collect(), indent=2) + "\n")
    elif sys.argv[1:]:
        raise SystemExit(
            "Use --write to refresh the receipt, or no arguments to verify."
        )
    else:
        print(verify()["clock"])
