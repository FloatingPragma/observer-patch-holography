"""Read travelling phase from return losses across two shared questions."""

from copy import deepcopy
from fractions import Fraction
from itertools import product
import json
from pathlib import Path
import sys

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.openwave.release import touch
from model.candidate_laws.duet.quantum.instrument import Branch, event, pair_branches
from model.candidate_laws.duet.receipts import same

OUT = Path(__file__).with_suffix(".json")
ARMS = ("near", "far")
SIGNS = (1, -1)
FIT = (0, 8, 16, 24)
LAST = 36
FACE = law.Opportunity("face", 5, 0)
F = 25 / 165
OFFER = 13 / 165
E = np.eye(5, dtype=complex)
ID = np.eye(4)


def launch(sign, arm):
    loads = np.ones(20, int)
    loads[0] += sign
    loads[[1, 4, 15, 16 if arm == "near" else 12]] -= sign
    initial = law.ExponentialRepair(loads, *law.graph())
    initial.reserve2[:] = 6
    initial.reserve2[[0, 6]] = 7
    initial.energy2 = initial.total()
    initial.hands[:] = E[4]
    initial.hands[0] = E[0]
    pulse = law.pulse(0, -sign * np.pi / 6)
    for work in range(3):
        sim = deepcopy(initial)
        rec, _ = sim.compare(event(sim, (0, 6), int(sign < 0)), Branch((0, 0, work, 4)))
        assert rec["outcome"] == "odd" and np.all(sim.reserve2 == 6)
        assert abs(sim.hands[0, 4]) > 1 - 1e-12
        assert abs(np.vdot(sim.hands[6], pulse[:, 0])) > 1 - 1e-12

    assert sim.actors(FACE) == (0, 1, 5, 6, 15)
    # At 6 only the return, the two/ four cancellations and a hold can act.
    # Check even the offers disjoint from 6. Equal loads may turn upper
    # hands but cannot change their common score.
    weights = {}
    for kind, count, bits, prior in zip(
        ("load", "face", "reserve"),
        (30, 12, 30),
        (2, 5, 2),
        law.OFFER_WEIGHTS,
        strict=True,
    ):
        for i, b in product(range(count), range(bits)):
            op = law.Opportunity(kind, i, b)
            sites = sim.actors(op)
            row = deepcopy(sim).apply(op)
            same_ledger = row["before"] == row["after"]
            if 6 not in sites:
                assert same_ledger and row["outcome"] != "odd"
                continue
            if row["outcome"] == "odd":
                assert sites == (0, 6)
                case = "hold" if same_ledger else "exit"
            elif row["outcome"] == "strict":
                assert sites in ((6, 15), (6, 16))
                case = "exit"
            else:
                assert same_ledger and row["outcome"] != "quiet"
                case = "face" if kind == "face" and i == 5 else "passive"
            weights[case] = weights.get(case, 0) + Fraction(str(prior)) / (count * bits)
    assert sum(weights.values()) == touch(sim, {6}) == Fraction(165, 1200)
    assert weights["face"] == Fraction(25, 1200) and weights["hold"] == Fraction(
        13, 1200
    )
    assert weights["exit"] == (5 if arm == "near" else 3) * weights["hold"]
    return sim


def operators(sim):
    """Terminal effect on the triplet, including approval and the specified offer."""
    arm = np.kron(E[:, :3], E[4, :, None])
    scores = np.zeros((6, 3, 3), complex)
    for bit in (0, 1):
        op = event(sim, (6, 15), bit)
        branches, row = pair_branches(sim, op)
        assert row["outcome"] == "strict"
        for k, a in branches.items():
            if k[:2] != (0, 0):
                continue
            m = a @ arm
            if k[-1] == 4:
                assert np.linalg.norm(m) < 1e-12
            else:
                scores[3 * bit + k[-1] % 3] += m.conj().T @ m
    return scores * OFFER


def turn(u, x):
    return u @ x @ u.conj().T


def matrix(sim, sign, arm, detector, variant="native", *, offset=0.0):
    """Both face answers marginalized. Sum all survivors of each interior length."""
    p, (r, w) = sim.readiness_amplitudes(sim.store_levels(6))
    eta = OFFER * p[4]
    exits = 5 if arm == "near" else 3
    hold = law.pulse(0, sign * np.pi / 6)[:3, :3]
    ready = np.outer(r[:3], r[:3].conj())
    wait = np.outer(w[:3], w[:3])
    boundary = ready + wait
    x = np.outer(sim.hands[6, :3], sim.hands[6, :3].conj()) * boundary
    # Controls change only interior ready events. Keep the detector fixed.
    if offset:
        assert variant == "native"
        ready[0, 1:] *= np.exp(1j * offset)
        ready[1:, 0] *= np.exp(-1j * offset)
    if variant == "frozen":
        ready = abs(ready)
    if variant == "erased":
        ready[0, 1:] = ready[1:, 0] = 0
    if variant == "reversed":
        ready = ready.conj()
    if variant == "wait_phase":
        wait = wait.astype(complex)
        wait[0, 1:] *= np.exp(0.03j)
        wait[1:, 0] *= np.exp(-0.03j)
    if variant == "shifted" and arm == "far":
        ready[0, 1:] *= np.exp(0.01j)
        ready[1:, 0] *= np.exp(-0.01j)
    out = []
    for _ in range(LAST + 1):
        out.append(F**2 * np.einsum("aij,ji->a", detector, boundary * x).real)
        active = ready * x
        x = (
            (1 - F) * wait * x
            + (1 - F - (exits + 1) * eta) * active
            + eta * turn(hold, active)
        )
    return np.array(out).T


def native(sim, sign, arm, data):
    """Exhaust the 6-answer classes at lengths zero and one via the sequential comparator."""
    p, _ = sim.readiness_amplitudes(sim.store_levels(6))

    # A face cannot pay. All remote replies give the same local filter
    # conditional on 6's reply. Use an all-ready peer word as representative.
    mask_index = sim.actors(FACE).index(6)

    def face(trial, answer):
        mask = [0] * 5
        mask[mask_index] = answer
        row, logs = trial.compare(FACE, Branch(mask))
        assert row["outcome"] in ("stable", "waiting")
        return F * logs[mask_index]["probabilities"][answer]

    def terminal(trial):
        values = np.zeros(6)
        for b, j in product(range(2), range(3)):
            # The strict outputs factor since the inputs are triplet
            # and upper. Use any positive work result on the other arm.
            _, logs = deepcopy(trial).compare(
                event(trial, (6, 15), b), Branch((0, 0, 2, j))
            )
            hit = OFFER * logs[0]["probabilities"][0] * logs[1]["probabilities"][0]
            tags = (
                hit * logs[3]["probabilities"][j] * np.array(logs[-1]["probabilities"])
            )
            values[3 * b : 3 * b + 3] += [tags[0] + tags[3], tags[1], tags[2]]
        return values

    total = np.zeros((6, 2))
    # Class probabilities conditional on the holder's answer. Include
    # the otherwise fatal 6-16 contact among far passive settings.
    extra = arm == "far"
    d = p[4]
    idle = 1 - F - 6 * OFFER
    cases = [
        (None, (), 1),
        (event(sim, (6, 15), 0), (1, 0), 1 - F),
        (event(sim, (6, 15), 0), (0, 1), idle + 6 * OFFER * (1 - d)),
        (event(sim, (0, 6), int(sign < 0)), (0, 0), OFFER * d),
    ]
    if extra:
        cases.append((event(sim, (6, 16), 0), (0, 0), 2 * OFFER * d))
    for first, last in product(range(2), repeat=2):
        for op, mask, weight in cases:
            trial = deepcopy(sim)
            probability = face(trial, first) * weight
            if op is not None:
                rec, logs = trial.compare(op, Branch(mask))
                assert rec["before"] == rec["after"]
                slot = trial.actors(op).index(6)
                probability *= logs[slot]["probabilities"][mask[slot]]
            probability *= face(trial, last)
            total[:, int(op is not None)] += probability * terminal(trial)
    np.testing.assert_allclose(total, data[:, :2], rtol=2e-12, atol=0)


def transfer(y):
    left = y[:4, FIT]
    right = y[:4, np.array(FIT) + 1]
    scale = np.linalg.norm(left, axis=0)
    sv = np.linalg.svd(left / scale, compute_uv=False)
    k = np.linalg.solve((left / scale).T, (right / scale).T).T
    return k, sv


def spectrum(delta):
    roots, basis = np.linalg.eig(delta)
    order = np.argsort(abs(roots))
    return roots[order], basis[:, order]


def recover(plus, minus, far):
    """Infer the filters from three matrices. No interior records or calibrated detector."""
    delta = far - plus
    roots, v = spectrum(delta)
    p, c, cc, q = roots
    assert abs(p.imag) + abs(q.imag) + abs(c - cc.conjugate()) < 1e-9
    assert 0 < p.real < q.real and abs(c.imag) > 1e-4
    coherence = abs(c) / np.sqrt(p.real * q.real)
    assert abs(coherence - 1) < 1e-8
    m = np.linalg.solve(delta.T, (plus - minus).T).T
    sine = np.max(abs(np.linalg.eigvals(m).imag))
    assert 0 < sine < 1
    np.testing.assert_allclose(m @ m @ m, -(sine**2) * m, atol=1e-8, rtol=0)

    def split(cosine):
        mean = ID + m @ m / (1 + cosine)
        z = np.linalg.solve(v, (plus + minus - mean @ delta) @ v) / 2
        residual = np.max(abs(z - np.diag(np.diag(z))))
        return residual, cosine, mean, np.diag(z)

    magnitude = np.sqrt(1 - sine**2)
    ok, bad = sorted([split(magnitude), split(-magnitude)], key=lambda row: row[0])
    error, cosine, mean, z = ok
    assert error < 1e-8 and bad[0] > 0.01
    # Mean hold population retention gives the absolute axis projection.
    keep = np.linalg.solve(v, mean @ v)[0, 0].real
    axis = -np.sqrt(1 - 2 * (1 - keep) / (1 - cosine))  # ground overlap below one half
    sin_phase = np.trace(plus - minus) / (-2 * axis * sine * abs(c))
    assert abs(abs(sin_phase) - abs(c.imag) / abs(c)) < 1e-8
    angle = np.arctan2(sin_phase, c.real / abs(c))
    # The geometric-mean condition for the wait roots is linear because
    # the ready roots already obey it.
    u, w, _, t = z
    denominator = 2 * (w * c.conjugate()).real - u * q - t * p
    assert abs(denominator) > 1e-4
    b = ((abs(w) ** 2 - u * t) / denominator).real
    wait = z - b * roots
    # Recover the face probability and number of competing active
    # settings from the intercept and slope, withholding the lottery.
    count = 2 * ((u - t) / (q - p)).real
    interior = u.real + count * p.real / 2
    eta = interior / (2 * b + count)
    prob = roots[[0, 3]].real / (2 * eta)
    np.testing.assert_allclose(wait[[0, 3]], interior * (1 - prob), rtol=0, atol=1e-8)
    assert 0 < prob[0] < prob[1] < 1 and 0 < eta < OFFER
    values = dict(
        angle=angle,
        coherence=coherence,
        axis=axis,
        turn=np.arctan2(sine, cosine),
        real_roots=[p.real, q.real],
        complex_root=[c.real, abs(c.imag)],
        wait_angle=abs(np.angle(wait[1])),
        p0=prob[0],
        p1=prob[1],
        slope=np.log(prob[1] / prob[0]),
        face=1 - interior,
        competing=count,
        eta=eta,
        upper=eta / OFFER,
        wait_denominator=abs(denominator),
        other_turn_residual=bad[0],
    )
    wait_map = ((plus + minus - mean @ delta) / 2 - b * delta) / interior
    return values, wait_map


def forecast(data):
    """Fit three panels only. Use the near double to calibrate two extra scores."""
    plus = data[1, "near"]
    first = plus[:4, FIT]
    scales = np.linalg.norm(first, axis=0)
    output = np.linalg.solve((first / scales).T, (plus[:, FIT] / scales).T).T
    keys = [(1, "near"), (1, "far"), (-1, "near")]
    k = {key: transfer(data[key])[0] for key in keys}
    delta = k[1, "far"] - k[1, "near"]
    k[-1, "far"] = k[-1, "near"] + delta
    y = {}
    for key, step in k.items():
        v = data[key[0], "near"][:4, 0]
        columns = [output @ v]
        for _ in range(LAST):
            v = step @ v
            columns.append(output @ v)
        y[key] = np.array(columns).T
    return y


def name(key):
    return ("double" if key[0] == 1 else "vacancy") + "_" + key[1]


def numbers(d):
    return {k: np.round(v, 7).tolist() for k, v in d.items()}


def clocks(predicted, plus, minus, far, inverse, wait):
    """Predict independent clock totals with no measured times or interior answers."""
    delta = far - plus
    # Undo the terminal admission by summing all tags of one strict setting.
    trace = np.linalg.solve(delta.T, np.array([2.0, 2.0, 2.0, 0.0]))
    eta, f, d = (inverse[key] for key in ("eta", "face", "upper"))
    ready = delta / (2 * eta)
    boundary = ready + wait
    np.testing.assert_allclose(trace @ boundary, trace, rtol=0, atol=1e-8)
    held = {}
    for sign in SIGNS:
        origin = predicted[sign, "near"][:4, 0]
        np.testing.assert_allclose(trace @ origin, f**2, rtol=0, atol=1e-10)
        x = origin / f**2
        opening = np.linalg.solve(boundary, x)
        groups = {"all": x, "ready": ready @ opening, "wait": wait @ opening}
        panels = {}
        for arm in ARMS:
            drop = 2 if arm == "near" else 0
            k = (plus if sign > 0 else minus) + (delta if not drop else 0)
            assert max(abs(np.linalg.eigvals(k))) < 1
            g = np.linalg.inv(ID - k)
            # Only the hold, refund and cancellation offers change the
            # transition relative to a passive question.
            corrections = {
                0: k - (1 - f) * boundary + (2 + drop) * eta * ready,
                15: -2 * eta * ready,
            }
            cohorts = {}
            for label, initial in groups.items():
                total = trace @ initial
                live = g @ initial
                mass = trace @ live
                hit = eta * (trace @ ready @ live)
                outcomes = np.array([f * mass, hit, 2 * hit, drop * hit]) / total
                assert abs(outcomes.sum() - 1) < 1e-8
                left = trace @ g / mass
                q6 = left @ k @ live
                t6 = left @ (k - (1 - f) * wait) @ live
                peers = (0, 1, 5, 15)
                q = {6: q6}
                marks = {6: t6}
                shared, peers_ready, incidence, ratios = [], [], [], []
                for j in peers:
                    # The following incidence and disjoint opportunity weights
                    # are supplied by the proposal geometry.
                    h = 55 / 165 if j in (0, 15) else 0.0
                    correction = corrections.get(j, 0.0)
                    linked = left @ (h * boundary + correction) @ live
                    both = left @ (d * h * boundary + correction) @ live
                    outside = (1 - h - f) * (q6 + 1)
                    q[j] = linked + outside
                    marks[j] = both + d * outside
                    shared.append(linked)
                    peers_ready.append(both)
                    incidence.append(h + f)
                    ratios.append((q[j] - linked) / (q6 + 1) + h + f)
                cohorts[label] = numbers(
                    dict(
                        weight=total,
                        outcomes=outcomes,
                        end_ready=(trace @ ready @ live) / mass,
                        questions=[q[j] for j in sorted(q)],
                        ticks=[marks[j] for j in sorted(q)],
                        shared=shared,
                        shared_ticks=peers_ready,
                        incidence=incidence,
                        relative=ratios,
                    )
                )
            panels[arm] = cohorts
        held[str(sign)] = panels
    return held


def check_tables(data):
    predicted = forecast(data)
    k, statistics = {}, {}
    for key, y in data.items():
        np.testing.assert_allclose(predicted[key], y, rtol=1e-8, atol=0)
        step, sv = transfer(y)
        assert sv[-1] > 6e-5
        k[key] = step
        statistics[name(key)] = dict(
            singular=sv.round(9).tolist(),
            condition=round(float(sv[0] / sv[-1]), 2),
            minimum=float(y.min()),
        )
    plus, minus = k[1, "near"], k[-1, "near"]
    far = k[1, "far"]
    np.testing.assert_allclose(far - plus, k[-1, "far"] - minus, rtol=0, atol=1e-9)
    inverse, wait_map = recover(plus, minus, far)
    panels = clocks(predicted, plus, minus, far, inverse, wait_map)
    for s in SIGNS:
        a, b = k[s, "near"], k[s, "far"]
        difference = np.linalg.norm(a @ b - b @ a) / np.linalg.norm(a @ b)
        assert difference > 1e-3
        statistics[name((s, "near"))]["commutator"] = round(float(difference), 8)

    # Deterministic precision example on the same data, not a sampling bound.
    def short(y):
        return np.array([[float(f"{v:.6g}") for v in row] for row in y])

    delta = transfer(short(data[1, "far"]))[0] - transfer(short(data[1, "near"]))[0]
    angle = max(abs(np.angle(np.linalg.eigvals(delta))))
    assert abs(angle - inverse["angle"]) > 0.01
    return dict(
        diagnostic=statistics,
        panels=panels,
        inverse=numbers(inverse),
        six_digits_angle=round(float(angle), 5),
        held_vacancy_far={
            str(n): predicted[-1, "far"][:, n].tolist() for n in (2, 12, 36)
        },
    )


def controls(samples, data):
    result = {}
    for variant in ("frozen", "reversed", "erased", "shifted", "wait_phase"):
        k = {}
        changes = {}
        for key, (sim, detector) in samples.items():
            alt = matrix(sim, *key, detector, variant)
            change = np.max(abs(alt - data[key]))
            changes[name(key)] = float(change)
            if variant == "erased":
                y = alt[:4, FIT]
                assert (
                    np.linalg.matrix_rank(y / np.linalg.norm(y, axis=0), tol=1e-10) == 3
                )
            else:
                k[key], sv = transfer(alt)
                assert sv[-1] > 1e-7
                np.testing.assert_allclose(
                    k[key] @ alt[:4, :-1], alt[:4, 1:], atol=0, rtol=1e-8
                )
        result[variant] = dict(largest_absolute_change=changes)
        if variant == "erased":
            result[variant]["rank"] = 3
            continue
        plus, minus, far = k[1, "near"], k[-1, "near"], k[1, "far"]
        if variant == "reversed":
            angle = recover(plus, minus, far)[0]["angle"]
            assert abs(angle + law.BETA) < 1e-8
            result[variant]["angle"] = round(float(angle), 7)
        elif variant == "wait_phase":
            alt, _ = recover(plus, minus, far)
            assert abs(alt["wait_angle"] - 0.03) < 1e-8
            assert abs(alt["angle"] - law.BETA) < 1e-8
            result[variant]["wait_angle"] = round(float(alt["wait_angle"]), 7)
        elif variant == "frozen":
            roots = np.linalg.eigvals(far - plus)
            assert np.all(roots.real > 0) and np.max(abs(roots.imag)) < 1e-8
            result[variant]["roots"] = np.sort(roots.real).round(7).tolist()
        elif variant == "shifted":
            error = np.max(abs((far - plus) - (k[-1, "far"] - minus)))
            assert error > 5e-4
            result[variant]["contrast_mismatch"] = round(float(error), 8)
    return result


def collect():
    if not __debug__:
        raise RuntimeError("Use assertions")
    samples, data = {}, {}
    for key in product(SIGNS, ARMS):
        sim = launch(*key)
        detector = operators(sim)
        samples[key] = sim, detector
        data[key] = matrix(sim, *key, detector)
        native(sim, *key, data[key])
    result = check_tables(data)
    p, _ = sim.readiness_amplitudes(sim.store_levels(6))
    inferred = result["inverse"]
    np.testing.assert_allclose(
        [
            inferred[key]
            for key in (
                "angle",
                "slope",
                "wait_angle",
                "p0",
                "p1",
                "upper",
                "turn",
                "axis",
                "face",
                "competing",
            )
        ],
        [law.BETA, law.BETA, 0, p[0], p[1], p[4], np.pi / 6, -1 / 5, F, 6],
        atol=6e-8,
        rtol=0,
    )
    return dict(
        fit=list(FIT),
        **result,
        controls=controls(samples, data),
        scores={name(k): y.tolist() for k, y in data.items()},
    )


def verify():
    data = collect()
    old = json.loads(OUT.read_text())
    assert same(data, old)
    # An absolute tolerance alone would swallow some of the rarest events.
    for key, y in data["scores"].items():
        np.testing.assert_allclose(y, old["scores"][key], atol=0, rtol=1e-10)
    matched = check_tables(
        {k: np.array(old["scores"][name(k)]) for k in product(SIGNS, ARMS)}
    )
    assert same(matched["inverse"], data["inverse"])
    return data


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        OUT.write_text(json.dumps(collect(), indent=2) + "\n")
    else:
        print(verify()["inverse"])
