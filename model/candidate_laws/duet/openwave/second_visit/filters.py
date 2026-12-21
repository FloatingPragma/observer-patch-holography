"""Compare one ready answer and one wait before and after an unsteered refund."""

from copy import deepcopy
import json
from pathlib import Path
import sys

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.openwave.collective_modes import triplet
from model.candidate_laws.duet.openwave.release import touch
from model.candidate_laws.duet.quantum.instrument import Branch, event
from model.candidate_laws.duet.receipts import same


OUT = Path(__file__).with_suffix(".json")
MARKS = (0, 16, 32, 48, 9)
HOLDS = 3
IDENTITY = np.eye(3)
OFFER = law.OFFER_WEIGHTS[0] / 60
PAY = law.OFFER_WEIGHTS[2] / 60


def filters(sim, home):
    p, (r, w) = sim.readiness_amplitudes(sim.store_levels(home))
    return p, np.diag(r[:3]), np.diag(w[:3])


def move(g, x):
    return g @ x @ g.conj().T


def columns(sim, sign, refund):
    """Ages at 6. Keep the number of actual holds until the refund tag is read."""
    p, r, w = filters(sim, 6)
    eta = OFFER / float(touch(sim, {6})) * p[4]
    d = np.outer(r.diagonal(), r.diagonal().conj()) / (
        1 - np.outer(w.diagonal(), w.diagonal())
    )
    turn = law.pulse(0, -sign * np.pi / 6)
    u = turn[:3, :3]
    h = u.conj().T
    # Tracker of the upper hand at the waiting 0. The refund reverses its last turn.
    tag = [
        abs(np.linalg.matrix_power(turn, k - 1)[4, 4]) ** 2
        for k in range(max(MARKS) + 1)
    ]
    x = [np.outer(u[:, 0], u[:, 0].conj())]
    first, second = {}, {}
    for n in range(max(MARKS) + 1):
        if n in MARKS:
            first[n] = sum(x)
            before = sum(tag[k] * block for k, block in enumerate(x))
            second[n] = eta * move(u, d * before)
            assert abs(np.trace(first[n]) - (1 - 5 * eta) ** n) < 1e-13
        tmp = [np.zeros_like(x[0]) for _ in range(len(x) + 1)]
        for k, block in enumerate(x):
            tmp[k] += (1 - 6 * eta) * (d * block)
            tmp[k + 1] += eta * move(h, d * block)
        x = tmp
    after = deepcopy(sim)
    row = after.apply(refund)
    assert row["outcome"] == "odd" and row["after"]["reserve2"] == [7, 7]
    assert not after.electric.any()
    return (
        after,
        np.array([first[k] for k in MARKS]),
        np.array([second[k] for k in MARKS]),
    )


def effects(sim, launch, after, sign):
    # At 6 select a strict exit to 15 and classify the phase after summing work.
    p, r, _ = filters(sim, 6)
    a, b, c = triplet.effects(sim, launch)[0][:3]
    eta = OFFER / float(touch(sim, {6})) * p[4]
    early = eta * move(r.conj().T, np.array([a, b, IDENTITY - a - b, c]))

    # At 0 accept the specified shared settings in both journals. No unseen
    # question touching either participant can precede the price/load change.
    q, rr, _ = filters(after, 0)
    pair = float(touch(after, {0, 6}))
    load, pay = OFFER / pair * q[4], PAY / pair * q[4]
    u = triplet.launch_turn(sign)
    hold = u.conj().T @ rr
    stop = np.diag(1 - p[:3])
    debit = pay * move(rr.conj().T, stop)
    depart = load * move((u @ rr).conj().T, stop)
    repeated = np.linalg.matrix_power(hold, HOLDS)
    direct = np.array([debit, depart])
    late = np.concatenate([direct, load**HOLDS * move(repeated.conj().T, direct)])
    return early, late


def tables(sim, home, incoming, rows, launch, word_phase=(0.0, 0.0)):
    p, r, w = filters(sim, home)
    focus = {6} if home == 6 else {0, 6}
    extra = OFFER / float(touch(sim, focus)) * (1 - p[4])
    r[0, 0] *= np.exp(1j * word_phase[0])
    w = w.astype(complex)
    w[0, 0] *= np.exp(1j * word_phase[1])
    out = []
    for op in (IDENTITY, r, w, r @ w):
        z = move(op, incoming)
        out.append(np.einsum("aij,bji->ab", rows, z).real)
    return launch * np.array(out) * np.array([1, extra, extra, extra**2])[:, None, None]


def normalize(data):
    z = data[0]
    first = data / np.linalg.norm(z, axis=0)
    return first / np.linalg.norm(first[0, :, :4], axis=1)[None, :, None]


def raw(sign):
    sim, op, launch, _ = triplet.start(sign, both=True)
    refund = event(sim, (0, 6), 1 - op.choice)
    after, x, y = columns(sim, sign, refund)
    a, b = effects(sim, op, after, sign)
    return (sim, 6, x, a, launch), (after, 0, y, b, launch)


def read(data):
    """Only terminal frequencies enter the fit. Withhold last age and two insertions."""
    assert np.all(data > 0)
    z, yes, no, both = normalize(data)
    sv = np.linalg.svd(z[:, :4], compute_uv=False)
    assert sv[-1] > 1e-5
    a, b = [np.linalg.solve(z[:, :4].T, panel[:, :4].T).T for panel in (yes, no)]
    for forecast, target in [
        (a @ z, yes),
        (b @ z, no),
        (a @ b @ z, both),
        (b @ a @ z, both),
    ]:
        np.testing.assert_allclose(forecast, target, rtol=1e-8, atol=0)

    def roots(op):
        eig = sorted(np.linalg.eigvals(op), key=abs)
        scale = abs(eig[-1])
        assert abs(eig[0].imag) + abs(eig[-1].imag) < 1e-8 * scale
        lo, hi = float(eig[0].real), float(eig[-1].real)
        assert 0 < lo < hi
        np.testing.assert_allclose(
            np.abs(eig[1:3]), np.sqrt(lo * hi), rtol=1e-8, atol=0
        )
        return lo, hi, float(max(abs(np.angle(eig[1:3]))))

    low, high, angle = roots(a)
    small, large, wait = roots(b)
    p = (1 - small / large) / (high / low - small / large)
    q = high / low * p
    assert 0 < p < q < 1
    return dict(
        p0=p,
        p1=q,
        angle=angle,
        wait=wait,
        slope=float(np.log(q / p)),
        singular=sv.tolist(),
        condition=float(sv[0] / sv[-1]),
    )


def score(args):
    sim, home, incoming, rows, _ = args
    data = tables(*args)
    result = read(data)
    p, r, _ = filters(sim, home)
    angle = np.angle(r[0, 0] / r[1, 1])
    np.testing.assert_allclose(
        [result[k] for k in ("p0", "p1", "angle", "wait", "slope")],
        [*p[:2], angle, 0, angle],
        rtol=0,
        atol=1e-8,
    )
    # Unknown positive retention factors on the two insertions, and stable
    # per-column and per-row losses, preserve the inferred angle and rates.
    loss = np.array([1, 0.4, 0.7, 0.28])[:, None, None]
    altered = read(
        data * loss * np.linspace(0.5, 0.9, 4)[:, None] * np.linspace(0.3, 1, 5)
    )
    for key in ("p0", "p1", "angle", "wait"):
        assert abs(altered[key] - result[key]) < 1e-8
    # Change just the inserted wait. Same readiness probabilities.
    drift = tables(*args, word_phase=(0.0, angle))
    alternative = read(drift)
    assert abs(alternative["wait"] - angle) < 1e-8
    assert abs(alternative["p0"] - p[0]) < 1e-8
    result["max_relative_wait_change"] = float(np.max(abs(drift[2] / data[2] - 1)))
    assert result["max_relative_wait_change"] > 1e-4
    if home == 0:
        faster = read(tables(*args, word_phase=(angle / 6, 0.0)))
        assert abs(faster["angle"] - 7 * angle / 6) < 1e-8
        assert abs(faster["p0"] - p[0]) < 1e-8
        # Erasure at the refund wipes the two cross components of all inputs.
        erased = incoming.copy()
        erased[:, 0, 1:] = erased[:, 1:, 0] = 0
        collapse = np.einsum("aij,bji->ab", rows, erased).real
        assert (
            np.linalg.matrix_rank(
                collapse / np.linalg.norm(collapse, axis=0), tol=1e-10
            )
            == 2
        )
        result["reserve_control"] = faster["angle"]
    result["every_question_control"] = alternative["wait"]
    # Archive all absolute joint hits, including the held column and sequence.
    sv = result.pop("singular")
    out = {k: round(v, 7) for k, v in result.items()}
    out["condition"] = round(result["condition"], 2)
    out["singular"] = [round(v, 9) for v in sv]
    out["frequency_range"] = [float(data.min()), float(data.max())]
    out["tables"] = data.tolist()
    return out


def native(args, current, sign):
    """Check all rows and insertion words on a specific positive input branch."""
    sim, home, _, rows, _ = args
    ray = current.hands[home, :3]
    assert abs(np.linalg.norm(ray) - 1) < 1e-12
    expected = tables(sim, home, np.outer(ray, ray.conj())[None], rows, 1)
    sites = {6} if home == 6 else {0, 6}
    setting = OFFER / float(touch(sim, sites))
    pair = (6, 15) if home == 6 else (0, 6)

    def compare(trial, op, answers):
        _, logs = trial.compare(op, Branch(answers))
        return float(np.prod([q["probabilities"][i] for q, i in zip(logs, answers)]))

    for j, word in enumerate(("", "R", "W", "WR")):
        trial, prefix = deepcopy(current), 1.0
        for letter in word:
            prefix *= setting * compare(
                trial, event(trial, pair, 0), (int(letter == "W"), 1)
            )
        if home == 6:
            rows = []
            for bit in (0, 1):
                tags = np.zeros(5)
                # The outgoing arms factor. Marginalize the receiver's work
                # while using one nonzero work answer on the other arm.
                for work in range(3):
                    _, logs = deepcopy(trial).compare(
                        event(trial, pair, bit), Branch((0, 0, 2, work))
                    )
                    hit = logs[0]["probabilities"][0] * logs[1]["probabilities"][0]
                    tags += (
                        hit
                        * logs[3]["probabilities"][work]
                        * np.array(logs[-1]["probabilities"])
                    )
                rows.append(tags[0] + tags[3])
                if bit == 0:
                    rows.extend([tags[1], tags[2]])
            actual = prefix * setting * np.array(rows)
        else:
            actual = []
            for nh in (0, HOLDS):
                pre = deepcopy(trial)
                weight = prefix
                for _ in range(nh):
                    weight *= setting * compare(
                        pre, event(pre, pair, int(sign > 0)), (0, 0)
                    )
                for mover in (False, True):
                    end = deepcopy(pre)
                    stop = (
                        event(pre, pair, int(sign < 0))
                        if mover
                        else event(pre, pair, 0, "reserve")
                    )
                    paid = weight * setting * compare(end, stop, (0, 0))
                    if not mover:
                        paid *= PAY / OFFER
                    # On a move the two readouts of the new single at 0
                    # have been marginalized. They leave the sign at 6 alone.
                    holder = 6 if mover else 0
                    assert end.load[holder] == 1 + sign and end.reserve2[holder] == 6
                    _, logs = end.compare(event(end, pair, 0), Branch((1, 1)))
                    actual.append(paid * logs[int(mover)]["probabilities"][1])
        np.testing.assert_allclose(actual, expected[j, :, 0], rtol=2e-11, atol=0)


def refund_tags(sim, sign):
    """Compare the refund tag against direct histories of up to three holds."""
    cur = deepcopy(sim)
    pulse = law.pulse(0, -sign * np.pi / 6)
    for h in range(4):
        prob = 0.0
        for k in range(3):
            returned = deepcopy(cur)
            record, logs = returned.compare(
                event(cur, (0, 6), int(sign > 0)), Branch((0, 0, k, 4))
            )
            prob += logs[2]["probabilities"][k] * logs[3]["probabilities"][4]
            assert record["outcome"] == "odd"
        assert abs(prob - abs(np.linalg.matrix_power(pulse, h - 1)[4, 4]) ** 2) < 1e-12
        if h == 3:
            return returned
        cur.compare(event(cur, (0, 6), int(sign < 0)), Branch((0, 0)))


def collect():
    if not __debug__:
        raise RuntimeError("Use assertions")
    results = {"preceding_marks": list(MARKS), "holds": HOLDS}
    for sign in (1, -1):
        early, late = raw(sign)
        sim = early[0]
        native(early, sim, sign)
        native(late, refund_tags(sim, sign), sign)
        records = {str(args[1]): score(args) for args in (early, late)}
        assert abs(records["6"]["p0"] - records["0"]["p0"]) > 0.02
        assert records["6"]["angle"] == records["0"]["angle"]
        results[str(sign)] = records
    return results


def verify():
    data = collect()
    saved = json.loads(OUT.read_text())
    assert same(data, saved)
    # An absolute tolerance would not distinguish the smallest joint hits.
    for sign in ("1", "-1"):
        for home in ("6", "0"):
            rows = np.array(saved[sign][home]["tables"])
            np.testing.assert_allclose(
                data[sign][home]["tables"], rows, rtol=1e-10, atol=0
            )
            assert abs(read(rows)["angle"] - data[sign][home]["angle"]) < 1e-8
    return data


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        OUT.write_text(json.dumps(collect(), indent=2) + "\n")
    else:
        print(verify()["1"]["0"]["angle"])
