"""Two free beats in one Duet stop, using only the approved count as age."""

from functools import lru_cache
from itertools import product
import json
from math import pi

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.openwave import current
from model.candidate_laws.duet.quantum.instrument import Branch, event

LEVELS = [0, 1, 3]
STRIDE = 5
BINS = [1 + i + STRIDE * j for j in range(5) for i in range(2)]
HOLD = [3, 4, 5, 10, 15, 20, 25, 30, 41]


def matrices(read, high):
    """Use only conditional phase frequencies by K and terminal setting."""

    def row(k):
        if high:
            return read[k][:, 0] - read[k][:, 3]
        return read[k + STRIDE][:, 1] - read[k][:, 1]

    size = 4 if high else 2
    return [
        np.vstack(
            [
                np.stack(
                    [row(1 + shift + STRIDE * (i + j)) for j in range(size)], axis=1
                )
                for i in range(size // 2)
            ]
        )
        for shift in (0, 1)
    ]


def spectrum(read):
    z = []
    for high in (False, True):
        h, t = matrices(read, high)
        poles = np.linalg.eigvals(np.linalg.solve(h, t))
        assert np.sum(poles.imag > 0) == len(h) // 2
        z.extend(poles[poles.imag > 0])
    return np.array(sorted(z, key=abs, reverse=True))


def forecast(read, poles, target):
    """Fit all five tag frequencies at seven ages, then withhold other ages."""

    def design(k):
        v = poles**k
        return np.r_[1, v.real, v.imag]

    x = np.array([design(k) for k in BINS[::2] + BINS[1:4:2]])
    y = np.array([read[k].ravel() for k in BINS[::2] + BINS[1:4:2]])
    return (np.array([design(k) for k in target]) @ np.linalg.solve(x, y)).reshape(
        -1, 2, 5
    )


def calibrated(before, after):
    """A separate reader. No phase frequencies by age enter."""
    end = np.array([2 * after[0] - after[4], after[1], after[4]])
    initial = end * (before / after[4])
    gap = np.log(end[:, None] / end[None, :])
    price = 2 * np.log(before / after[4])
    assert abs(after[0] - after[3]) < 1e-13 and abs(after[1] - after[2]) < 1e-13
    assert abs(before - initial[-1]) < 1e-13
    return price, initial, gap


def kernel(p, ready, wait):
    """Off-diagonal multiplier for a full run through one approval."""
    a = np.sqrt(np.outer(p, p))
    b = np.sqrt(np.outer(1 - p, 1 - p))
    return a * np.exp(1j * ready) / (1 - b * np.exp(1j * wait))


def open_pair(sign):
    loads = np.ones(20, int)
    loads[0], loads[4] = 1 + sign, 1 - sign
    sim = law.ExponentialRepair(loads, *law.graph())
    sim.reserve2.fill(6)
    sim.energy2 = sim.total()
    sim.hands[1:] = np.eye(5)[4]
    sim.check()
    sim.budget_check()
    return sim


def native():
    """Check the opening geometry, all final tags and an intervening wait."""
    sim = open_pair(1)
    assert np.array_equal(sim.mesh.pair[4], [0, 4]) and sim.mesh.port[4] == 5
    assert sum(0 in t for t in sim.face_homes) == 3
    weights = law.OFFER_WEIGHTS
    assert np.allclose(weights, (0.65, 0.25, 0.1))
    for i, pair in enumerate(sim.mesh.pair):
        if 0 not in pair and 4 not in pair:
            continue
        assert (min(min(sim.load_branch(i, b)[3:]) for b in (0, 1)) >= 6) == (i == 4)
    p, (r, w) = sim.readiness_amplitudes(sim.store_levels(0))
    p, r, w = [x[LEVELS] for x in (p, r, w)]

    def ask(sim, edge, b, branch):
        row, replies = sim.compare(event(sim, edge, b), Branch(branch))
        return row, replies

    post = np.zeros(5)
    for sign, b, tag in product((-1, 1), (0, 1), range(5)):
        sim = open_pair(sign)
        row, replies = ask(sim, (0, 4), b, (0, 0, 1, 1, 4, tag))
        assert row["outcome"] == "strict" and row["after"]["reserve2"] == [7, 7]
        assert np.all(sim.load == 1) and np.max(abs(sim.cycles.T @ sim.electric)) <= 2
        assert replies[-1]["home"] == 4 and replies[-1]["answer"] == tag
        before = replies[1]["probabilities"][0]
        _, follow = ask(sim, (0, 4), b, (1, 1))
        rate = follow[1]["probabilities"][0]
        if post[tag] != 0:
            assert abs(post[tag] - rate) < 1e-13
        post[tag] = rate

    # Independent check with explicit native contacts and work marginal.
    for k, waits, b, sign in product((1, 2, 6), (0, 1), (0, 1), (-1, 1)):
        ray = law.OPENING[LEVELS] * r**k * w**waits
        density = ray.conj()[:, None] * ray[None, :]
        expected = detector(density / np.vdot(ray, ray).real)[b]
        seen = np.zeros(5)
        for work in range(3):
            sim = open_pair(sign)
            for i in range(k - 1 + waits):
                mask = (int(i < waits), 0)
                row, _ = ask(sim, (0, 1), 0, mask)
                assert row["outcome"] == (
                    "waiting" if mask[0] else "insufficient_reserve"
                )
            row, replies = ask(sim, (0, 4), b, (0, 0, 1, work, 4))
            assert row["outcome"] == "strict" and replies[3]["home"] == 4
            seen += replies[3]["probabilities"][work] * np.array(
                replies[-1]["probabilities"]
            )
        np.testing.assert_allclose(seen, expected, atol=2e-13, rtol=0)
    return before, post, p, r


@lru_cache(None)
def effects():
    responses = []
    for direction in (-1, 1):
        turn = law.pulse(5, direction * pi / 6) @ np.diag([1, 1, 1, -1, -1])
        pieces = []
        for work in law.LEVELS:
            meter = (1 - law.STRENGTH) / 3 + law.STRENGTH * (law.GROUP == work)
            pieces.append(
                (law.basis(4).conj().T @ np.diag(np.sqrt(meter)) @ turn)[:, LEVELS]
            )
        a = np.asarray(pieces)
        responses.append(np.einsum("wti,wtj->tij", a.conj(), a))
    return np.asarray(responses)


def detector(density):
    y = np.einsum("btij,ij->bt", effects(), density)
    assert np.max(abs(y.imag)) < 1e-13 and np.min(y.real) >= -1e-13
    np.testing.assert_allclose(y.real.sum(axis=1), 1, rtol=0, atol=2e-13)
    return y.real


def data(z):
    source = law.OPENING[LEVELS]
    state = source.conj()[:, None] * source[None, :]
    return {k: detector(state * z**k) for k in BINS + HOLD}


def ranks(table):
    """Enclose both Hankel determinants with the analytic native port matrices."""
    turns, source, _, _ = current.frame()
    iv = source[0].ctx
    gamma = (3 + iv.sqrt(5)) / 2
    p = [iv.exp((s - 3) / 16) for s in (0, 1, gamma)]
    z = np.empty((3, 3), dtype=object)
    for i, j in product(range(3), repeat=2):
        a = iv.sqrt(p[i] * p[j])
        b = iv.sqrt((1 - p[i]) * (1 - p[j]))
        z[i, j] = a * iv.exp(iv.mpc(0, iv.log(p[i] / p[j]))) / (1 - b)
    eta = (2 * iv.sqrt(22) + 2) / 15
    records = {}
    for k in BINS:
        s = np.zeros((2, 5), dtype=object)
        power = z**k
        for bit in range(2):
            a = (turns[5, 2 * bit - 1] @ np.diag(source) @ np.diag([1, 1, 1, -1, -1]))[
                :, LEVELS
            ]
            # Tag 1 lies in the sharp triplet. The code 0 minus 3 selects
            # the 0/3 interference, weakened by the unread work detector.
            for i, j in product(range(3), repeat=2):
                low = a[1, i].real - iv.mpc(0, 1) * a[1, i].imag
                base = a[0, i].real - iv.mpc(0, 1) * a[0, i].imag
                s[bit, 1] += (low * a[1, j] * power[i, j]).real
                s[bit, 0] += 2 * eta * (base * a[3, j] * power[i, j]).real
        records[k] = s
        np.testing.assert_allclose(
            np.vectorize(current.midpoint)(s[:, :2]),
            np.array([table[k][:, 0] - table[k][:, 3], table[k][:, 1]]).T,
            atol=1e-13,
            rtol=0,
        )
    for high in (False, True):
        h, _ = matrices(records, high)
        inv = np.vectorize(iv.mpf, otypes=[object])(
            np.linalg.inv(matrices(table, high)[0])
        )
        err = np.eye(len(h)) - inv @ h
        assert all(sum(abs(x) for x in row) < iv.mpf("1e-8") for row in err)


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    before, after, p, r = native()
    price, initial, gap = calibrated(before, after)
    np.testing.assert_allclose(initial, p, rtol=0, atol=1e-13)
    h = 26 / 165 * before
    unit = r / abs(r)
    z = unit.conj()[:, None] * unit[None, :] * kernel(p, 0, 0)
    book = data(z)
    read = {k: book[k] for k in BINS}
    ranks(read)
    observed = spectrum(read)
    pairs = ([0, 1, 0], [1, 2, 2])
    predicted = kernel(initial, gap, 0)[pairs].conj()
    np.testing.assert_allclose(observed, predicted, atol=2e-11, rtol=0)
    held = forecast(read, observed, HOLD)
    err = float(np.max(abs(held - [book[k] for k in HOLD])))
    assert err < 1e-8
    # Control on the same detector and admissions, counting every question.
    alternative = kernel(p, gap, gap)
    alt = spectrum(data(alternative))
    np.testing.assert_allclose(alt, alternative[pairs].conj(), atol=2e-11, rtol=0)
    assert np.all(abs(alt) < abs(observed) - 1e-4)
    return dict(
        approval_before=before,
        approval_after=after.tolist(),
        price=float(price),
        stop=h,
        min_bin_per_setting=h * (1 - h) ** (max(BINS) - 1) / 2,
        gap=np.angle(observed).tolist(),
        modulus=abs(observed).tolist(),
        all_questions=dict(gap=np.angle(alt).tolist(), modulus=abs(alt).tolist()),
        held_max_error=err,
        held_20=book[20].tolist(),
        control_20=data(alternative)[20].tolist(),
    )


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
