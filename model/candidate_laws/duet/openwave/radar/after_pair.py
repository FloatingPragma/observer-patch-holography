"""Can observers recover the opposition after both endpoint tags are hidden?"""

from copy import deepcopy
from fractions import Fraction
from itertools import product
import json

from flint import arb, ctx
import numpy as np

from ... import candidate as law
from ...quantum.instrument import Branch, event
from . import joint_sign, tetrahedron

PAIRS = ((0, 4), (1, 5))
TICKS = 6144


def race(sim):
    """First touches of either pair. No simultaneity convention for disjoint lists."""
    mass = np.zeros(4, dtype=int)
    weight = {"load": 13, "reserve": 2, "face": 5}
    assert np.allclose(law.OFFER_WEIGHTS, [0.65, 0.25, 0.10])
    for kind, w in weight.items():
        count = 5 if kind == "face" else 2
        for i in range(60 // count):
            participants = set(sim.actors(law.Opportunity(kind, i, 0)))
            mask = sum(
                (1 << k)
                for k, pair in enumerate(PAIRS)
                if participants.intersection(pair)
            )
            mass[mask] += w * count
    assert mass.sum() == 1200 and mass[1] + mass[3] == mass[2] + mass[3] == 250
    return mass.tolist(), Fraction(2 * 2 * 2, int(1200 - mass[0]) * 250)


def ready_and_paid(sim, pair, tag):
    """Sum native answers after projection onto the retained phase branch."""
    h, j = pair
    op = event(sim, pair, 0, "reserve")
    assert list(sim.reserve2[[h, j]]) == [17, 17]
    total = np.zeros(3)
    for bits in product(range(2), repeat=2):
        child = deepcopy(sim)
        child.hands[h] = law.basis(h)[:, tag]
        row, reads = child.compare(op, Branch(bits))
        pr = np.prod([a["probabilities"][b] for a, b in zip(reads, bits, strict=True)])
        paid = int(row["outcome"] == "transferred")
        assert paid == int(not any(bits))
        assert list(child.reserve2[[h, j]]) == [17 - paid, 17 + paid]
        assert np.all(child.load == 1)
        total += pr * np.array([1, 1 - bits[0], paid])
    tetrahedron.check(total[0], 1)
    return total[1:]


def terminal(sign, common, setting):
    responses = (sign, sign if common else -sign)
    sim, phases = joint_sign.replay(sign, responses, setting, follow=True)
    tetrahedron.check(phases[[1, 2]], 0)
    tetrahedron.check(phases[:, [1, 2]], 0)
    answers = np.zeros((2, 5, 2))
    for k, pair in enumerate(PAIRS):
        for tag in (0, 3, 4):
            answers[k, tag] = ready_and_paid(sim, pair, tag)
    out = []
    for z in range(2):
        coeff = np.stack((1 - answers[:, :, z], answers[:, :, z]), axis=2)
        out.append(coeff[0].T @ phases @ coeff[1])
    return np.array(out), sim


def stopped_bound():
    """Price corrected exposure when a local count first reaches TICKS."""
    with ctx.workprec(160):
        d = (((arb(5).sqrt() + 3) / 2) / 16).exp()
        t = (arb(1) / 16).exp()
        a = (d / t).log() / (d - t)
        errors = []
        for r in (d, t):
            z = r * a
            exponent = z - 1 - z.log()
            errors.append((-TICKS * exponent).exp())
        assert t * a < 1 and d * a > 1 and all(e < arb(".0004") for e in errors)
        return float(a), float(errors[0])


def channel(table, q):
    k = np.column_stack((1 - q, q))
    return k.T @ table @ k


def corrected(joint, q):
    """Use the full two-by-two comparison, including zero and double receipts."""
    z = (np.arange(2) - q[0]) / (q[1] - q[0])
    contrast = z[:, None] + z[None, :] - 2 * np.outer(z, z)
    return float(np.sum(joint * contrast))


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    a, error = stopped_bound()
    source = joint_sign.verify()
    p = np.exp((law.GAMMA - 8.5) / 16)
    r = np.exp(-8.5 / 16)
    ready = np.array([(p + r) / 2, p])
    late = np.array([0.5, 1.0])
    by_sign = {}
    for common in (False, True):
        for sign in (-1, 1):
            trials = [
                joint_sign.replay(sign, (sign, sign if common else -sign), b)
                for b in (0, 1)
            ]
            tags = np.mean(trials, axis=0).reshape(2, 2)
            gap = tags[1, 0] + tags[0, 1]
            rates = {}
            for title, v in (("paid", ready * p), ("late", late)):
                m = channel(tags, v)
                restored = corrected(m, v)
                tetrahedron.check(restored, gap)
                rates[title] = float(m[0, 1] + m[1, 0])
            by_sign[str((sign, sign if common else -sign))] = dict(
                **rates, corrected=float(gap)
            )
    result = {}
    for name in ("opposite", "common"):
        table = np.array(source[name])
        # Independent balanced sign assignment of the comparison control
        # has the same endpoint average as tying it to the opening sign.
        native = []
        for s, b in product((-1, 1), (0, 1)):
            answers, sim = terminal(s, name == "common", b)
            native.append(answers)
        bins, probability = race(sim)
        assert sim.reserve2.sum() == 338 and sim.electric @ sim.electric == 3
        expected = [channel(table, v) for v in (ready, ready * p, late)]
        tetrahedron.check(np.mean(native, axis=0), expected[:2])
        result[name] = {
            title: dict(
                marginal=float(v[1].sum()),
                different=float(v[0, 1] + v[1, 0]),
                both=float(v[1, 1]),
            )
            for v, title in zip(expected, ("ready", "paid", "late"), strict=True)
        }
    for title in result["common"]:
        tetrahedron.check(
            result["opposite"][title]["marginal"], result["common"][title]["marginal"]
        )
    return dict(
        arms=result,
        slots=bins,
        address=str(probability),
        by_sign=by_sign,
        payment_calibration=(ready * p).tolist(),
        exposure_per_tick=a,
        error=error,
        ticks=TICKS,
    )


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
