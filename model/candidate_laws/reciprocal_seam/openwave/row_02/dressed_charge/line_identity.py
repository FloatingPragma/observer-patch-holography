"""Identity tests on the exact stationary reading of the nine-site arm."""

from collections import Counter
import json

import numpy as np

from ....electric import CHARGE_THIRDS, ElectricField, swap_term
from . import arm_copies, empty_arm, identity, native_arm as source, signed_fork


def move(word, meter, i, j):
    t = swap_term(word[i], word[j], meter.read(i, j))
    meter.apply_term(i, j, t)
    word[i], word[j] = t.left, t.right


def kick(vacant):
    """Chart 56 at 263, cycling the stocks to equalize the phases of all nine inputs."""
    path = source.source(True)[0]
    edges = source.plan(True, vacant)[0]
    sharp = source.launches(True, vacant)[0]
    totals = []
    for k in range(9):
        word = sharp.labels.copy()
        meter = ElectricField(edges, sharp.flux)
        for i in range(k):
            move(word, meter, path[i], path[i+1])
        before = word.copy(), meter.divergence()
        phase = 1
        visits = Counter()
        for r in range(9):
            for pair in [None]*(1+int(vacant))+list(edges[:8]):
                if pair:
                    move(word, meter, *pair)
                elif r == 0:
                    phase *= {source.L: -1j, source.U: 1j, 0: 1}[word[263]]
                meter.step()
                visits[sum(int(meter.read(*e))**2 for e in edges)] += 1
        if before != (word, meter.divergence()) or phase != (1 if vacant else 1j)*(-1)**(k == 4):
            raise ValueError("The pulse did not give a closed central sign")
        totals.append(sum(c*n for c, n in visits.items()))
    if len(set(totals)) != 1:
        raise ValueError("The field retains a relative phase")
    return totals[0]


def line(vacant):
    path = source.source(True)[0]
    source.sharp(True, vacant)
    h = np.diag(2*np.array(source.squares(True, vacant)))
    d = np.diff(np.eye(len(path), dtype=int), axis=0)
    h += 36*d.T@d
    x = np.rint(empty_arm.R*np.sqrt(5)).astype(int)
    np.testing.assert_array_equal(h@x, 298*x)
    extra = 576*np.array([1]+[2]*7+[1]) if vacant else np.zeros(9, dtype=int)
    y = (h+np.diag(extra))@x
    # The variance numerator has denominator 25 * 72^2.
    variance = int(5*(y@y)-(x@y)**2)
    if variance != (384*72**2 if vacant else 0):
        raise ValueError("Different stationary response to contact loading")
    levels, basis = np.linalg.eigh((h+np.diag(extra))/72)
    held = np.exp(-1j*levels/3) @ ((basis.T@x)**2/5)
    eig, u = np.linalg.eigh((h-295*np.eye(9))/72)
    x[4] *= -1
    probabilities = (u.T@x)**2/5
    gap = np.hypot(1/24, np.cos(np.arange(1, 5)*np.pi/10))
    np.testing.assert_allclose(eig, np.r_[-gap, 1/24, gap[::-1]], atol=1e-13, rtol=0)
    return dict(vacant=vacant, kick_cost=kick(vacant), variance_numerator=variance//72**2,
                contrast_one_step_return=float(abs(held)**2),
                frequencies=eig.tolist(), probabilities=probabilities.tolist())


def exchange(vacant=False, marked=False):
    """Compare two routed lowers on the entire three-copy tree."""
    if marked and not vacant:
        raise ValueError("A neutral mark here requires the vacancy background")
    edges, _ = empty_arm.connection()
    start = dict.fromkeys(sum(edges, ()), source.U)
    sharp, f = start.copy(), {}
    p, sides = source.source(True)
    for n, (path, arms, spare) in enumerate(arm_copies.verify()):
        v = vacant and n < 2
        origin = source.plan(True, v)[2]
        source.sharp(True, v)
        trial = source.launches(True, v)[0]
        rename = dict(zip(p+sum(sides, ()), path+sum(arms, ()), strict=True))
        rename.update(zip((13, 5), spare[:2], strict=True))
        start.update({rename[i]: label for i, label in origin.items()})
        sharp.update({rename[i]: label for i, label in trial.labels.items()})
        f.update({(rename[i], rename[j]): flux for (i, j), flux in trial.flux.items()})
    expected = {i: CHARGE_THIRDS[sharp[i]]-CHARGE_THIRDS[start[i]] for i in start}
    route = (154, 155, 153, *reversed(empty_arm.LINKS[0]), 36, 56, 8, 11)
    stage = source.transpose((8, 11, 9, 262)) if vacant and not marked else []
    stage += source.transpose(route)
    logs = []
    for letters in signed_fork.ROUTES:
        word, tags = sharp.copy(), {i: i for i in sharp}
        meter = ElectricField(edges, f)
        if meter.divergence() != expected:
            raise ValueError("Incorrect initial field")
        costs = []
        middle = [(11, {"A": 9, "B": 8, "C": 10}[a]) for a in letters]
        for i, j in [*stage, *middle, *reversed(stage)]:
            tags[i], tags[j] = tags[j], tags[i]
            move(word, meter, i, j)
            meter.step()
            costs.append(sum(int(meter.read(*e))**2 for e in edges))
        if any(meter.read(*e) != f.get(e, 0) for e in edges):
            raise ValueError("The routed field failed to return")
        logs.append((word, (tags[10], tags[154]), costs))
    (swap, origin, x), (hold, other, y) = logs
    if (origin, other) != ((154, 10), (10, 154)) or hold != sharp or Counter(x) != Counter(y):
        raise ValueError("The origin or electric comparisons failed")
    if (swap != hold) != marked:
        raise ValueError("The neutral marker has the wrong visibility")
    return dict(vacant=vacant, marked=marked, steps=len(x), cost=sum(x),
                mismatch=sorted(i for i in hold if hold[i] != swap[i]), p_minus=.5 if marked else 0)


def run():
    charts, trials = identity.operator_state_tables()
    identity.menu_check(np.array(charts)[:, 3:, 3:], np.array(trials)[:, 3:, 3:])
    np.testing.assert_allclose(charts[112][3:, 3:], np.diag([1j, -1j]), atol=1e-13, rtol=0)
    return dict(lines=[line(False), line(True)],
                exchange=[exchange(), exchange(True), exchange(True, True)])


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
