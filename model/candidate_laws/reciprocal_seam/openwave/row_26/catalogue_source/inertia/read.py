"""A one-contact price and a zero first variation at each owner."""

import argparse
import json
from collections import Counter, defaultdict
from fractions import Fraction as F
from pathlib import Path
from math import sqrt

from sympy import Matrix, eye, ones, zeros
from ..transfer import read as t
from .passive import bound

HERE = Path(__file__).resolve().parent
V = F(18, 25)
# Signed unpulsed preparations. The two short addresses are the lower owners.
POINTS = (
    (666, 999, 447),
    (665, 1016, 169),
    (665, 691, 38),
    (691, 999, -294),
    (666, 1016, -305),
    (665, 999, -17),
    (665, 666, -38),
)
PULSE = (999, 1016)


def trials(start, links, faces, D, C):
    """Yield stock-conditioned differences of zeroth, first and second moments."""
    lift = D.T * (D * D.T + ones(13)).inv()
    pulse = (t.pulse(C, 4)[0] - t.pulse(C, 7)[0]) * F(2, 5)
    base = {u: 1 for u in start}
    base.update({644: 4, 664: 4, 667: 0, 688: 0, 996: 0})
    for offset in (0, 4, 8):
        for orientation in (-1, 1):
            perm = {
                u: t.RING[(offset + orientation * i) % 12] for i, u in enumerate(t.RING)
            }
            perm[664] = 664
            for a, b, w in (*POINTS, (*PULSE, 0)):
                stocks = {perm[u]: 5 if u in (a, b) else v for u, v in base.items()}
                assert sorted(stocks.values()) == sorted(start.values())
                q = Matrix([t.lead.m.t.Q[stocks[u]] for u in sorted(start)])
                g = lift * q
                assert D * g == q and C.T * g == zeros(3, 1)
                mass = V * w / (544 * 6)
                mean = g.col_join(zeros(3, 1))
                second = mass * (mean * mean.T)
                if w == 0:
                    t.turns(stocks, links, faces, C)
                    second += pulse / 6
                yield stocks, mass, mass * mean, second


def move(C):
    return Matrix.vstack(
        Matrix.hstack(eye(15) - C * C.T / 9, C / 3),
        Matrix.hstack(-C.T / 3, eye(3)),
    )


def scope(links, C, rows):
    """Keep all available conditions separately, including both endpoint stocks."""
    contacts, stars, joint = Counter(), Counter(), Counter()
    regress = defaultdict(lambda: zeros(18))
    incident = {
        u: [j for j, pair in enumerate(links) if u in pair]
        for edge in links
        for u in edge
    }
    T = move(C)
    for stocks, mass, mean, diff in rows:
        assert T * mean == mean and T * diff * T.T == diff
        for j, (a, b) in enumerate(links):
            edge = (j, stocks[a], stocks[b])
            for k, val in enumerate((mass, mean[j], diff[j, j])):
                contacts[edge, k] += val
            for k in range(15, 18):
                contacts[edge, k] += diff[k, k]
        for u, terms in incident.items():
            key = (u, stocks[u])
            regress[key] += diff
            for j in terms:
                for k in terms:
                    stars[key, j, k] += diff[j, k]
        joint[stocks[665], stocks[666], stocks[689]] += mass
    assert not any(contacts.values()) and not any(stars.values())
    assert any(joint.values())
    # Check a support depending on both neighbours of 666.
    return regress, max(abs(x) for x in joint.values())


def sampling(C, T, j):
    """One shot per trial. Second-moment errors from independent arms."""
    delta = (T - eye(18))[j, :]
    # Ground variance of the one-wait difference plus pointer noise.
    blank = 14 / sqrt(7 * 29 / 36) + 0.5
    answers = []
    for k in (4, 7):
        moments = {2: 0, 4: 0}
        for w, z in t.pulse(C, k)[2]:
            for n in moments:
                moments[n] += F(2, 5) * w * (delta.dot(z)) ** n
        mean = blank + float(moments[2])
        var = 3 * blank**2 + 6 * blank * float(moments[2]) + float(moments[4]) - mean**2
        answers.append([mean, var])
    assert abs(answers[0][0] - answers[1][0] + 2 / 25) < 1e-12
    assert sum(a[1] for a in answers) < 175
    return [[round(x, 9) for x in row] for row in answers]


def run(collider=None):
    data, start, links, faces, D, C = t.fixture(collider)
    mass = V * sum(max(0, w) for _, _, w in POINTS) / 544
    assert mass == -V * sum(min(0, w) for _, _, w in POINTS) / 544
    live = {k: t.LIVE[k] * F(2, 5) for k in (4, 7)}
    idle = {k: 1 - mass - live[k] for k in live}
    assert min(idle.values()) > 0
    rows = list(trials(start, links, faces, D, C))
    regress, residual = scope(links, C, rows)
    diff = sum((d for _, _, _, d in rows), zeros(18))
    assert not any(diff.diagonal())
    # Two opposite probe impulses, one copy per contact and delay.
    J = Matrix.vstack(
        Matrix.hstack(zeros(15), 18 * C), Matrix.hstack(-18 * C.T, zeros(3))
    )
    T = move(C)
    assert T * J * T.T == J
    probes = []
    for n in (1, 2):
        later = T**n
        delta = later - eye(18)
        var = (delta * diff * delta.T).diagonal()
        shear = (J * later.T).diagonal()
        for j, edge in enumerate(links):
            spoke = 664 in edge
            if n == 1:
                assert shear[j] == (12 if spoke else 6)
                assert var[j] == (-V / 9 if spoke else 0)
            elif not spoke:
                assert var[j] == V / 81
        probes.append(
            dict(
                delay=n,
                spoke=str(var[2]),
                outer=str(var[0]),
                spoke_shear=str(shear[2]),
                outer_shear=str(shear[0]),
            )
        )
    # Tomography of an arbitrary symmetric magnetic perturbation.
    for i in range(3):
        for j in range(i, 3):
            gain = zeros(3)
            gain[i, j] = gain[j, i] = 1
            k = (6 * C * gain * C.T).diagonal()
            outer = sum(k[u] for u, e in enumerate(links) if 664 not in e)
            spoke = sum(k) - outer
            assert (outer - 2 * spoke) / 1200 == (diff[15:, 15:] * gain).trace() / 36
    tau = -9 * F(probes[0]["spoke"])
    work = (tau * 32 / 648, tau * 29 / 648)
    energy = float(work[0]) * t.clock(4) - float(work[1]) * t.clock(7)
    direct = (diff.trace() - (C.T * diff[:15, 15:]).trace() / 3) / 36
    assert direct == work[0] - work[1] == F(1, 300) and energy > 1 / 900
    assert diff[15, 16] / 18 == F(1, 50)
    return dict(
        release=data["release"],
        passive=bound(D),
        run=data["run"],
        manifest_sha256=data["manifest_sha256"],
        lead=data["lead"],
        block=data["block"],
        static_pair_numerators=POINTS,
        pulse_pair=PULSE,
        static_per_arm=str(mass),
        duty=[str(live[k]) for k in live],
        idle=[str(idle[k]) for k in idle],
        central_stock_classes=len(regress),
        cancelled=True,
        probes=probes,
        spoke_square_mean_variance=sampling(C, T, links.index((664, 667))),
        three_stock_max_gap=str(residual),
        cross_face_derivative=str(diff[15, 16] / 18),
        work=str(direct),
        additive_price=round(energy, 12),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--collider", type=Path)
    parser.add_argument("--verify", action="store_true")
    result = parser.parse_args()
    blob = json.dumps(run(result.collider), indent=2)
    if result.verify:
        assert json.loads(blob) == json.loads((HERE / "readings.json").read_bytes())
        print("One-contact price and stock-conditioned pressure verified.")
    else:
        print(blob)
