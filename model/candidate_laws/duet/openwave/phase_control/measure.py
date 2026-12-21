"""Matched first flights from three or four neighboring doubles. No random sampling."""

from fractions import Fraction
from functools import cache
from itertools import product
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.openwave import current, release
from model.candidate_laws.duet.receipts import same

RECEIPT = Path(__file__).with_name("receipt.json")
GRAPH = law.graph()
SIM = law.ExponentialRepair(np.ones(20, int), *GRAPH)
EDGES = SIM.mesh.pair.tolist()
TURNS, _, READY, _ = current.frame()
iv = TURNS[0, -1][0, 0].ctx


def amplitude(port):
    """P(transfer on first contact then ready at new holder) = m+Re(z A)."""
    turn = TURNS[port, -1]
    s = iv.exp(((3 + iv.sqrt(5)) / 2 - iv.mpf(7) / 2) / 16)
    g, b = iv.exp(-iv.mpf(3) / 16), iv.exp(-iv.mpf(2) / 16)
    u, v = turn[0, 0] * READY[0, 0], turn[0, 1] * READY[1, 1]
    c = abs(READY[0, 0]) ** 2 + abs(READY[1, 1]) ** 2
    m = s * (b * c + (g - b) * (abs(u) ** 2 + abs(v) ** 2)) / 2
    a = s * (g - b) * iv.mpc(u.real, -u.imag) * v
    return m, a


def pair_index(pair):
    assert pair[0] < pair[1]
    return EDGES.index(list(pair))


def panels(pairs):
    start, end = zip(*pairs)
    assert len(set(start + end)) == len(start + end)
    assert all(sorted(arc) in EDGES for arc in zip(start, start[1:]))
    assert not any(set(e) <= set(end) for e in EDGES)
    return [int(SIM.mesh.port[pair_index(pair)]) for pair in pairs]


@cache
def offered(pairs):
    """First question at both participants of each arm must be its moving setting."""
    if not pairs:
        return Fraction(1)
    homes = set(x for pair in pairs for x in pair)
    factor = Fraction(13, 1200) / release.touch(SIM, homes)
    return factor * sum(offered(pairs[:i] + pairs[i + 1 :]) for i in range(len(pairs)))


def native(pairs, j, z):
    """Taped ready pair. Sum every nonzero native work/phase branch at its source."""
    loads = np.ones(20, int)
    for source, _ in pairs:
        loads[source] = 2
    source, target = pairs[j]
    edge = pair_index(pairs[j])
    total = 0.0
    for work, tag in product((0, 1, 3), (0, 3, 4)):
        # An incoming upper ray has zero support on the native pure-triplet tags 1,2.
        sim = law.ExponentialRepair(loads, *GRAPH)
        sim.reserve2[:] = 7
        sim.energy2 = sim.total()
        sim.hands[:] = np.eye(5)[4]
        for start, _ in pairs:
            sim.hands[start] = (np.eye(5)[0] + z * np.eye(5)[1]) / np.sqrt(2)
        report, answers = sim.compare(
            law.Opportunity("load", edge, 0),
            recorded_choices=[{"answer": v} for v in ("ready", "ready", work, tag)],
        )
        assert report["outcome"] == "odd" and report["after"]["load"] == [1, 2]
        assert sim.reserve2[target] == 6
        weights = [r["probabilities"] for r in answers]
        assert weights[3][1] == weights[3][2] == 0
        branch = (
            weights[0][0]
            * weights[1][0]
            * weights[2][(0, 1, 3).index(work)]
            * weights[3][tag]
        )
        # A concrete next question. The receiver's answer is drawn before any action.
        _, next_answers = sim.compare(
            law.Opportunity("load", edge, 0),
            recorded_choices=[{"answer": "wait"}, {"answer": "ready"}],
        )
        assert next_answers[1]["home"] == target
        total += branch * next_answers[1]["probabilities"][0]
    return total


def table(rows, roots, gradient=None, flip=False):
    """All subset coincidences. For binary records this determines the full law."""
    m = np.array([float(r[0].mid) for r in rows])
    a = np.array([complex(float(r[1].real.mid), float(r[1].imag.mid)) for r in rows])
    ids = np.arange(len(rows))
    if flip:
        a[0] *= -1
    if gradient is None:
        probs = m[None, :]
    else:
        phases = np.array([[z * w**j for j in ids] for z in roots for w in gradient])
        probs = m[None, :] + (phases * a[None, :]).real
    return {
        "".join(str(int(b)) for b in bits): float(
            np.prod(probs[:, list(bits)], axis=1).mean()
        )
        for bits in product([False, True], repeat=len(rows))
    }


def interval(value):
    assert value.delta < iv.mpf("1e-37")
    return str(value)


def measure(pairs):
    ports = panels(pairs)
    rows = list(map(amplitude, ports))
    roots = np.exp(2j * np.pi * np.arange(8) / 8)
    checks = []
    for j, (m, a) in enumerate(rows):
        for z in roots:
            pred = (
                float(m.mid) + (complex(float(a.real.mid), float(a.imag.mid)) * z).real
            )
            checks.append(abs(pred - native(pairs, j, z)))
    assert max(checks) < 1e-12
    weight = offered(pairs)
    report = dict(
        pairs=[list(p) for p in pairs],
        ports=ports,
        match_fraction=str(weight),
        match_probability=float(weight),
        max_native_error=float(max(checks)),
        local=[
            dict(m=interval(m), A_re=interval(a.real), A_im=interval(a.imag))
            for m, a in rows
        ],
    )
    iid = table(rows, roots)
    if len(ports) == 3:
        assert ports == [5, 0, 0]
        plus = table(rows, roots, [roots[1]])
        minus = table(rows, roots, [roots[-1]])
        a, b = rows[0][1], rows[1][1]
        contrast = -(iv.mpc(a.real, -a.imag) * b).imag
        assert contrast < -iv.mpf("3.75e-5")
        assert abs(float(contrast.mid) - plus["101"] + minus["101"]) < 1e-13
        assert all(
            abs(x[mask] - iid[mask]) < 1e-14
            for mask in iid
            if mask.count("1") == 1
            for x in [plus, minus]
        )
        report.update(plus=plus, minus=minus, iid=iid, contrast=interval(contrast))
    else:
        assert ports == [0] * 4
        together = table(rows, roots, roots)
        reversed_first = table(rows, roots, roots, flip=True)
        assert all(
            abs(x[mask] - iid[mask]) < 1e-14
            for mask in iid
            if mask != "1111"
            for x in [together, reversed_first]
        )
        contrast = abs(rows[0][1]) ** 4 / 8
        assert contrast > iv.mpf("8e-10")
        assert abs(float(contrast.mid) - together["1111"] + iid["1111"]) < 1e-14
        assert abs(float(contrast.mid) + reversed_first["1111"] - iid["1111"]) < 1e-14
        report.update(
            together=together,
            reversed_first=reversed_first,
            iid=iid,
            contrast=interval(contrast),
        )
    return report


def collect():
    if not __debug__:
        raise RuntimeError("enable checks")
    three = measure(((0, 4), (1, 2), (5, 15)))
    four = measure(((10, 14), (11, 16), (12, 17), (13, 18)))
    return dict(direction=three, coincidence=four)


def verify():
    report = collect()
    assert same(report, json.loads(RECEIPT.read_text()))
    return report


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
