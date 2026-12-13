"""Opposite opening comparisons isolate the lower's spatial energy moment."""

import argparse
import json
from fractions import Fraction as F
from hashlib import sha256
from math import sqrt
from pathlib import Path

import numpy as np
import sympy as s

from ..birth import measure as birth

OUT = Path(__file__).with_name("readings.json")
WORD = "JMJMJNPJMM"
GAMMA = F(3, 4)


def distance(error):
    """Trace distance of residual records from two projection losses."""
    assert 0 <= error <= 1
    overlap = max(0, 1 - (2 * sqrt(error * (1 - GAMMA**2)) + error) / GAMMA)
    return min(1, 2 * sqrt(error) + sqrt(1 - overlap**2))


def advance(lower, field, common):
    """Synthetic readings for the moment comparison."""
    ka = common + (lower + field) / 2
    kb = common - (lower + field) / 2
    return dict(forward=str(ka), backward=str(kb), inferred=str(ka - kb - field))


def circuit(collider=None):
    _, _, raw, receiver, pulses = birth.pair.apparatus(collider)
    j = s.Matrix((4 * raw).astype(int)) / 4
    assert j.is_hermitian and j**2 == s.eye(5)
    b = s.eye(5)[:, 0]
    p = j * b
    move = s.diag(*map(int, receiver == birth.pair.native.L))
    stay = s.eye(5) - move - b * b.T
    m = s.eye(5) - (1 + s.I) * move
    phase = b * b.T - s.I * (stay + move)
    np.testing.assert_allclose(
        pulses[0] ** 3, np.array(phase.diagonal(), complex)[0], atol=1e-12, rtol=0
    )
    q = m**2 * p
    basis = s.Matrix.hstack(b, p, q)
    assert basis.T * basis == s.eye(3) and j * q == q
    pre = s.eye(5)
    for k in WORD:
        pre = s.simplify(dict(J=j, M=m, N=m.H, P=phase)[k] * pre)
    v = pre * b
    assert s.simplify(
        v - ((-1 - 3 * s.I) * b + (-1 - s.I) * p + 2 * s.I * q) / 4
    ) == s.zeros(5, 1)
    assert s.simplify((v.H * j * v)[0]) == s.Rational(3, 4)
    return j, (b * b.T, stay, move), b, pre


def probabilities(obs, v):
    return [s.simplify((v.H * op * v)[0]) for op in obs]


def report(j, obs, b, pre):
    results = {}
    deltas = []
    for name, start, finish in (("forward", pre, j * pre), ("backward", j * pre, pre)):
        v = start * b
        analyzer = finish.H
        assert s.simplify(analyzer * j * v) == b
        initial = probabilities(obs, v)
        final = probabilities(obs, j * v)
        deltas.append(s.Matrix(final) - s.Matrix(initial))

        def fidelity(tags):
            return s.simplify(
                sum(abs((b.T * analyzer * j * op * v)[0]) ** 2 for op in tags)
            )

        results[name] = dict(
            before=list(map(str, initial)),
            after=list(map(str, final)),
            target=str(fidelity([s.eye(5)])),
            mark_blank=str(fidelity([obs[0], obs[1] + obs[2]])),
            mark_all=str(fidelity(obs)),
            mark_after=str(s.simplify(sum(z**2 for z in final))),
        )
    assert deltas[0] - deltas[1] == s.Matrix([-1, 0, 1])
    assert deltas[0] == -deltas[1]
    return results


def run(collider=None):
    raw = birth.OUT.read_bytes()
    data = json.loads(raw)
    assert json.loads(json.dumps(birth.run(collider))) == data
    assert all(
        r["quadratic_change"] == "0" for r in data["branches_by_receiver"].values()
    )
    reports = report(*circuit(collider))
    return dict(
        **{k: data[k] for k in ("release", "run", "manifest_sha256", "lead", "ring")},
        birth_sha256=sha256(raw).hexdigest(),
        order=["blank", "stay", "move"],
        word=WORD,
        overlap=str(GAMMA),
        probes=reports,
        change_difference=[-1, 0, 1],
        support_distance_at_loss_1e_6=round(distance(1e-6), 9),
        positive_controls=[
            advance(F(1, 12), F(0), F(3, 5)),
            advance(F(1, 8), F(1, 96), F(-2, 3)),
        ],
        measured_momentum_difference=None,
        lower_rest_energy=None,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--collider", type=Path)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise SystemExit("Use assertions")
    body = json.dumps(run(args.collider), indent=2) + "\n"
    if args.verify:
        assert OUT.read_text() == body
        print("Checked both reciprocal targets and payment controls.")
    else:
        OUT.write_text(body)
