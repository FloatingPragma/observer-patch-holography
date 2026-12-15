"""Independent colour density propagation and the local echo inverse."""

from fractions import Fraction as F
import json
import numpy as np
import pytest

from . import live_tags as e


def test_record_and_controls():
    data = e.report()
    assert json.loads(e.OUT.read_text()) == json.loads(json.dumps(data, default=str))
    assert data["timing"] == [
        dict(D_send=n, H_turn=n + 2, D_return=n + 11) for n in (0, 5)
    ]
    for j in (0, 5):
        assert e.trace_front("D", "H", j, j + 1) is None
        assert e.trace_front("H", "D", j + 2, j + 10) is None
    for k, cleared in enumerate(data["extra_reset_at_G_2"], 1):
        assert cleared["F1"] == F(k + 2, 24)
        assert cleared["C1"] == cleared["F1"] / 12
        assert cleared["C2"] == F(3, 256)
        assert e.panel(k)["C1"] != cleared["C1"]
    for row in data["trials"]:
        k, h = row["k"], row["phase"]
        d = F(k - 2, 6)
        got = row["observed"]
        assert got["F1"] == F(1, 6) + d * h / 4 and got["F2"] == F(1, 6)
        assert got["C2"] == F(3, 256) + F(9545, 9437184) * d * (1 + 2 * h)


def test_unseen_setting_and_independent_gains():
    a = e.panel(1, phase=1)
    b = e.panel(3, phase=1)
    c = e.panel(1, phase=-1)
    d = e.panel(3, phase=-1)
    obs = {i: ((a[i] + 2 * b[i]) * 4 + c[i] + 2 * d[i]) / 15 for i in a}
    for key in obs:
        obs[key] *= F(7, 13) if key.startswith("F") else F(3, 4)
    held = obs.pop("C2")
    out = e.invert(obs)
    assert (out["initial_odd"], out["phase"]) == (F(7, 18), F(3, 5))
    assert out["consistency"] == 0 and out["predicted_C2"] == held
    assert out["forward_gain"] == F(7, 13) and out["return_gain"] == F(3, 4)
    obs["B2"] *= F(101, 100)
    failure = e.invert(obs)
    assert failure["predicted_C2"] != held and failure["consistency"] != 0
    with pytest.raises(ValueError):
        e.invert({k: 0 for k in obs})


# Independent replay on actual three-colour matrices, with no permutations
# of contraction indices. Keep each surviving holder as adjacent ket/bra axes.
BLANK = np.eye(3) / 3
RAY = np.diag([1, 0, 0])


def rays():
    j = np.arange(3)
    yield from np.eye(3)
    for a in j:
        for b in j:
            yield np.exp(2j * np.pi * (a * j * j + b * j) / 3) / np.sqrt(3)


def tack(rho, op=BLANK):
    return np.multiply.outer(rho, op)


def trace(rho, k):
    return rho.trace(axis1=2 * k, axis2=2 * k + 1)


def visit(rho, i, j, h=1):
    a = rho + 1j * h * rho.swapaxes(2 * i, 2 * j)
    return (a - 1j * h * a.swapaxes(2 * i + 1, 2 * j + 1)) / 2


def inject(rho, op):
    # Insert D as the first factor.
    return np.multiply.outer(op, rho)


def read_h(rho, v):
    return np.einsum("...ab,a,b->...", rho, v.conj(), v)


def at_two(p, second, h):
    # D averaged over its input labels on the second echo. Prepare GH
    # by drawing the two actual labels from a common random basis.
    xs = list(rays())
    choices = [np.outer(x, x.conj()) for x in xs]
    gh = sum(
        tack(a, b) * (2 * p / 24 if j != k else (1 - 2 * p) / 12)
        for j, a in enumerate(choices)
        for k, b in enumerate(choices)
        if j // 3 == k // 3
    )

    def propagate(d):
        return visit(visit(inject(gh, d), 0, 1, h), 1, 2)

    if second:
        return trace(propagate(BLANK), 2)
    return (
        sum(
            read_h(propagate(proj - BLANK), v)
            for proj, v in zip(choices, xs, strict=True)
        )
        / 12
    )


def after_turn(k, second, h):
    # DG, then G meets I and D meets C and E before sender replacement.
    x = at_two(k / 6, second, h)
    for i, j in [(1, 2), (0, 3), (0, 4)]:
        x = visit(tack(x), i, j)
    rest = trace(x, 0)  # GICE
    if second:
        # H is now fresh, since the unscored first answer is averaged.
        def hit(v):
            dg = visit(inject(rest, np.outer(v, v.conj()) - BLANK), 0, 1)
            return read_h(visit(tack(dg), 1, 5), v)

        x = sum(hit(v) for v in rays()) / 12  # DGICE
        x = visit(visit(tack(x), 1, 2), 5, 3)  # add B. BC and GI
        x = visit(visit(visit(x, 3, 0), 0, 4), 0, 1)
        # Both fresh partners F and A have met B. Each halves its
        # correlations before the next BC. D at eleven is discarded.
        x = trace(x, 0)  # GICEB
        x = (x + 3 * tack(trace(x, 4))) / 4
        # Fresh reply at H next meets G, before D is used again.
        x = trace(visit(tack(x, RAY - BLANK), 0, 5), 5)
        x = trace(visit(x, 2, 4), 4)
        x = inject(x, BLANK)
    else:
        x = visit(inject(rest, BLANK), 0, 1)
        x = trace(visit(tack(x, RAY - BLANK), 1, 5), 5)
        x = trace(visit(tack(x), 3, 5), 5)  # BC with fresh B
    # DGICE. The other output of each remaining exterior contact drops.
    x = trace(visit(x, 1, 2), 2)
    x = trace(visit(x, 0, 2), 2)
    x = trace(visit(x, 0, 2), 2)
    out = trace(visit(x, 0, 1), 1)
    return out[0, 0]


@pytest.mark.parametrize("second", [False, True])
def test_independent_local_replay(second):
    for k, h in ((1, 1), (3, -1)):
        got = after_turn(k, second, h)
        expected = e.run(k, int(second), phase=h)[1]
        assert abs(got - float(expected)) < 2e-13
