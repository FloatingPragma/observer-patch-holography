"""One late home comparison applied to two cuts on the Level 202 path."""

from hashlib import sha256
import json
from math import sin
from pathlib import Path

import numpy as np

from .. import read as pulse

HERE = Path(__file__).resolve().parent
rec = pulse.step.rec
ball = pulse.ball
ID = ball.IDENTITY
AXES = {
    s + c: sig * axis
    for c, axis in zip("XYZ", ball.PAULI, strict=True)
    for s, sig in (("+", 1), ("-", -1))
}


def home(axis):
    """At the home end rotate the chosen sign to colour 1 and use k as probe."""
    _, f = np.linalg.eigh(axis)
    q = f[:, ::-1]
    pass_op, fail_op = pulse.operators(0, np.pi, correct=False)
    p = pass_op @ q.conj().T
    other = fail_op @ q.conj().T
    np.testing.assert_allclose(p.conj().T @ p, (ID + axis) / 2, rtol=0, atol=2e-14)
    np.testing.assert_allclose(
        other.conj().T @ other, (ID - axis) / 2, rtol=0, atol=2e-14
    )
    return p


def count(p, a):
    return (p @ a @ p.conj().T).trace().real.item()


def mark(i, j, n):
    return ((i + j) * ID + (i - j) * n) / 4


def synthesize(a, b):
    """Use the two-visit theorem on a known pure stopped preparation."""
    g = rec.synthesize(rec.START, a)[0]
    f, lost, _ = rec.synthesize(g, b)
    np.testing.assert_allclose(ball.marginal(f), b, atol=2e-14, rtol=0)
    np.testing.assert_allclose(sum(map(ball.marginal, lost)), a - b, atol=2e-14, rtol=0)
    return f, lost


def comparison(p):
    """p = one minus conditional retention. Use an affine harmonic quadruple."""
    assert 0 < p < 0.5
    w0, w1, w2, w3 = 1, 1 - p, 1 - 4 * p / 3, 1 - 2 * p
    summary = {"strict": 0, "boundary": 0, "excluded": 0}
    for n in AXES.values():
        for m in AXES.values():
            a, b = mark(w0, w2, n), mark(w1, w3, m)
            dot = round((n @ m).trace().real / 2)
            if dot == 1:
                summary["strict"] += 1
                synthesize(a, b)
                lower = p / 3
            elif dot == -1:
                summary["excluded"] += 1
                q = home(-n)
                assert abs(count(q, a) - count(q, b) + p / 6) < 2e-14
                lower = -p / 6
            else:
                summary["boundary"] += 1
                q = home((3 * m - 4 * n) / 5)
                end, lost = synthesize(a, b)
                # A late test on the same cuts. No rejection reaches its pass port.
                assert abs(count(q, a) - count(q, b)) < 2e-14
                assert abs(np.linalg.norm(q @ end) ** 2 - count(q, a)) < 2e-14
                assert sum(np.linalg.norm(q @ loss) ** 2 for loss in lost) < 2e-14
                # Increase the outgoing balance of the target by p/2.
                # Its protected count is now too large for any extension.
                early = mark(w1 + p / 2, w3, m)
                rec.synthesize(rec.START, early)
                assert abs(count(q, early) - count(q, a) - p / 5) < 2e-14
                lower = 0
            assert abs(np.linalg.eigvalsh(a - b)[0] - lower) < 2e-14
    return summary


def adaptive(h):
    """A booked causal control. Flag 1 commands visit 3 on every shot."""
    g = rec.START @ pulse.step.frame()
    paths = {"": g}
    for k in "1234":
        new = {}
        for lost, v in paths.items():
            colour, theta = (int(k in "34"), h)
            if k == "3" and "1" in lost:
                colour, theta = 0, np.pi / 2
            ok, other = pulse.operators(colour, theta)
            new[lost] = v @ ok.T
            new[lost + k] = v @ other.T
        paths = new
    return {k: ball.marginal(v) for k, v in paths.items()}


def archive_check(h):
    rows = pulse.archive(h)
    a = pulse.selected(rows, "1")
    b = pulse.selected(rows, "34")
    q = home(-ball.X)
    # The scalar determinant favours 1 before 34 but the common sign does not.
    assert np.linalg.det(a).real > np.linalg.det(b).real
    gap = count(q, b) - count(q, a)
    p = sin(h / 2) ** 2
    assert abs(gap - p / 2) < 2e-14
    driven = adaptive(h)
    np.testing.assert_allclose(sum(driven.values()), ID / 2, rtol=0, atol=2e-14)
    np.testing.assert_allclose(a, pulse.selected(driven, "1"), rtol=0, atol=2e-14)
    after = pulse.selected(driven, "34")
    assert abs(count(q, after) - count(q, a) - p / 4) < 2e-14
    assert abs(count(q, b) - count(q, after) - p / 4) < 2e-14
    # Cutting on 1 or 2 gives the same marginal and different trial IDs.
    np.testing.assert_allclose(a, pulse.selected(rows, "2"), rtol=0, atol=2e-14)
    asym = (
        sum(x for key, x in rows.items() if "1" not in key and "2" in key).trace().real
    )
    assert abs(asym - p * (1 - p) / 2) < 2e-14
    return dict(
        first_pass=pulse.frequency(count(q, a)),
        both_opposite_pass=pulse.frequency(count(q, b)),
        reversal=pulse.frequency(p / 2),
        feedback_reversal=pulse.frequency(p / 4),
        first_pass_second_fail=pulse.frequency(p * (1 - p) / 2),
    )


def read():
    source = pulse.HERE / "record.json"
    parent = json.loads(source.read_bytes())
    path = ball.path(None)
    assert all(parent[k] == path[k] for k in ("sites", "manifests", "ports", "release"))
    result = []
    for row in parent["stations"]:
        h = row["h"]
        p = sin(h / 2) ** 2
        result.append(
            dict(
                edge=row["edge"],
                h=h,
                loss=pulse.frequency(p),
                same_list=archive_check(h),
                contacts=comparison(p),
                smallest_loss_by_class=dict(
                    strict=pulse.frequency(p / 3),
                    boundary=0,
                    excluded=pulse.frequency(-p / 6),
                ),
                earlier_target_reversal=pulse.frequency(p / 5),
            )
        )
    return dict(
        **{k: path[k] for k in ("sites", "manifests", "ports", "release")},
        source_sha256=sha256(source.read_bytes()).hexdigest(),
        stations=result,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))
