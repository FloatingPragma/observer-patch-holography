"""Use only the earlier four-home fringes to predict a fork's third sharp bin."""

import json
from math import exp

from flint import acb, arb, ctx

from . import feedback

FORK = feedback.OUT.parent.parent / "row_27" / "two_port.json"


def third(blank, charged, reverse=True):
    """Sum port. One near stay or one visit to the far home."""
    r, t = (1 - 1j) / 2, (1 + 1j) / 2
    a, m, _ = charged
    if reverse:
        a, m = -1j * a.conjugate(), -m.conjugate()
    b, w, _ = blank
    return abs((t * t * (r * b**2 + w) + t * t * (r * a**2 + m)) / 2) ** 2


def test_reversal_at_third_appointment():
    field = json.loads(feedback.OUT.read_bytes())
    fork = json.loads(FORK.read_bytes())
    assert field["manifest"] == fork["registration"]["manifest"]
    assert set(field["homes"]).isdisjoint(fork["registration"]["homes"])
    assert [p[:2] for p in fork["local_calibration"] if p[0] in (2, 4)] == [
        [2, -2],
        [4, 0],
    ]
    early = [field[k]["calibration"] for k in ("equal_charge", "charged")]
    blank, charged = [feedback.infer(bank)[0] for bank in early]
    # Through visit 2 neither sharp port can distinguish exchanging the levels.
    r, t = (1 - 1j) / 2, (1 + 1j) / 2
    a = charged[0]
    for sign in (-1, 1):

        def second(z, sign=sign):
            return abs(t * t * (r + sign * z) / 2) ** 2

        assert abs(second(a) - second(-1j * a.conjugate())) < 1e-13
    with ctx.workprec(128):
        kernels = [
            feedback.infer([[acb(arb(p, ".0001")) for p in bank] for bank in rates])[0]
            for rates in early
        ]
        assert abs(third(*kernels) - arb(".041736")) < arb(".001")
        assert abs(third(*kernels, reverse=False) - arb(".021041")) < arb(".001")
    counts = {}
    for row in fork["runs"]:
        left, right, sign = row["bd"], row["hj"], row["sign"]
        if sorted([left, right]) == [0, 2]:
            [(x, y)] = [(x, y) for n, x, y in row["stops"] if n == 3]
            counts[left, right, sign] = y if sign == 1 else x
    assert counts == {(0, 2, 1): 44021, (2, 0, 1): 43490, (0, 2, -1): 43579}
    n = 3 * fork["attempts"]
    sample = sum(counts.values()) / n
    assert abs(sample - third(blank, charged)) < 0.00007
    assert abs(sample - third(blank, charged, False)) > 0.0206
    assert 2 * exp(-2 * n * (0.0017 - 1e-10) ** 2) < 3e-8
