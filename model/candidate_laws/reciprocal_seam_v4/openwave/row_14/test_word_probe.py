"""Native upper-return, neutral parity and every terminal route."""

import json
from itertools import combinations

import numpy as np
from flint import acb, acb_mat, arb, ctx

from ...dynamics import CHARGE_THIRDS, swap_term
from . import word_probe as wp


def test_interval_and_sign_control():
    saved = json.loads(wp.OUT.read_text())
    assert wp.report() == saved
    assert (
        saved["manifest"]
        == "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
    )
    scores = saved["write_11_scores"]
    for name in ("N", "P"):
        first, reflected, uniform = scores[name]
        assert first > 10**6 and reflected < -(10**6) and uniform == 0
    # A lower at positions 0,1,2 pays c = 0,1/12,1/6 respectively.
    with ctx.workprec(160):
        for parity in (0, 1):
            steps = []
            for j in (0, 1):
                a = acb_mat(3, 3)
                for i in range(3):
                    a[i, i] = acb(0, -arb(i) / 12)
                r = acb(0, arb.pi() / 4)
                a[j, j] -= r
                a[j + 1, j + 1] -= r
                a[j, j + 1] = r
                a[j + 1, j] = r
                a[2 - 2 * j, 2 - 2 * j] -= 2 * parity * r
                steps.append(a.exp())
            v = acb_mat([[1], [0], [0]])
            for k in range(7):
                v = steps[k % 2] * v
                if str(k + 1) in saved["return_rates"]:
                    ref = saved["return_rates"][str(k + 1)]["odd" if parity else "even"]
                    assert abs(abs(v[0, 0]) ** 2 * wp.UNIT - ref) < arb("0.5")
    holders = saved["reader"]
    s = wp.reader(holders, (4, 4))
    a = abs(s.evolve(7)[0]) ** 2
    rates = wp.rates(holders, 7)
    assert abs(a - rates["even"]) < 1e-13
    assert abs((a + rates["odd"]) / 2 - rates["different"]) < 1e-13
    assert rates["different"] - a > 0.13412


def test_unmarked_blind_and_marked_resolution():
    h = wp.report()["reader"]
    s = wp.reader(h, (4, 0))
    loc = s.owners.index(h[0])
    ix = [i for i, w in enumerate(s.words) if w[loc] == 5]
    u = np.column_stack([s.evolve(7, v)[ix] for v in np.eye(len(s.words))[ix]])
    effect = u.conj().T @ u
    r = wp.rates(h, 7)
    # In the three vacancy ranks, put the lone one first.
    q = np.diag([r["even"], 0, 0]).astype(complex)
    q[1:, 1:] = effect
    reflected = np.ones((3, 3)) * 2 / 3 - np.eye(3)
    assert np.linalg.norm(reflected @ q @ reflected - q) < 1e-13
    # Only mark occupied versus vacant on one of the pair.
    copy = np.diag([1, -1, 1])
    marked = (q + copy @ q @ copy) / 2
    assert (
        np.linalg.norm(marked - np.diag([r["even"], r["different"], r["different"]]))
        < 1e-13
    )
    assert np.linalg.norm(reflected @ marked @ reflected - marked) > 0.1


def test_whole_swap_route_and_flag_on_every_split():
    src = json.loads(wp.SOURCE.read_text())
    path = json.loads(wp.OUT.with_name("mobile_charge.json").read_text())
    assert path["companion"] == src["held_left"] and path["parked_priority"] == 45
    assert path["holders"] == src["wiring"]["holders"]
    for k in (2, 3):
        count = 0
        for zeros in combinations(range(10), k):
            for lows in combinations([i for i in range(10) if i not in zeros], 4 - k):
                q = [0 if i in zeros else -3 if i in lows else 1 for i in range(10)]
                selected = wp.route(q)
                if selected is None:
                    assert (zeros[0] < 5) == (zeros[-1] < 5)
                    continue
                for hole in zeros:
                    count += 1
                    tags = [4 if k == 2 else 5] + [
                        0 if i == hole else 4 if v == 0 else 5 if v < 0 else 1
                        for i, v in enumerate(q)
                    ]
                    flux = np.cumsum([CHARGE_THIRDS[i] for i in tags]).tolist()
                    order = list(range(-1, 10))
                    for target, source in zip(
                        (10, 9, 8), reversed(selected), strict=True
                    ):
                        for i in range(order.index(source), target):
                            order[i], order[i + 1] = order[i + 1], order[i]
                            change = swap_term(tags[i], tags[i + 1], flux[i])
                            tags[i], tags[i + 1], flux[i] = (
                                change.left,
                                change.right,
                                change.flux,
                            )
                    assert tags[8] == 5 and flux[-3:] == [0, 0, 0]
                    assert set(tags[9:]) <= {0, 4}
                    left = hole < 5
                    equal = tags[9] == tags[10]
                    assert (not equal if k == 2 else equal == (zeros[1] >= 5)) == left
        assert count == (1400 if k == 2 else 2100)
