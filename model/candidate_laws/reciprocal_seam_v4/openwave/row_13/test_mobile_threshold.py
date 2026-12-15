"""Direct exponentials, disjoint free supports and the complete supplier bound."""

import json
from math import pi, sin
import numpy as np
from scipy.sparse import csr_matrix, diags
from scipy.sparse.linalg import expm_multiply

from . import mobile_threshold as m


def check_contact_schedule(start, data, slots):
    """Rebuild each full generator from signed word swaps and all cut squares."""
    p, q, x, end, cost = data
    first, last = m.cone(start, 16, slots)
    size = last - first + 1
    w = np.zeros((len(p), size), int)
    w[np.arange(len(w))[:, None], p - first] = q
    assert len(w) == size * (size - 1) * (size - 2) * (size - 3) // 6
    key = 3 ** np.arange(size)
    codes = np.abs(np.sign(w)) + (w == -3)
    code = codes @ key
    order = np.argsort(code)
    assert min(np.diff(code[order])) > 0
    d = (w.cumsum(axis=1) ** 2).sum(axis=1) / 108
    rates = [diags(d, format="csr") for _ in range(7)]
    for k, t in enumerate(slots[first:last]):
        dest = code + (codes[:, k + 1] - codes[:, k]) * (key[k] - key[k + 1])
        j = order[code[order].searchsorted(dest)]
        assert np.array_equal(code[j], dest)
        same = (w[:, k] == 1) & (w[:, k + 1] == 1)
        swap = csr_matrix((1 - 2 * same, (np.arange(len(w)), j)), shape=(len(w),) * 2)
        rates[t - 1] += pi / 4 * (diags(np.ones(len(w))) - swap)
    # Opposite kicks commute with A, even at the deployment edges.
    np.testing.assert_allclose(abs(x[:, 0]), abs(x[:, 1]), atol=1e-14, rtol=0)
    assert abs(cost[0, 0] - cost[0, 1]) < 1e-12
    live = set(range(start, start + 16))
    for step in [-1] + list(range(14)):
        j = 0 if step == -1 else step % 7
        for k in np.flatnonzero(slots == j + 1):
            if k in live or k + 1 in live:
                live.update([k, k + 1])
        if step >= 0:
            h = rates[j]
            read = (x.conj() * (h @ x)).sum(0).real
            np.testing.assert_allclose(read, cost[step], atol=1e-10, rtol=0)
            x = expm_multiply(-1j * h, x)
        assert np.linalg.norm(x[~np.isin(p, list(live)).all(1)]) < 1e-11
    assert (min(live), max(live)) == (first, last)
    assert np.linalg.norm(x - end) < 1e-10
    np.testing.assert_allclose((abs(end) ** 2).sum(0), 1, atol=1e-11, rtol=0)
    # The new terminal matching can expose guard links unused during the flight.
    target = (x.conj() * (rates[0] @ x)).sum(0).real
    for link, j in [(first - 1, 0), (last, -1)]:
        if slots[link] == 1:
            target += pi / 4 * (abs(x[w[:, j] != 0]) ** 2).sum(0)
    np.testing.assert_allclose(target, m.held_a(p, q, end, slots), atol=1e-10, rtol=0)
    return target


def test_native_motion_and_receipt():
    holders, slots = m.n.chart()
    branches = {s: m.flight(s, slots) for s in m.STARTS}
    assert m.STARTS == (144, 176, 435)
    stored = json.loads(m.OUT.read_bytes())
    assert stored == m.report()
    assert stored["gap"] == [holders[194], holders[429]]
    assert [row[:2] for row in stored["supports"]] == [
        [16, 122],
        [142, 165],
        [172, 193],
        [430, 452],
    ]
    held = {
        start: check_contact_schedule(start, data, slots)
        for start, data in branches.items()
    }
    _, z = m.upper(slots)
    upper = sum(
        pi / 4 * abs(z[k] - z[k + 1]) ** 2 for k in range(len(slots)) if slots[k] == 1
    )
    for start, data in branches.items():
        dist = stored["groups"][str(start)]
        drift = np.array(dist["shifts"]) / m.UNIT
        drift *= 1 if start == 435 else -1
        assert min(drift[0]) > 0.19 and max(drift[1]) < -0.176
        if start == 435:
            continue
        np.testing.assert_allclose(
            held[start] + held[435] + upper,
            np.array(dist["held_A_total"]) / m.UNIT,
            atol=6e-9,
            rtol=0,
        )
        # Sum the strict inequalities directly, including ties as misses.
        r = branches[435]
        centres = r[0].sum(1) - 4 * 435
        wider = []
        for stop, col in [(2, 0), (3, 0), (3, 1)]:
            a, b = abs(data[stop][:, col]) ** 2, abs(r[stop][:, col]) ** 2
            positions = data[0].sum(1) - 4 * start
            wider.append(
                sum(
                    a[positions == v].sum() * b[centres > v].sum()
                    for v in np.unique(positions)
                )
            )
        np.testing.assert_allclose(
            wider, np.array(dist["above_nominal"]) / m.UNIT, atol=6e-9, rtol=0
        )
        assert 0.467 < wider[0] < 0.483 and wider[1] > 0.602 and wider[2] < 0.351


def test_supplier_and_packet():
    _, slots = m.n.chart()
    cost, z = m.upper(slots)
    # Uniform component of the upper survives every exchange.
    assert abs(abs(z.sum()) ** 2 - 2) < 1e-12
    assert abs(np.linalg.norm(z) - 1) < 1e-12
    assert np.max(cost) < 0.00344
    assert not np.any(z[:16]) and not np.any(z[123:])
    # Reverse without any measurement in flight.
    for j in reversed(range(14)):
        i = np.flatnonzero(slots == j % 7 + 1)
        x = (z[i] - z[i + 1]) / 2
        assert abs(cost[j] - pi * np.linalg.norm(x) ** 2) < 1e-11
        z[i] += (1j - 1) * x
        z[i + 1] -= (1j - 1) * x
    assert np.linalg.norm(np.r_[z[:20], z[121:]]) < 1e-12
    # Same two-line lower limit as the constant-shape comparison.
    d = json.loads(m.n.OUT.read_bytes())
    a = d["N"]["free"][0]
    first = (
        np.array(a["electric"]) + pi / 2 * sum(map(np.array, a["odd"].values()))
    ) / d["unit"]
    lo = first[:2].mean() - np.linalg.norm(first[[0, 2, 3]] - first[:2].mean())
    assert lo - 4 * 0.00012 > 0.873
    pulse = 4 * sin(pi / 524288) + 0.00001
    assert pulse < 0.000035
    assert pulse + 4 * sin(pi / 524288) < 0.00006
    error = 167 * (pulse + sin(pi / 262144) ** 2) + 0.00012
    recovered = 2 * pulse + 4 * sin(pi / 524288)
    assert recovered < 0.000095 and recovered**2 < 1e-8
    assert 167 * 0.000095 + 0.00024 < 0.017
    receipt = json.loads(m.OUT.read_bytes())
    for start in (144, 176):
        total = np.array(receipt["groups"][str(start)]["total"]) / m.UNIT
        assert np.max(total) + 1e-8 < 0.837
        assert np.max(total) + error + 0.03 < 0.873
        last = max(receipt["groups"][str(start)]["held_A_total"]) / m.UNIT
        assert last + 1e-8 < 0.720561
        assert 0.873 - 0.720561 - 0.006 > 0.146
        assert 0.873 - 0.720561 - 0.006 - 167 * 0.000095 - 0.00024 > 0.130
    assert 0.176 - 2 * (0.004 + 73 * 0.00006) > 0.15


def test_held_involution():
    # Small exact noncommuting control with four distinct prices. The operation
    # is T† W T with W=I-ones/2. Track integer amplitudes times two per use.
    def apply(state):
        out = {}
        for (i, rungs), amplitude in state.items():
            for j in range(4):
                z = list(rungs)
                z[i] += 1
                z[j] -= 1
                assert min(z) >= 0 and max(z) <= 6
                assert i + sum(k * r for k, r in enumerate(rungs)) == j + sum(
                    k * r for k, r in enumerate(z)
                )
                key = j, tuple(z)
                out[key] = out.get(key, 0) + amplitude * (1 if i == j else -1)
        return {k: v for k, v in out.items() if v}

    initial = {(i, (2, 4, 3, 2)): i + 1 for i in range(4)}
    other = apply(initial)
    assert any(min(z) == 1 for _, z in other)
    assert apply(other) == {k: 4 * v for k, v in initial.items()}
