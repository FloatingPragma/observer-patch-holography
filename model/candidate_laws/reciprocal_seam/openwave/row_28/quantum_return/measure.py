"""Reproduce the actual detector, then predict a joint measurement with the links."""

import json
from itertools import product
import numpy as np

from ....coupled import electric_audit as audit
from ..counted_pool import counted as c
from .price import D, iv, rounded, words


def gram(u):
    z = u.reshape(len(u), -1)
    return z.conj() @ z.T / u.shape[1]


def frames(n):
    old = iv.dps
    iv.dps = 35
    try:
        x, y = rounded(words(), n)
    finally:
        iv.dps = old
    # Exact rounded pairs test all within-count overlaps, including the idle word.
    raw = (x @ x.T + y @ y.T).astype(object) ** 2 + (x @ y.T - y @ x.T).astype(
        object
    ) ** 2
    sub = c.COUNTS[:, None] == c.COUNTS
    assert min(raw[sub]) * 100 > (39 if n == 5 else 15) * D**4
    return (x + 1j * y) / D


def attach(turn, n, branch, top):
    """Orthogonal basis for stock, reference and exact operated-link labels."""
    if n == 5:
        q = audit.CHARGE_THIRDS[1:6]
        allocated = [(k, i, q[k] - q[i]) for k, i in product(range(5), repeat=2)]
    else:
        q = audit.CHARGE_THIRDS[4:6]
        before = audit.CHARGE_THIRDS[6 if top else 0]
        allocated = []
        for k, i in product(range(2), repeat=2):
            f = q[i] - before
            shift = q[k] - q[i]
            label = (f + shift,) if branch == "same" else (f, shift)
            allocated.append((k, 1 - i, *label))
    assert len(set(allocated)) == n * n
    value = np.zeros((len(turn), n * n), complex)
    for index, (k, r, *_) in enumerate(allocated):
        i = r if n == 5 else 1 - r
        value[:, index] = (-1 if n == 2 and i == 1 else 1) * turn[
            :, k + 5 - n, i + 5 - n
        ]
    return value / np.sqrt(n)


def chance(z):
    # Two pure alternatives. Equal-prior optimal test equalizes both successes.
    return float((1 + np.sqrt(max(0.0, 1 - z))) / 2)


def direct(rows, links, charts, pulses, n, trials, count, branch="held"):
    selected = []
    states = []
    for a in np.flatnonzero((rows[:, 22] == 1) & (rows[:, 2] == (1 if n == 5 else 2))):
        b = links[a, rows[a, 23]]
        kind = "held" if n == 5 else ("same" if links[a, rows[a, 3]] == b else "other")
        if kind != branch:
            continue
        chart_id = int(rows[a, 24])
        raw = pulses[list(trials)] @ charts[chart_id]
        pair = 1
        for arm in [raw, charts[chart_id].conj().T @ raw]:
            u = attach(arm, n, branch, rows[a, 0] == 2)
            pair *= np.vdot(*u)
        selected.append([int(a), int(b), chart_id, int(rows[a, 0])])
        states.append(pair)
        if len(states) == count:
            break
    assert len(states) == count
    z = abs(np.cumprod(states)) ** 2
    assert chance(z[-1]) > 0.99 and chance(z[-2]) < 0.99
    # Build the full span of the two returned words in orthonormal coordinates.
    y = np.prod(states)
    u = np.array([1.0, 0.0])
    v = np.array([y, np.sqrt(1 - abs(y) ** 2)])
    _, basis = np.linalg.eigh(np.outer(u, u) - np.outer(v, v.conj()))
    for x, i in ((u, 1), (v, 0)):
        assert abs(abs(np.vdot(basis[:, i], x)) ** 2 - chance(z[-1])) < 1e-10
    return dict(
        sources_receivers_chart_load=selected,
        commands=trials,
        success_by_number_of_grants=[round(chance(x), 8) for x in z],
    )


def acquire():
    assert c.digest(c.RUNS / "manifest.json") == c.SMALL
    lengths, held, formed = c.tables()
    pilots = []
    for run in json.loads((c.RUNS / "manifest.json").read_bytes())["runs"]:
        pilots.append(c.grant_pilot(run, lengths))
        with np.load(c.RUNS / f"level{run['level']}-seed2026120113.npz") as data:
            rows, links = data["primary_rows"], data["neighbors"].astype(int)
        # Necessary local envelopes on the same booked competition.
        for a in np.flatnonzero(rows[:, 22] == 1):
            b = links[a, rows[a, 23]]
            assert b == (a | 3 if a % 4 != 3 else a - 3)
            if rows[a, 2] == 2:
                assert a % 4 != 3 and a < links[a, rows[a, 3]]
                assert any(
                    v > a and abs(int(rows[v, 0]) - int(rows[a, 0])) == 2
                    for v in links[a]
                )
            else:
                assert rows[a, 0] == 1 and rows[b, 2] != 2
                for i, v in enumerate(links[b]):
                    if v == a or abs(int(rows[b, 0]) - int(rows[v, 0])) != 2:
                        continue
                    rev = links[v].tolist().index(b)
                    if rows[b, 7] & (1 << i) and rows[v, 7] & (1 << rev):
                        assert any(
                            int(rows[j, 0]) == int(rows[b, 0])
                            for j in links[v]
                            if j != b
                        )
    assert pilots[-1]["level"] == 4
    charts, pulses = audit.operator_state_tables()
    assert len(charts) == 120 and len(pulses) == 157
    blades = np.array([np.asarray(b.evalf(), complex) for _, b in audit.probe_blades()])
    pauli = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
    axes = np.array([np.kron(a, b) for a in pauli for b in pauli])
    G = {}
    for n in (5, 2):
        x = frames(n)
        G[n] = gram(pulses[:, 5 - n :, 5 - n :]) ** 2
        assert abs(x.conj() @ x.T - G[n]).max() < 3e-7
    for k, chart in enumerate(charts):
        raw = pulses @ chart
        total = {5: 1, 2: 1}
        for arm, u in enumerate((raw, chart.conj().T @ raw)):
            np.testing.assert_allclose(
                audit.held_pointers(u, blades), held[k, :, :, arm], atol=1e-10, rtol=0
            )
            for n in total:
                total[n] = total[n] * gram(u[:, 5 - n :, 5 - n :])
            for same, top in product([False, True], repeat=2):
                ref = formed[k, :, :, arm].reshape(157, 3, 3).copy()
                if not same:
                    ref[:, :, :2] = 0.5
                test = (1 + audit.weak_pointers(u, axes, top, same)) / 2
                np.testing.assert_allclose(test, ref, atol=1e-10, rtol=0)
        for n in total:
            np.testing.assert_allclose(total[n], G[n], atol=1e-10, rtol=0)
    # Selected after screening same-count pairs. An X blade alone is fair
    # throughout on held data. On formed data take the active X axis.
    assert (held[:, :, 22] == 0.5).all() and (formed[:, :, :3] == 0.5).all()
    probes = [direct(rows, links, charts, pulses, 5, [25, 49], 4)]
    for kind in ("same", "other"):
        probes.append(direct(rows, links, charts, pulses, 2, [32, 149], 2, kind))
    return dict(
        small_manifest=c.SMALL,
        table=c.TABLE,
        pilots=pilots,
        within_count_squared_overlap_strict_lower=[0.38999, 0.14999],
        count_class_size=[int((c.COUNTS == k).sum()) for k in [0, 1, 11, 2]],
        controls_held_same_other=probes,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(json.dumps(acquire(), indent=2))
