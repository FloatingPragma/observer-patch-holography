"""Separate readout branches and independent forecast checks."""

from fractions import Fraction as F
import json

import numpy as np

from ... import charts
from . import echo_survey as s


def test_predictions_and_error():
    data = s.report()
    assert json.loads(s.OUT.read_bytes()) == json.loads(json.dumps(data, default=str))
    matched = json.loads(s.n.OUT.with_name("matched_sources.json").read_bytes())
    price = np.array([[F(v) for v in row] for row in matched["switch_matrix"]], object)
    base, slopes = s.model()
    for arm in matched["trials"].values():
        drive = np.array(list(map(F, arm["Y1_Y3"])), object) / 16
        # Use different per-angle factors and unrelated gains on each arm.
        held = []
        for dx, gain in [(-drive, [F(1, 3), F(2, 3)]), (drive, [F(3, 4), F(1, 4)])]:
            ref = base * [F(2, 5), F(3, 7)]
            signal = ref * (1 + slopes @ dx) * np.array(gain)[:, None]
            obs = signal[:, 0] * ref[:, 1] / (signal[:, 1] * ref[:, 0])
            held.append(s.infer(obs))
            assert np.array_equal(held[-1], dx)
        assert list(price @ (held[1] - held[0])) == list(
            map(F, arm["high_minus_low"]["switch"])
        )
    limits = data["bounds"]
    assert limits["minimum_excess"] > 0.00261
    assert limits["determinant_ceiling"] < -4.82
    assert limits["dial_error"] < 0.0033
    assert (
        limits["dial_error"] * max(sum(abs(v) for v in row) for row in price) < 0.000227
    )
    assert (
        max(b for _, b in limits["ratio_ranges"]) * ((1.0006 / 0.9994) ** 2 - 1) < s.ERR
    )


def test_separate_branches():
    # Start with orthonormal singlet columns and reconstruct the powers of
    # the native sweep. Directly sum the two disjoint Lüders histories.
    n = s.n
    w, words, *_ = n.basis()
    q, r = np.linalg.qr(w)
    a, _, den = n.preparation()
    blank = (
        r
        @ (np.asarray(a[0] / den, float) + 1j * np.asarray(a[1] / den, float))
        @ np.linalg.inv(r)
    )
    keys = words @ 3 ** np.arange(8, -1, -1)
    moves = {}
    pulse = np.eye(42, dtype=complex)
    for edge in n.VISITS:
        i, j = map(n.LABELS.index, edge)
        v = words.copy()
        v[:, [i, j]] = v[:, [j, i]]
        perm = np.searchsorted(keys, v @ 3 ** np.arange(8, -1, -1))
        moves[edge] = perm
        pulse = ((np.eye(42) + 1j * (q.T @ q[perm])) / (1 + 1j)) @ pulse

    def drive(k):
        f = np.linalg.matrix_power(pulse, k)
        return (f + f.conj().T) / 2 - f.trace().real * np.eye(42) / 42

    rho = np.stack([blank, *(drive(k) for k in range(1, 15))]) / 42
    ports = charts.booked_generators()[:, :3, :3]
    assert np.linalg.norm(ports[0] @ ports[0].conj()) < 1e-14
    assert any(np.linalg.norm(p - ports[0].conj()) < 1e-14 for p in ports)

    registered = json.loads(n.OUT.with_name("matched_sources.json").read_bytes())
    for idx, (link, (relay, end)) in enumerate(s.LINKS.items()):
        sender, observer = map(n.LABELS.index, link)
        same = words[:, sender] == 0
        table = np.zeros((2, 3, 15))

        def rates(x):
            return np.einsum("ijk,kj->i", rho, x.conj().T @ x).real

        slopes = np.array([float(F(z)) for z in registered["switch_matrix"][idx]])
        for flip in (0, 1):
            p = q * (1 - 2 * flip * same[:, None])
            for edge in n.VISITS[:relay]:
                p = (p + 1j * p[moves[edge]]) / (1 + 1j)
            for decision in (0, 1, 2):
                yes = words[:, observer] == decision - 1
                x = p * yes[:, None]
                if decision:
                    coeff = (-0.3 if decision == 1 else 0.15) * flip
                    np.testing.assert_allclose(
                        rates(x)[[0, 1, 3]],
                        np.r_[1 / 3, coeff * slopes],
                        rtol=0,
                        atol=2e-14,
                    )
                for branch in (x, p - x):
                    for edge in s.GATES[relay:end]:
                        branch = (branch + 1j * branch[moves[edge]]) / (1 + 1j)
                    table[flip, decision] += rates(branch[same])
            # Genuine third port. Evaluate the two answers in all 3^9 words,
            # independently of the smaller inventory calculation and interpolation.
            overlap = (ports[0] @ ports[1]).trace().real
            assert 0.01 < overlap < 0.99 and abs(overlap - 0.5) > 0.01
            v = np.array([np.sqrt(overlap), np.sqrt(1 - overlap), 0])
            full = np.zeros((3**9, 42), complex)
            full[keys] = p
            shape = (3,) * 9 + (42,)
            part = full.reshape(shape).swapaxes(observer, 0)
            yes = np.tensordot(np.outer(v, v), part, axes=1).swapaxes(observer, 0)
            read = 0
            for branch in [yes, full.reshape(shape) - yes]:
                for edge in s.GATES[relay:end]:
                    i, j = map(n.LABELS.index, edge)
                    branch = (branch + 1j * branch.swapaxes(i, j)) / (1 + 1j)
                read = read + rates(branch.swapaxes(sender, 0)[0].reshape(-1, 42))
            _, parallel, orthogonal, half = s.table(link, relay, end, True)[
                flip
            ].astype(float)
            predicted = (
                (1 - overlap) * orthogonal
                + overlap * parallel
                + 2 * overlap * (1 - overlap) * (2 * half - parallel - orthogonal)
            )
            np.testing.assert_allclose(read, predicted, rtol=0, atol=3e-14)
        np.testing.assert_allclose(
            table,
            np.asarray(s.table(link, relay, end, True)[:, :3], float),
            atol=2e-14,
            rtol=0,
        )
        # Earlier reads and a relay delayed through its next turn are blind.
        assert not np.any(s.mixed(s.table(link, relay, end - 1)))
        assert not np.any(s.mixed(s.table(link, relay + 8, end)))
        assert np.all(s.mixed(s.table(link, 0, end - 8))[:, 0] != 0)


def test_hidden_directions():
    ratio, raw, early = s.contrasts()
    for record, mtx, rank in zip(
        s.blind().values(), [ratio, raw, raw.col_join(early)], [2, 10, 12], strict=True
    ):
        k = record["harmonics"]
        assert mtx[:, :k].rank() == rank == k - 2
        price = s.switches()[:, :k]
        assert mtx[:, :k].col_join(price).rank() == k
        for item in record["invisible"]:
            v = list(map(F, item["drive"]))
            assert sum(map(abs, v)) == 1
            assert not any(mtx[:, :k] @ s.sp.Matrix(v))
            delta = price @ s.sp.Matrix(v) / 8
            np.testing.assert_allclose(
                item["switch_delta"], list(map(float, delta)), rtol=1e-14, atol=0
            )
    assert min(abs(z) for z in record["invisible"][0]["switch_delta"]) > 3.2e-5


def test_held_crossing_requirement():
    # A finite prediction only under the shared absolute class-area law.
    data = json.loads(s.OUT.read_text())
    delta = np.array(data["controls"]["through_return"]["invisible"][0]["switch_delta"])
    single = 2 * np.log(2) / 3
    df = -(3 * np.log(3) / 10) * delta / (2 * single)
    np.testing.assert_allclose(df, [1.14151e-5, 2.51376e-5], rtol=0, atol=3e-11)
    for witness in data["controls"]["ratios"]["invisible"]:
        v = np.array(list(map(F, witness["drive"])), object)
        for link, counts in s.LINKS.items():
            a, b = s.mixed(s.table(link, *counts, True))[:2]
            for sign in (-1, 1):
                t = sign * v / 16
                e = a[0] + a[1:5] @ t
                f = b[0] + b[1:5] @ t
                assert e * a[0] > 0 and f * b[0] > 0 and e * b[0] == f * a[0]
