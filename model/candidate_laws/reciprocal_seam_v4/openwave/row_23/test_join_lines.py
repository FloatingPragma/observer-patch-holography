"""One-port rank test, pulse ambiguity, rigorous angle brackets and leakage."""

import json

import numpy as np
from flint import acb, arb, ctx

from . import join_lines as j

DATA = json.loads(j.OUT.read_bytes())
BANKS = json.loads(j.m.OUT.read_bytes())["active"]
CENTRES = {
    -1: [7028392, 101805656, 233102995],
    -2: [10951750, 102344324, 239752080],
    0: [2853378, 101267709, 226704846],
    -3: [14633121, 102883824, 246642321],
}


def test_single_port_prediction_and_control():
    data = j.report()
    for run, row, bank in zip(data.pop("panels"), DATA["panels"], BANKS, strict=True):
        f = row["field"]
        assert f == bank["field"] == run["field"]
        r, _, rho = j.m.read(bank)
        mu, ctrl = [j.moments(row[k], rho) for k in ("plain", "flip")]
        assert max(abs(mu[:4] - r[:4, 1, 1])) < 2e-10
        assert max(abs(mu[:3] - ctrl[:3])) < 1e-10
        assert 0.496 < abs(mu[3] - ctrl[3]) < 0.5
        for key, seq in zip(("plain", "flip"), (mu, ctrl), strict=True):
            assert abs(np.array(row[key]) - run[key]).max() <= 1
            assert np.linalg.eigvalsh(j.gram(seq[:3]))[0] > 0.072
            vals, weights = j.resolve(seq)
            assert abs(abs(vals) - 1).max() < 1e-9
            assert min(weights.real) > 0.025 and abs(weights.imag).max() < 1e-9
            assert abs(vals ** np.array(j.STOPS)[:, None] @ weights - seq).max() < 1e-9
        assert min(j.resolve(mu)[1].real) > 0.17
        assert (
            abs(-np.angle(j.resolve(mu)[0]) - np.array(CENTRES[f]) / 10**8).max() < 1e-8
        )
        hidden = j.hidden(mu)
        assert 0.79 < min(abs(hidden)) <= max(abs(hidden)) < 0.89
        assert 0.48 < min(-np.angle(hidden)) < 0.62
        assert 1.13 < -np.angle(j.m.memory(r)[2]) < 1.16
        # Two visible ports suffice already at delay two.
        a = r[1]
        loss = 2 - np.linalg.norm(a) ** 2
        second = r[2] - a @ a
        assert abs(np.linalg.norm(second) - loss) < 1e-9
        assert abs(-np.trace(a.conj().T @ second) / loss - j.m.memory(r)[2]) < 1e-9
    assert data == {k: v for k, v in DATA.items() if k != "panels"}


def test_rigorous_sweep_line_brackets():
    with ctx.workprec(120):
        g = arb.pi() / 4
        delta = arb(1) / 6

        def diag(a, b):
            d = (a - b) / 2
            w = (g * g + d * d).sqrt()
            p = acb(0, -g - (a + b) / 2).exp()
            return p * acb(w.cos(), -d * w.sin() / w), p * acb(w.cos(), d * w.sin() / w)

        for f, angles in CENTRES.items():
            s = arb(9 + 6 * f) / 108
            a, b = diag(delta, -s)
            c, d = diag(-s, arb(0))
            tr = a * acb(0, -delta).exp() + b * c + d
            tau = arb.pi() + 2 * (delta - s)

            def sign(h):
                theta = arb(h) / 10**8
                return (tr * acb(0, (tau - theta) / 2).exp()).imag - (
                    (tau - 3 * theta) / 2
                ).sin()

            for angle in angles:
                assert sign(angle - 1) * sign(angle + 1) < 0


def test_unseen_strength_without_a_dimension_cap():
    for row, bank in zip(DATA["panels"], BANKS, strict=True):
        mu = j.moments(row["plain"], j.m.read(bank)[2])
        theta = np.array(CENTRES[row["field"]]) / 10**8
        roots = np.exp(-1j * theta)
        p = np.poly(roots)[::-1]
        q = np.poly(roots[1:])[::-1]
        assert abs(p).sum() < 5.74 and abs(q).sum() <= 4
        assert abs(p.conj() @ j.gram(mu[:4]) @ p) < 1e-9
        assert (q.conj() @ j.gram(mu[:3]) @ q).real > 1.11
        assert np.prod(abs(roots[1:] - roots[0]) + 0.01) < 1.78
        assert np.prod(abs(roots - np.exp(-0.0045j))) > 0.041
    assert 1e-9 + 2.4e-8 * 5.74**2 < 8e-7
    assert 8e-7 / 0.041**2 < 0.00048
    assert (1.109 - 8e-7 / 0.01**2) / 1.78**2 > 0.34
