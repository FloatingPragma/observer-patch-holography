"""Read all signed endpoints, reconstruct the ten columns, test two unused routes."""

import json
import numpy as np

from ..mobile_response import bound
from .measure import ARMS, HERE, MASK, UNIT, c
from .moments import bracket


def forecast(b, step, cut=40):
    # No driven data in the prediction.
    n = np.arange(-cut, cut + 1)
    w, r = np.divmod(n[:, None], 10)
    m = w + (np.arange(10) < r)
    hop = np.diag(np.full(2 * cut, -0.5), 1)
    e, v = np.linalg.eigh(
        hop + hop.T + np.diag([float(bound.potential(int(x), b)) for x in n])
    )
    gap = e[1:] - e[0]
    mat = v[:, 1:].T @ (v[:, :1] * m)
    u = np.arange(step / 2, 64, step)
    weights = step * np.exp(-0.2 * u) @ np.sin(np.outer(u, gap))

    def response(f):
        return np.eye(10) - 2 * (mat.T * f) @ mat

    return response(weights), response(1 / gap)


def modes(C):
    rows = []
    for k in range(6):
        u = np.exp(2j * np.pi * k * np.arange(10) / 10) / np.sqrt(10)
        q = (
            u.real[:, None]
            if k in (0, 5)
            else np.column_stack([u.real, u.imag]) * np.sqrt(2)
        )
        np.testing.assert_allclose(q.T @ q, np.eye(q.shape[1]), atol=1e-12)
        value = (u.conj() @ C @ u).real
        spread = np.linalg.eigvalsh(q.T @ (C + C.T) @ q / 2)
        rows.append(
            [k, value, np.linalg.norm(C @ u - value * u), spread[0], spread[-1]]
        )
    return np.array(rows)


def transfer(arms, b):
    # Only the six design drives enter the reconstruction.
    def pick(bias, j):
        return arms[bias][ARMS.index(j)]

    cols = [np.zeros(10)]
    for j in range(1, 11):
        if j in (1, 2, 4, 5, 7, 10):
            cols.append(pick(b, j))
        else:
            cols.append(pick(b, 10) - pick(-b, 10 - j)[::-1])
    return np.diff(cols, axis=0).T


def direct(arm, C):
    # Added after examining the traces. Pick a phase needing no inferred drive.
    rows = []
    for k in range(1, 5):
        v = np.cos(2 * np.pi * k * (np.arange(10) - 2.5) / 10)
        weights = (v - np.r_[v[1:], 0])[np.array(ARMS) - 1]
        np.testing.assert_allclose(weights @ MASK, v, atol=1e-14)
        output = weights @ arm
        np.testing.assert_allclose(output, C @ v, atol=2e-7, rtol=0)
        rows.append(round(float(output @ v / (v @ v)), 8))
    return rows


def decode(data):
    assert data["arms"] == ARMS and data["scale"] == UNIT
    assert data["extra_gates_sha256"] == c.digest(HERE / "gates.json")
    assert all(data[k] == v for k, v in c.inputs().items())
    table = {}
    for record in data["histories"]:
        b, cut, s, d = (record[key] for key in ("bias", "cut", "step", "denominator"))

        def scaled(key):
            return np.array(record[key]) * d / UNIT

        for clear, closed in [("mobile", "with_write"), ("zero_drive", "frozen")]:
            np.testing.assert_allclose(
                scaled(clear) - scaled(closed), MASK, atol=5e-9, rtol=0
            )
        p = scaled("winding_counts") / d
        n = np.arange(-cut, cut + 1)
        assert abs(sum(p) - 1) < 5e-11 and min(p) >= 0
        assert abs(sum(scaled("zero_drive")) / d + 10 * b - 3 * (p @ n)) < 1e-9
        measured = p @ (n * n) - (p @ n) ** 2
        interval = bracket(abs(b))
        assert interval["variance"][0] < measured < interval["variance"][1]
        for k, (a, z), _, _ in interval["k_total_line_static"]:
            form = p @ np.exp(2j * np.pi * k * n / 10)
            assert a < (1 - abs(form) ** 2) / (4 * np.sin(np.pi * k / 10) ** 2) < z
        assert (b, cut, s, d) not in table
        table[b, cut, s, d] = scaled("zero_drive") - scaled("with_write")
    assert len(table) == 24
    out = []
    for cut in (24, 32):
        for s in (0.25, 0.125):
            arms = {
                b: 2 * table[b, cut, s, 4000] - table[b, cut, s, 2000]
                for b in (-1, 0, 1)
            }
            for b in arms:
                C = transfer(arms, b)
                weak, static = forecast(b, s)

                def mx(x):
                    return float(abs(x).max())

                errors = dict(
                    held=mx(MASK @ C.T - arms[b]),
                    whole=mx(C @ np.ones(10) - arms[b][-1]),
                    grid=mx(C - weak),
                    reciprocity=mx(C - C.T),
                    width=mx(table[b, cut, s, 4000] - table[b, cut, s, 2000]),
                    cut=max(
                        mx(table[b, cut, s, d] - table[b, 32, s, d])
                        for d in (2000, 4000)
                    ),
                )
                m = modes(C)
                st = modes(static)
                proof = bracket(abs(b))
                for i, (_, _, _, (lo, hi)) in enumerate(
                    proof["k_total_line_static"], 1
                ):
                    assert lo < 1 - st[i, 1] < hi
                reduction = 1 - m[:, 1]
                assert np.all(np.diff(reduction) < 0)
                crossed = int(np.flatnonzero(2 * reduction < reduction[0])[0])
                assert (
                    max(errors[k] for k in ("held", "whole", "reciprocity", "cut"))
                    < 1e-7
                )
                assert errors["grid"] < 3e-6 and errors["width"] < 0.00025
                assert crossed == proof["static_half"]
                out.append(
                    dict(
                        bias=b,
                        cut=cut,
                        spacing=s,
                        first_half_bin=crossed,
                        direct_cosine=direct(arms[b], C),
                        errors={k: round(x, 10) for k, x in errors.items()},
                        bin_coefficient_mixing_min_max=m.round(8).tolist(),
                        static=st[:, 1].round(8).tolist(),
                    )
                )
    return dict(infinite_ladder=[bracket(i) for i in (0, 1)], comparisons=out)


if __name__ == "__main__":
    print(
        json.dumps(decode(json.loads((HERE / "records.json").read_bytes())), indent=2)
    )
