"""Direct retained-pointer test with a terminal blank report and an unread field."""

import argparse
from itertools import product
import json


import numpy as np

from ...row_23.pair_response import measure as native
from ...row_23.released_onset.controls import branch_checks
from .decode import HERE, OWNERS, OPTICS, survey

DIV = 10**12
BITS = list(product((0, 1), repeat=2))
# Two sharp labels and the two complementary phases of a private pointer.
Z = np.eye(2)
X = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
POINTER = [Z, X, X * [1, -1j]]
# The registered return with both private coins. Keep all three ports.
J = native.J[:, 1:]
REMOTE = [Z, J, J * [1, -1j]]


def overlap(gate, sender, receiver, other, n):
    history = []
    for a, b in BITS:
        x = [other] * 3
        x[sender], x[receiver] = a, b
        history.append(gate.free(tuple(x), n))
    g = np.array([[gate.inner(y, x) for y in history] for x in history])
    assert np.linalg.eigvalsh(g).min() > -1e-10
    return g / 4


def counters(rho, axis_r, axis_b):
    # Source word a has a separate private pointer R=a. Terminal operations
    # act on the source, R and B. Independent effects at their own sites.
    m = np.column_stack(
        [
            np.kron(np.kron(J[:, a], POINTER[axis_r][:, a]), REMOTE[axis_b][:, b])
            for a, b in BITS
        ]
    )
    p = np.einsum("ij,jk,ik->i", m, rho, m.conj()).real.reshape(3, 2, -1)
    assert np.min(p) > -1e-11
    np.testing.assert_allclose(
        p.sum(axis=(1, 2)), [0.5, 0.25, 0.25], atol=1e-11, rtol=0
    )
    return np.rint(p * DIV).astype(np.int64).tolist()


def counter_bank(rho, a, b):
    # Two generators plus their product. The complement swaps X and Y.
    return [
        counters(rho, abs(a), 0),
        counters(rho, 0, abs(b)),
        counters(rho, 3 - abs(a), 3 - abs(b)),
    ]


def score(bank, a, b, report=True):
    sa, sb = np.sign([a, b])
    signs = [sa, sb, sa * sb * (1 if abs(a) == abs(b) else -1)]
    corr = []
    for j, counts in enumerate(bank):
        p = np.array(counts) / DIV
        assert abs(p.sum() - 1) < 1e-10
        r = np.array([1, -1])
        m = np.array([1, 1, 1]) if j == 1 or not report else np.array([1, -1, -1])
        q = np.array([1, -1] if j == 0 else [1, -1, -1])
        corr.append(signs[j] * np.einsum("ijk,i,j,k", p, m, r, q))
    return np.array(corr)


def trial(gate, sender, receiver, n, axes):
    # If unavailable, trace the third location before taking any probabilities.
    gs = [overlap(gate, sender, receiver, t, n) for t in (0, 1)]
    if len(axes) == 1:
        gs = [(gs[0] + gs[1]) / 2]
    out = []
    flag = np.equal.outer([0, 0, 1, 1], [0, 0, 1, 1])
    for rho, (a, b) in zip(gs, axes, strict=True):
        unmarked = counter_bank(rho, a, b)
        marked = counter_bank(rho * flag, a, b)
        good = score(unmarked, a, b)
        lost = score(unmarked, a, b, False)
        copied = score(marked, a, b)
        np.testing.assert_allclose(lost, copied, atol=2e-11, rtol=0)
        assert abs(copied[0]) + abs(copied[2]) < 1e-10
        assert (1 + copied.sum()) / 4 <= 0.5 + 1e-11
        assert (1 + good.sum()) / 4 >= good[:2].mean() - 1e-11
        # Ignoring the terminal bit makes even the full joint reports
        # of the pointer and receiver indistinguishable from a copy.
        for x, y in zip(unmarked, marked, strict=True):
            np.testing.assert_allclose(
                np.sum(x, axis=0), np.sum(y, axis=0), atol=5, rtol=0
            )
        out.append([unmarked, marked])
    return out


def collect(mounted):
    f, pairs, meta = native.preparation(
        native.LDC, native.MANIFEST if mounted else None
    )
    assert [list(p["owners"]) for p in pairs] == OWNERS
    gate = native.Instrument(f, pairs)
    studies = list(survey())
    banks = []
    for survey_id, branch in enumerate(studies):
        i, j = branch["pair"]
        for example in branch["tests"]:
            both = []
            for reverse in (0, 1):
                s, r = (j, i) if reverse else (i, j)
                axes = [x[::-1] if reverse else x for x in example["axes"]]
                bank = trial(gate, s, r, example["n"], axes)
                banks.append([survey_id, example["n"], s, r, bank])
                c, bad = [
                    np.mean(
                        [score(x[k], *y) for x, y in zip(bank, axes, strict=True)],
                        axis=0,
                    )
                    for k in (0, 1)
                ]
                expected = 2 * np.mean(example["sharp_success"], axis=0) - 1
                if reverse:
                    expected = expected[::-1]
                np.testing.assert_allclose(c[:2], expected, atol=3e-11, rtol=0)
                assert abs(c[:2].mean() - example["bound"]) < 2e-11
                both.append([(1 + c.sum()) / 4, (1 + bad.sum()) / 4])
            assert abs(both[0][0] - both[1][0]) < 2e-11
            example.update(
                overlap=round(float(both[0][0]), 11),
                dephased=[round(float(x[1]), 11) for x in both],
            )
    summary = dict(
        source={
            k: meta[k]
            for k in [
                "release",
                "seed",
                "manifest_sha256",
                "run_index_sha256",
                "archive_sha256",
                "ldc_sha256",
            ]
        },
        checks=branch_checks(),
        inputs={
            p.name: native.sha(p)
            for p in [
                HERE / "DESIGN.md",
                native.HERE.parent / "released_onset/records.json",
                OPTICS / "visibility.json",
            ]
        },
        contacts=OWNERS,
        studies=studies,
    )
    return summary, dict(denominator=DIV, banks=banks)


def verify(before, now):
    assert len(before["banks"]) == len(now["banks"])
    assert before["denominator"] == now["denominator"] == DIV
    for x, y in zip(before["banks"], now["banks"], strict=True):
        assert x[:4] == y[:4]
        for a, b in zip(x[4], y[4], strict=True):
            for p, q in zip(a, b, strict=True):
                for u, v in zip(p, q, strict=True):
                    np.testing.assert_allclose(u, v, atol=16, rtol=0)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without optimization.")
    cli = argparse.ArgumentParser()
    cli.add_argument("--archive-only", action="store_true")
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    expected, data = collect(not args.archive_only)
    checks, readings = HERE / "comparison.json", HERE / "readings.json"
    if args.write:
        with checks.open("x") as fp:
            fp.write(json.dumps(expected, indent=2) + "\n")
        with readings.open("x") as fp:
            fp.write(json.dumps(data, separators=(",", ":")) + "\n")
    assert json.loads(checks.read_bytes()) == expected
    verify(json.loads(readings.read_bytes()), data)
    print(
        f"{len(data['banks'])} directed pointer banks, including both source reports."
    )
