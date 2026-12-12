"""Check detectability in a separate normal-mode calculation."""

import json
from math import expm1
import numpy as np
import pytest
from . import read as r


def test_receipt():
    assert r.record() == json.loads((r.HERE / "record.json").read_bytes())


def test_modes_among_all_openings():
    data = json.loads((r.HERE / "record.json").read_bytes())
    edges, _, c = r.G.setup()
    g = c.T @ c
    vals, V = np.linalg.eigh(g)
    W = (V * np.sqrt(vals - vals**2 / 36)) @ V.T
    Z = g / 6 + 1j * W
    for test in data["stations"]:
        n = test["age"]
        S = [f for f, j, o in test["listeners"]]
        H = sorted(set(range(27)) - set(S) - {2})
        for f, j, o in test["listeners"]:
            assert (
                o in edges[j]
                and c[j, f] ** 2 == c[j] @ c[j] == 1
                and j not in r.G.SOURCES
            )
            assert c[71, f] == 0
        # Starting from each of the six signed openings, step E and B directly.
        responses = {}
        for src in json.loads(r.G.ray.MODES.read_bytes())["sharp"]["strict_seams"]:
            s = src["edge"]
            e = np.zeros(len(edges))
            e[s] = src["nonzero"]
            p = np.zeros(len(g))
            responses[s] = []
            for k in range(1, n + 2):
                p -= c.T @ e / 3
                e += c @ p / 3
                q = np.array([c[j, f] * e[j] for f, j, o in test["listeners"]])
                responses[s].append(p[S] - Z[np.ix_(S, S)] @ q)
                if s == 71 and k < n:
                    assert not q.any() and not p[S].any()
        for case in test["rows"]:
            B = list(Z[np.ix_(H, S)])
            B.extend(
                row for s in case["cancel"] for row in responses[s][:n] if row.any()
            )
            _, singular, right = np.linalg.svd(np.array(B), full_matrices=True)
            assert min(singular) > 1e-8
            vecs = right[len(singular) :].conj().T
            assert vecs.shape[1] == case["dimension"]
            # Normalize all accessible vacuum oscillators simultaneously.
            M = vecs.conj().T @ W[np.ix_(S, S)] @ vecs
            basis = vecs @ np.linalg.inv(np.linalg.cholesky(36 * M).conj().T)
            np.testing.assert_allclose(basis.T @ Z[np.ix_(S, H)], 0, atol=1e-12)

            def click(sig):
                return -expm1(-(np.linalg.norm(sig @ basis) ** 2))

            pred = case["probability"][0] / r.REPORT
            assert click(responses[71][n - 1]) == pytest.approx(
                pred, rel=5e-6, abs=2e-20
            )
            for bits in r.flight.WORDS:
                if any(
                    bit
                    for bit, j in zip(bits, r.G.SOURCES)
                    if j != 71 and j not in case["cancel"]
                ):
                    continue
                for k in range(n):
                    signal = sum(
                        bit * responses[j][k] for bit, j in zip(bits, r.G.SOURCES)
                    )
                    if k < n - 1 or not bits[2]:
                        assert click(signal) < 1e-27
                    else:
                        assert click(signal) == pytest.approx(pred, rel=5e-6, abs=2e-20)
            if 114 in case["cancel"]:
                # Opening 114 on its own can trigger after the promised interval.
                assert click(responses[114][n]) > 1e-15


def test_export_reaction():
    data = json.loads((r.HERE / "record.json").read_bytes())
    _, _, c = r.G.setup()
    for case in data["stations"]:
        S = [f for f, _, _ in case["listeners"]]
        e = np.zeros(len(c))
        e[71] = -3
        q = np.zeros(c.shape[1])
        b = q.copy()
        for k in range(case["age"]):
            b -= c.T @ e / 3
            q += b / 3
            e += c @ b / 3
        E = e - c[:, S] @ q[S]
        B = b.copy()
        B[S] = 0
        for answer in case["export_reaction"]:
            assert E[71] - e[71] == pytest.approx(float(r.Q(answer)), abs=1e-14)
            for field, flux in ((E, B), (e, b)):
                flux -= c.T @ field / 3
                field += c @ flux / 3
