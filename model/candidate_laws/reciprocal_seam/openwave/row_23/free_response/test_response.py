"""Recover the vacuum bit from independent dynamics and test the loss bound."""

import json
from itertools import product

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.row_23.free_response import (
    study as p,
)


def test_replay():
    assert p.run() == json.loads(p.FILE.read_text())


def test_graph_and_reciprocity():
    t, c, area, _, _, _ = p.acquire.chart(1)
    # The strict step starts with a sharp electric impulse, zero magnetic.
    C = c.toarray()
    k, V = np.linalg.eigh((C / area) @ C.T)
    k, V = k[-26:], V[:, -26:]
    nu = np.sqrt(k * (1 - k / 36))
    data = json.loads(p.FILE.read_text())
    u = data["unit"]
    np.testing.assert_allclose(
        np.arccos(1 - k / 18), np.array(data["frequencies"]) / u, atol=1e-12, rtol=0
    )
    lower = np.diag(np.sqrt(np.arange(1, 18)), 1)
    for r in data["readings"]:
        j = t.seams.index(tuple(r["owners"]))
        occ = V[j] ** 2 / (4 * nu)
        A = sum(occ)
        np.testing.assert_allclose(
            np.add.reduceat(occ, [0, 3, 9]),
            np.array(r["band_occupation"]) / u,
            atol=1e-12,
            rtol=0,
        )
        assert abs(2 * nu @ occ / 2 - r["extra_energy"] / u) < 1e-12
        # Rotate all modes into the impulse direction and its complement.
        D = expm(np.sqrt(A) * (lower.T - lower))
        np.testing.assert_allclose(D[:7, :7] ** 2, D[:7, :7].T ** 2, atol=1e-14)
        z = np.exp(1j * np.repeat(r["angles"], [3, 6, 17]) / u)
        assert abs(z @ occ) < 1e-12
        for label, eta in [
            ("ordinary", np.zeros(26)),
            ("fast", np.r_[np.zeros(9), np.full(17, 0.02)]),
        ]:
            q = r["tests"][label]
            for name, vec in [("matched", np.ones(26)), ("dark", z)]:
                # Orthogonal direction always leaves a quantum. The
                # environmental path is incoherent with the visible mode.
                lost = eta @ occ / A
                active = abs((np.sqrt(1 - eta) * occ) @ vec / A) ** 2
                predicted = (lost * abs(D[0, 0]) ** 2 + active * abs(D[0, 1]) ** 2) / 2
                assert abs(predicted - q[name] / u) < 1e-12
            c0 = (sum(eta) * D[0, 0] ** 2 + (1 - eta) @ occ / A * D[0, 1] ** 2) / 52
            assert abs(c0 - q["mixed"] / u) < 1e-12
        assert abs(D[1, 0] ** 2 / 2 - r["spontaneous"] / u) < 1e-12


def test_overlapping_services():
    # Keep the collar record and final words, discard all intermediate
    # branches when checking history identifiability.
    final = {}
    for labels in product(range(7), repeat=4):
        queue = [(labels, (), ())]
        for j in (0, 2, 1):
            nxt = []
            for words, mem, path in queue:
                for x in p.repair_terms(*words[j : j + 2]):
                    nxt.append(
                        (
                            words[:j] + (x.left, x.right) + words[j + 2 :],
                            (*mem, x.collar),
                            (*path, x.flux),
                        )
                    )
            queue = nxt
        for w, m, z in queue:
            assert (w, m) not in final
            final[w, m] = labels, z


def test_dense_loss():
    rng = np.random.default_rng(1071)
    for _ in range(20):
        q = np.linalg.qr(rng.normal(size=(52, 26)) + 1j * rng.normal(size=(52, 26)))[0]
        a = rng.normal(size=26) * 0.05
        A = a @ a
        assert 0 < A < 1
        # Concatenate the vacuum amplitudes with orthogonal lost labels.
        probs = (
            np.linalg.norm(np.vstack([a @ q[:26], q[26:]]), axis=0) ** 2
            * np.exp(-A)
            / 2
        )
        excess = sum(probs) - A * np.exp(-A) / 2
        assert np.linalg.norm(q[26:]) ** 2 <= 2 * np.exp(A) * excess / (1 - A)


def test_emission_and_trace_limit():
    old = json.loads(
        (p.FILE.parents[2] / "row_04/passive_origin/result.json").read_bytes()
    )
    data = json.loads(p.FILE.read_text())
    unit = data["unit"]
    for z, v in zip(data["readings"], old["records"], strict=True):
        assert z["owners"] == v["owners"]
        assert abs(z["spontaneous"] / unit - v["unclosed_any_one"]) < 6e-11
        native = z["tests"]["ordinary"]
        h = z["tests"]["hidden"]
        A = -np.log(2 * native["vacuum"] / unit - 1)
        assert h["dark"] == native["dark"] == 0
        assert abs(h["matched"] / unit - (0.02 + 0.98 * A) * np.exp(-A) / 2) < 1e-12
        assert abs(h["mixed"] * 26 - h["matched"]) <= 14
        assert h["trace_ceiling"] == h["loss_trace"] + 1 == data["loss"] + 1
        for t in z["tests"].values():
            assert t["trace_ceiling"] >= t["loss_trace"]
        for x, y in product([-1, 1], repeat=2):
            P = (native["mixed"] + x * data["error"]) / unit
            B = -np.log(2 * (native["vacuum"] + y * data["error"]) / unit - 1)
            assert (
                (52 * np.exp(B) * P - B) / (1 - B) < z["trace_limit"] / unit < 0.0000582
            )
