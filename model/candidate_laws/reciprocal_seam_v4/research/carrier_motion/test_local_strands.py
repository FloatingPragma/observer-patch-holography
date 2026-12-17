"""Independent native tests of both endpoint comparisons."""

import json

import numpy as np
from flint import arb
from scipy.linalg import expm

from . import local_strands as l
from .test_motion import same, saved


def test_receipt():
    result = l.make()
    same(json.loads(json.dumps(result)), saved("local_strands"))
    assert result["target_determinant_lower"] > 6.66e-13
    for q in result["homes"]:
        assert q["fraction_lower"] > 0.17657267
        bit = q["one_bit"]
        t = np.array(bit["tickets"])
        r = np.array(q["local_marginals"])
        frequency = abs(t) @ np.where(t > 0, r, 1 - r) / bit["mass"]
        assert frequency > bit["plane_threshold"] + 0.037
        score = (bit["intercept"] + t[t < 0].sum() + bit["mass"] * frequency) / bit[
            "scale"
        ]
        assert abs(score - q["predicted_total"]) < 1e-9
        assert q["coarse_fraction_lower"] > 0.04849
        assert q["maximum_placement_gain"] < 10.197
        assert q["every_symmetric_effect_gain"] < 533
        assert q["reserve_150_max"] < 1.9e-11
        assert q["dephased_launch_disagreement"] > 0.0368
        assert max(q["count_discrepancies"]) < result["reserved_error"]


def test_only_single_bit_means():
    held = saved("strand_clock")["held"]
    for home in "AE":
        data = {
            "labels": held["labels"],
            "pair_probabilities": {
                t: [
                    value if home not in label else None
                    for value, label in zip(
                        held["pair_probabilities"][t], held["labels"], strict=True
                    )
                ]
                for t in l.LAGS
            },
        }
        assert all(
            abs(x - y) < arb("1e-14")
            for x, y in zip(l.clicks(data, home), l.clicks(held, home), strict=True)
        )


def test_unseen_coherences_native_and_missing_label():
    s, w, event, _ = l.law.apparatus()
    U = np.eye(120)
    for layer in s.layers:
        U = expm(-1j * s._generator(layer)) @ U
    idx = np.flatnonzero(event == l.law.ZERO)
    V = np.eye(120)[:, idx]

    def effect(a, mask):
        return a[mask].conj().T @ a[mask]

    I = np.eye(4)
    sites = (0, 4)
    probes = [[I] for _ in sites]
    second = [[] for _ in sites]
    goals = []
    for k in range(1, 16):
        V = U @ V
        for p, i in enumerate(sites):
            if k in l.LAGS:
                probes[p].append(effect(V, w[:, i] == 1))
            second[p].append(effect(V, w[:, i] == 2))
        if k in l.law.RETURNS:
            g = l.law.GROUPS[l.law.RETURNS.index(k)]
            goals.append(effect(V, np.isin(np.minimum(event, l.law.REVERSE[event]), g)))

    def rank(rows):
        x = np.array(rows).reshape(len(rows), -1)
        return np.linalg.matrix_rank(np.c_[x.real, x.imag], tol=1e-10)

    for i, p in enumerate(saved("local_strands")["homes"]):
        assert rank(probes[i]) == 8
        assert rank(probes[i] + second[i][6:14]) == 16
        assert rank([I] + second[i]) == 16
        weights = np.array(p["weights_hits_and_total"])
        predicted = np.einsum("ts,sij->tij", weights, np.array(probes[i]))
        # Every entry, including inter-order coherences.
        assert abs(predicted[:-1] - goals).max() < 1e-12
        assert abs(predicted[-1] - sum(goals)).max() < 1e-12
        for r in range(1, 8):
            lost = probes[i][:r] + probes[i][r + 1 :]
            assert rank(lost + [sum(goals)]) == 8
        assert max(abs(m[0, 0] - m[2, 2]) for m in probes[i]) < 1e-12
        assert max(abs(m[0, 0] - m[2, 2]) for m in second[i]) > 0.05
