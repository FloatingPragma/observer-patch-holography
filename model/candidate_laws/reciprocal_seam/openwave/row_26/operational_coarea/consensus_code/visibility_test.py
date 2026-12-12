"""Independent tests of receiver-facing price and access claims."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import product
import json
from math import log, isclose

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_26.operational_coarea.consensus_code import (
    visibility as v,
)


def evidence():
    return json.loads((v.HERE / "visibility.json").read_text())


def test_actual_supplier_paths_and_two_controls():
    for panel in evidence()["panels"]:
        x = panel["center"]
        y, b, c = panel["priority"]
        w, _ = v.release(1 if x == 59 else 2, x)
        for route in panel["routes"]:
            sealed = v.enroll(w, x, route["closed"])
            for origin, path in zip((b, c), route["paths_to_B_C"], strict=True):
                assert path[0] == x and path[-1] == origin
                assert len(path) == (6 if route["closed"] == origin else 2)
                for u, z in zip(path, path[1:]):
                    assert z in sealed["peers"][u][sealed["enrolled"][u]]
        a, both = panel["late_B_witness"]
        assert a["version_4_sha256"] == both["version_4_sha256"]
        late = panel["routes"][1]["paths_to_B_C"][0]
        for k, obs in enumerate((a, both)):
            hits = [
                (src, t, value)
                for _, src, t, entries in obs["fifth_messages"]
                for i, value in entries
                if i == b
            ]
            assert hits == [(late[1], 4, k)]
        by_pair = {
            tuple(c["labels"]): set(c["distinguished_by"]) for c in panel["controls"]
        }
        assert "catalog_5" in by_pair[0, 4] and "charge" not in by_pair[0, 4]
        assert "catalog_5" not in by_pair[1, 4] and "charge" in by_pair[1, 4]
        assert by_pair[1, 2] == {"outside"}


def test_archive_ignores_diagnostic_abstentions_and_checks_live_operands():
    for level in (1, 2):
        with np.load(v.run.LAW / "runs" / f"level{level}-seed2026120113.npz") as d:
            peers, back, raw = d["neighbors"], d["reverse"], d["primary_rows"].copy()
        pair = v.engine.native_inputs(peers, back, raw)
        primary = raw[:, 4:7]
        idle = (primary >> 4) == 3
        assert idle.any()
        primary[idle] = 63
        assert pair == v.engine.native_inputs(peers, back, raw)
        a, i = np.argwhere(~idle)[0]
        primary[a, i] ^= 1
        with pytest.raises(ValueError, match="disagree"):
            v.engine.native_inputs(peers, back, raw)


def test_exact_visibility_response_with_calibrated_tickets():
    """Finite probabilities of every retained output with a three-point derivative check."""
    B = (64, 0, 0, 0, -64, 68, -68)
    C = (97, 0, 0, 0, -97, 101, -101)
    charge = (0, 1, 1, 1, 0, -3, -3)
    loads = (0, 1, 1, 1, 1, 1, 2)
    groups = {}
    for m in (-1, 0, 1):
        groups[m] = defaultdict(lambda: defaultdict(int))
        for k, b, c in product(range(3), range(7), range(7)):
            if k == 0 and b:
                continue
            n = (202 + m * B[b]) * (202 + m * C[c])
            full = loads[b], loads[c]
            q = charge[b], charge[c]
            spare = loads[b if k == 2 else c]
            for name, value in {
                "mask": (),
                "catalog_1": spare,
                "catalog_4": spare,
                "catalog_5": full,
                "sealed": full,
                "charge": q,
                "vacancy": b == 0,
                "catalog_5_and_charge": (full, q),
                "outside": (b, c),
            }.items():
                groups[m][name][k, value] += n
    recorded = evidence()["prices"]
    for name, prior in groups[0].items():
        positive = groups[1][name]
        count = sum(prior.values())
        delta = {key: F(positive[key] - groups[-1][name][key], 2) for key in prior}
        d = {
            k: (delta[k] * count - a * sum(delta.values())) / count**2
            for k, a in prior.items()
        }
        var = sum(d[k] ** 2 * count / v for k, v in prior.items())
        shift = sum(v for k, v in d.items() if k[0] == 0)
        assert F(recorded[name]["variance"]["calibrated"]) == shift**2 / var
        kl = sum(
            n
            / sum(positive.values())
            * log(n * count / (sum(positive.values()) * prior[k]))
            for k, n in positive.items()
        )
        assert isclose(kl, recorded[name]["plus_KL_nats"], abs_tol=1e-12)


def test_vacancy_and_charge_prices_are_sharp():
    tables = evidence()["prices"]
    for name, expected in {
        "mask": F(14, 225),
        "catalog_1": F(56, 2025),
        "catalog_5": F(4, 225),
        "outside": F(4, 225),
    }.items():
        assert F(tables[name]["variance"]["vacancy_only"]) == expected
    assert tables["catalog_5_and_charge"]["variance"] == tables["outside"]["variance"]
    assert tables["catalog_4"]["ambiguous_B_vacancy"] == 3
    assert tables["catalog_5"]["ambiguous_B_vacancy"] == 0
    assert tables["catalog_4"]["distinct"] == 9
    assert tables["sealed"]["distinct"] == 21
    assert tables["catalog_5_and_charge"]["distinct"] == 55


def test_attaining_prior_and_correlated_control():
    """Minima at all three access levels with a common physical input bank."""

    def bern(p, q):
        return float(p) * log(p / q) + float(1 - p) * log((1 - p) / (1 - q))

    for r in (F(1, 21), F(2, 7), F(3, 4)):
        x = r / (2 + r)
        mask = bern(x, F(1, 15))
        full = bern(3 * x, F(1, 5))
        early = mask + float((1 - x) / 2) * bern(r, F(1, 7))
        assert mask < early < full
        assert isclose(early, (mask + full) / 2, abs_tol=1e-14)
        for dependent in (False, True):
            # Vary C conditional on B without changing the vacancy event.
            weights = []
            ledgers = [defaultdict(list) for _ in range(4)]
            for k, b, c in product(range(3), range(7), range(7)):
                if k == 0 and b:
                    continue
                cb = F(2 if b == c else 1, 8) if dependent else F(1, 7)
                words = (
                    k,
                    (k, v.load((c, c, b)[k])),
                    (k, v.load(b), v.load(c)),
                    (k, b, c),
                )
                for groups, outcome in zip(ledgers, words, strict=True):
                    groups[outcome].append(len(weights))
                weights.append((r if b == 0 else (1 - r) / 6) * cb)
            costs = [v.divergence(list(groups.values()), weights) for groups in ledgers]
            assert isclose(costs[0], mask, abs_tol=1e-14)
            for observed, minimum in zip(costs[1:], (early, full, full), strict=True):
                assert (
                    observed > minimum + 1e-6
                    if dependent
                    else isclose(observed, minimum, abs_tol=1e-14)
                )
