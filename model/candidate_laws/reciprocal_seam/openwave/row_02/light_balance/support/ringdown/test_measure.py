"""Cross-check both contacts and the failed extra-face calibration independently."""

from fractions import Fraction as F
import json

import pytest
import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_02.light_balance.support.ringdown import (
    measure as m,
)

DATA = json.loads(m.OUT.read_text())


def test_six_readings_and_direct_balance():
    assert m.run() == DATA
    direct = m.openings.run()
    assert DATA["receipts_sha256"] == direct["receipts_sha256"]
    for row, result, arm in zip(
        DATA["contacts"], DATA["results"], direct["arms"], strict=True
    ):
        assert row["x"] == result["vacant"] == arm["vacant"]
        assert row["traces"]["0"] == [arm["prior"]] * 3
        assert result["no_transfer"]["radiation"] == "0"
        hit = next(r for r in arm["outcomes"] if r["change_thirds"] == 3)
        assert result["transfer"]["radiation"] == hit["radiation"] == "1/14"
        for name in ("field_change", "stationary_change"):
            assert result[name] == hit[name]
        # A constant background cannot supply an oscillation. Doubling the
        # displacement at a different baseline quadruples the inferred work.
        shifted = [2 * F(e) - 7 for e in row["traces"]["3"]]
        assert m.decode(shifted, row["kicks"][0])["radiation"] == "2/7"


def test_exact_response_and_scope():
    charts = json.loads(m.support.OUT.read_text())["charts"]
    for idx, c in enumerate((charts[0], charts[3])):
        links = [(a, b) for a, b, _ in c["links"]]
        faces = [set(m.support.walk(f)) for f in c["faces"]]
        M = sp.Matrix(
            [[int((a, b) in f) - int((b, a) in f) for f in faces] for a, b in links]
        )
        L = M.T * M
        T = 2 * sp.eye(L.rows) - L / 9
        for row in DATA["contacts"]:
            j = links.index((DATA["source"], row["x"]))
            u = M[j, :].T
            response = [
                -6 * u.dot(p * u) for p in (sp.eye(L.rows), T, T * T - sp.eye(L.rows))
            ]
            kicks = row["kicks"][idx]
            assert list(map(str, response)) == kicks
            if idx:
                assert m.calibration(kicks) == (F(11, 9), F(-2, 27))
                with pytest.raises(ValueError, match="frequency"):
                    m.decode(row["traces"]["3"], kicks)
                continue
            assert L * u == 7 * u
            initial = sp.Rational(c["links"][j][-1]) + 3
            assert row["traces"]["3"] == list(
                map(
                    str,
                    [
                        initial,
                        initial - 3 * u.dot(u) / 9,
                        initial - 3 * u.dot((T + sp.eye(3)) * u) / 9,
                    ],
                )
            )
            # Another radiation pattern with positive work is invisible here.
            dark = M * sp.ones(3, 1)
            assert dark.dot(dark) == 12 and dark[j] == 0 and M * M.T * dark == 4 * dark
    with pytest.raises(ValueError, match="No response"):
        m.decode([0, 0, 0], [0, 0, 0])
