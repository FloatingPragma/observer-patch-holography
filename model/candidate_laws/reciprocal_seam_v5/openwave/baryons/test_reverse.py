"""Check field selection, orientation, the reverse forecast and its scope."""

import json
from pathlib import Path

import numpy as np
import pytest

from . import reverse as r


def test_coverage_reverse_and_same_route_controls():
    source = r.source
    assert source.PROBES[4] == (5, 1)
    actual = {
        (tuple(tags), f): (homes, n)
        for homes, tags, counts in source.paths()
        for f, n in counts.items()
    }
    expected = {key for key in actual if key[1][-1] == -1}
    seen = set()
    for path, matched, control, j in r.settings():
        seen.add((tuple(path["contacts"]), tuple(matched["outward"])))
        for row in (matched, control):
            fields = tuple(row["outward"])
            key = (tuple(path["contacts"]), fields)
            assert actual[key] == (path["homes"], row["profiles"])
            # Independently regenerate the six input frequencies from the v5 release.
            got = source.observe(path["homes"], path["contacts"], fields, 4)
            assert got == pytest.approx(row["C_inputs"][j], abs=1e-12, rel=0)
    assert seen == expected and len(seen) == 3


def test_bounds_and_receipt():
    raw = r.report()
    saved = json.loads(Path(r.__file__).with_suffix(".json").read_bytes())
    assert raw == saved
    for (_, record, control, j), row in zip(r.settings(), raw["routes"], strict=True):
        for case, name in ((record, "reverse"), (control, "wrong_field")):
            p, lo, hi = row[name]
            inputs = case["C_inputs"][j]
            with r.ctx.workprec(128):
                scaled = r.source.kernel.peel(inputs, r.ERROR)[-1] * r.UNIT / 2
                assert lo < scaled < hi
            assert lo <= p <= hi
        _, lo, hi = row["reverse"]
        assert 249880590 <= lo <= raw["terminal_positive"] <= hi <= 249880841
        assert lo - row["wrong_field"][2] > 350000
    assert raw["terminal_each"] == [raw["terminal_positive"] // 3] * 3


def test_colour_and_link_control():
    law = r.reaction.v
    assert [law.Q[i] for i in (1, 2, 3, 4, 5)] == [1, 1, 1, 0, -3]
    rate = r.report()["terminal_positive"] / r.UNIT
    # At the last visit, the third cut changes from 3 to -1 when a
    # positive goes right, or from -1 to 3 on the reversed launch.
    edges = [(0, 1)]
    for colour in (1, 2, 3):
        for pair, field in (((colour, 5), 3), ((5, colour), -1)):
            source = law.primary(pair, edges, (field,))
            rates = law.distribution(law.release(source, edges, 1))
            assert rates[pair[::-1], (2 - field,)] == pytest.approx(
                2 * rate, rel=0, abs=1e-9
            )
    # An alternative unitary with no exchange on 25,52 is invisible
    # to the calibration. The other two colours would still transfer.
    assert all(set(pair) != {2, 5} for pair in r.source.PROBES.values())
    assert 2 * rate / 3 < 0.167 < rate


def test_nonquadratic_unitary_and_colour_counterexample():
    # Arbitrary phased blocks, with no common price fit. The two directions
    # have different phases but the same transmission probability.
    tags = ((1, 0, 2), (0, 1, 2))
    for order in tags:
        unit = np.eye(4, dtype=complex)
        for i in order:
            c, s = np.cos(0.3 + i / 4), np.sin(0.3 + i / 4)
            block = np.array([[c, 1j * s], [s, -1j * c]])
            step = np.diag(np.exp(1j * np.arange(4) ** 2 / (i + 1)))
            step[i : i + 2, i : i + 2] = block
            unit = step @ unit
        rates = [r.source.kernel.rate(unit, *q) for q in r.source.kernel.QUESTIONS[:6]]
        with r.ctx.workprec(128):
            last = float(r.source.kernel.peel(rates)[2])
        assert last == pytest.approx(abs(block[0, 1]) ** 2, abs=1e-11, rel=0)

        def terminal(altered, gate_block=block):
            total = 0.0
            for word, z in r.reaction.colours():
                gate = np.eye(2) if altered and word[2] == 2 else gate_block
                total += abs(z) ** 2 * abs(gate[0, 1]) ** 2 / 2
            return total

        assert terminal(False) == pytest.approx(last / 2, abs=1e-11, rel=0)
        assert terminal(True) == pytest.approx(last / 3, abs=1e-11, rel=0)
