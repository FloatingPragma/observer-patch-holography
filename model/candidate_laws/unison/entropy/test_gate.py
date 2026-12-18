"""The gate count, the copy of the law it reruns and the two biased controls."""

import json
import math
from pathlib import Path

import numpy as np
import pytest
from scipy import stats

from model.candidate_laws.unison import candidate
from model.candidate_laws.unison.entropy import gate
from model.candidate_laws.unison.round_screen import law

SAVED = json.loads(Path(gate.__file__).with_suffix(".json").read_text())
RECORDS = Path(law.__file__).parent / "records"
# Families whose labels come from the load journals alone.
JOURNAL_ONLY = ("holder", "kind", "slot", "neighbours", "pass")


def _saved(name):
    return next(s for s in SAVED["spheres"] if s["run"] == name)


def _matches_stored(log, tape, book, folder):
    """Journal bytes exactly. Meter floats and the hashes over them depend on the BLAS
    build through the supplied chart, so floats get a tolerance and the roots are left
    to gate.json, whose byte comparison was made against the release."""
    _, stored_tape, stored_book = gate.load(folder)
    text = json.dumps(log, sort_keys=True, separators=(",", ":")) + "\n"
    assert text.encode() == (folder / "home.json").read_bytes()
    assert set(tape) == set(stored_tape)
    for k in tape:
        np.testing.assert_allclose(tape[k], stored_tape[k], rtol=1e-9, atol=1e-9)
    for k in ("hand", "seal", "passes"):
        assert np.array_equal(book[k], stored_book[k])


def _left(p, m):
    p = np.asarray(p, float)
    return float(-(p * np.log(p)).sum() + (p * -np.log(m)).sum())


def test_identity_for_every_reweighting_on_balanced_counts():
    rng = np.random.default_rng(7)
    for n00, k in rng.integers(1, 10**6, size=(50, 2)):
        c = dict(R0J0=int(n00), R0J1=0, R1J0=int(k), R1J1=int(k))
        q, m, cj, left, ceiling = gate.sides(*(c[x] for x in gate.CELLS))
        assert cj[0] == pytest.approx(cj[1], rel=1e-14)
        for t in rng.uniform(0.01, 0.99, 5):
            p = np.array([1 - t, t])
            relative = float((p * np.log(p / q)).sum())
            assert _left(p, m) == pytest.approx(-math.log(cj[0]) - relative, abs=1e-12)
        assert left == pytest.approx(ceiling, abs=1e-12)
        row = gate.identity(c)
        assert row["defect"] == 0
        assert abs(row["left_minus_fair_right"]) < 1e-12


def test_defect_is_the_lean_residual_and_the_slope_at_q():
    rng = np.random.default_rng(8)
    for p0, p1, m0, m1 in rng.uniform(0.01, 1, size=(100, 4)):
        lhs = (math.log(p0) - math.log(p1)) + (-math.log(m1) + math.log(m0))
        assert lhs == pytest.approx(math.log(p0 * m0) - math.log(p1 * m1), abs=1e-12)
    c = dict(R0J0=5000, R0J1=0, R1J0=70, R1J1=50)
    q, m, _, _, _ = gate.sides(*(c[x] for x in gate.CELLS))
    row = gate.identity(c)
    assert row["defect"] == pytest.approx(math.log(70 / 50))
    h = 1e-6
    slope = (_left([q[0] - h, q[1] + h], m) - _left([q[0] + h, q[1] - h], m)) / (2 * h)
    assert slope == pytest.approx(row["defect"], rel=1e-6)
    assert row["ceiling_minus_left"] > 0


def test_offset_moves_the_split_probability_by_the_stated_amount():
    for bias in (gate.REVERSAL, gate.ENDPOINT, 0.1):
        off = gate.offset_for(bias)
        assert stats.norm.cdf(off / math.sqrt(4 / law.S)) == pytest.approx(0.5 + bias)
    assert gate.offset_for(0.0) == 0


@pytest.mark.parametrize("level, seed", [(0, 1801), (1, 1802)])
def test_copy_reproduces_the_law(level, seed):
    mine = gate.settle(level, seed)
    theirs = candidate.simulate(level, seed, meter=law.Arc([(1, None, law.PULSE)]))
    assert json.dumps(mine[0], sort_keys=True) == json.dumps(theirs[0], sort_keys=True)
    for a, b in zip(mine[1:], theirs[1:]):
        assert set(a) == set(b)
        for k in a:
            assert a[k].dtype == b[k].dtype and a[k].tobytes() == b[k].tobytes()


@pytest.mark.parametrize("seed", [1801, 1802, 1803])
def test_repository_records_give_the_release_counts(seed):
    """The stored Arc records at these seeds carry no pulse. Their journals equal the release's."""
    level = seed - 1801
    folder = RECORDS / str(seed)
    _matches_stored(*gate.settle(level, seed, launches=()), folder)
    _, receipt, c, strata = gate.read(*gate.load(folder))
    saved = _saved(gate.key(level, seed))
    assert c == saved["cells"]
    for family in JOURNAL_ONLY:
        assert strata[family] == saved["strata_counts"][family]
    # The rerun with the release pulse counts the same journals.
    assert gate.read(*gate.settle(level, seed))[2] == saved["cells"]


def test_reversal_bias_is_counted():
    log, tape, book = gate.settle(2, 3803, offset=gate.offset_for(0.1), toward="lighter")
    _, _, c, _ = gate.read(log, tape, book)
    row = gate.summary(c)
    assert row["forbidden"] == 0
    assert row["fairness"]["wilson95"][0] > 0.5 and row["fairness"]["z"] > 5
    assert row["identity"]["defect_95"][1] < 0


def test_endpoint_bias_needs_the_holder_stratum():
    log, tape, book = gate.settle(2, 3803, offset=gate.offset_for(0.1), toward="lower")
    _, _, c, strata = gate.read(log, tape, book)
    pooled = gate.summary(c)["fairness"]
    holder = gate.stratum_table(strata)["holder"]["strata"]
    assert holder[0]["wilson95"][1] < 0.5 < holder[1]["wilson95"][0]
    assert abs(pooled["z"]) < min(abs(holder[0]["z"]), abs(holder[1]["z"]))


def test_saved_counts_and_controls():
    total = {k: sum(s["cells"][k] for s in SAVED["spheres"]) for k in gate.CELLS}
    assert total == SAVED["pooled"]["cells"]
    assert total["R0J1"] == 0 and all(s["forbidden"] == 0 for s in SAVED["spheres"])
    again = gate.summary(total)
    for part in ("fairness", "identity"):
        for k, v in again[part].items():
            np.testing.assert_allclose(v, SAVED["pooled"][part][k], rtol=1e-9, atol=1e-15)
    for family, rows in SAVED["strata"].items():
        summed = np.sum([s["strata_counts"][family] for s in SAVED["spheres"]], axis=0)
        assert summed.tolist() == [[r["odd"], r["reversed"]] for r in rows["strata"]]
        assert rows["p"] > 0.01
    lo, hi = SAVED["pooled"]["fairness"]["wilson95"]
    assert lo < 0.5 < hi
    lo, hi = SAVED["pooled"]["identity"]["defect_95"]
    assert lo < 0 < hi
    controls = SAVED["controls"]
    assert len(controls["copy"]) == 12
    assert all(r["home_json"] and r["pass_arrays"] and r["versions_arrays"] for r in controls["copy"])
    assert controls["reversal"]["pooled"]["fairness"]["wilson95"][0] > 0.5
    assert controls["reversal"]["pooled"]["identity"]["defect_95"][1] < 0
    endpoint = controls["endpoint"]
    lo, hi = endpoint["pooled"]["fairness"]["wilson95"]
    assert lo < 0.5 < hi
    assert endpoint["strata"]["holder"]["p"] < 1e-6
    assert SAVED["digests"]["L0-1801"]["receipts"]["first"] == _saved("L0-1801")["receipt"]
