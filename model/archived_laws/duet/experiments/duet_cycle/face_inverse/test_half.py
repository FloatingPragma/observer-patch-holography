"""Check exact count boundaries and replay reduced schedules offline."""
from math import comb

from flint import arb, ctx
import numpy as np
import pytest

from . import half, reader
from .design import DEN, DRAWS, STOPS
from .test_inverse import receipt


def test_binomial_cuts_and_touching(monkeypatch):
    # Independent integer sum for p = a/8, including both degenerate laws.
    with ctx.workprec(192):
        for a in range(9):
            n = 64
            masses = [comb(n,k)*a**k*(8-a)**(n-k) for k in range(n+1)]
            valid = [k for k in range(n+1)
                     if DEN*min(sum(masses[:k+1]), sum(masses[k:])) >= 8**n]
            assert half.count_range(arb(a)/8,n) == (min(valid),max(valid))
    assert half.intersect((2,7),(7,11)) == (7,7)
    assert half.intersect((2,6),(7,11)) == (7,6)
    monkeypatch.setattr(half.binom, "ppf", lambda *args: 15)
    with pytest.raises(ValueError, match="uncertified"):
        half.count_range(arb(1)/2,64)


def test_allocations_and_complete_inventory():
    report = receipt("half")
    assert report["draws"] == {k:list(v) for k,v in half.DESIGNS.items()}
    assert sum(half.HALF) == sum(half.SHIFT) == sum(DRAWS)//2
    assert half.HALF[2:] == half.LATE_HALF[2:]
    assert tuple(np.subtract(half.SHIFT, half.HALF)) == (0,0,-65536,0,65536,0)
    previous = receipt("separation")
    rows = previous["benchmark"] + previous["synthetic"]
    for row, old in zip(report["profiles"].values(), rows, strict=True):
        assert row["target"] == old["target"]
        for design in ("equal", "shift"):
            stats = row[design]
            close = stats["overlaps"] + stats["disjoint"]
            assert stats["affinity"] + len(close) == 59048
            assert len({tuple(pair["rival"]) for pair in close}) == len(close)
            for pair in close:
                assert pair["rival"][:10] == old["target"][:10]
                assert pair["rival"] != old["target"]
            for pair in stats["disjoint"]:
                lo,hi = half.intersect(pair["target_range"],pair["rival_range"])
                assert lo-hi == pair["cut_difference"] > 0


def test_constructed_ambiguity():
    # The unmodified retention rule must keep both without seeing either label.
    row = receipt("half")["profiles"]["opening_0"]
    pair, = row["equal"]["overlaps"]
    vector = row["prefix_counts"]["half"] + pair["shared_counts"]
    counts = np.array(vector).reshape(6,5).T.tolist()
    table = dict(stops=list(STOPS), homes=list(range(5)), draws=list(half.HALF),
                 counts=counts)
    with pytest.raises(ValueError, match="public"):
        reader.validate(table)
    result = reader.infer(table, draws=half.HALF)
    assert result["examined"] == 59049 and not result["unresolved"]
    assert sorted(c["prices"] for c in result["compatible"]) == sorted(
        [row["target"], pair["rival"]])


def test_replay_cost_and_nesting():
    archive = receipt("measurement")
    results = receipt("half_replay")
    for name, draws in half.DESIGNS.items():
        data = results[name]
        assert data["launches"] == 15*sum(draws)
        assert data["exchanges"] == 15*sum(n*k for n,k in zip(STOPS,draws))
        for run, original in zip(data["runs"], archive["runs"], strict=True):
            for row, source in zip(run["survey"], original["survey"], strict=True):
                assert (row["stop"],row["home"]) == (source["stop"],source["home"])
                assert len(row["counts"]) == 40
                assert sum(row["counts"]) == draws[STOPS.index(row["stop"])]
                assert all(0 <= k <= m for k,m in zip(row["counts"],source["counts"]))
                if sum(row["counts"]) == sum(source["counts"]):
                    assert row == source
            assert run["matches_original"] and run["true_flags"] == []
            assert run["survivor_count"] == 1 and run["examined"] == 59049
            assert run["changed_reading"] is None and not run["unresolved"]


def test_all_close_pairs_against_archived_symmetric_solver():
    """Independent binary64 cross-check. The certificate uses Arb."""
    from scipy.stats import binom
    from model.candidate_laws.duet.experiments.duet_cycle.face import recover

    def probabilities(profile):
        return np.array([recover.amplitude(recover.SQ[profile], n)**2
                         for n in STOPS]).ravel()

    def cuts(p, n):
        return (int(binom.ppf(1/DEN, n, p)), int(binom.isf(1/DEN, n, p)))

    rows = receipt("half")["profiles"]
    expected = {"opening_0": 1, "opening_1": 1, "one": 10}
    for key, row in rows.items():
        assert len(row["equal"]["overlaps"]) == expected.get(key, 0)
        assert not row["shift"]["overlaps"]
        p = probabilities(row["target"])
        for design, draws in (("equal", half.HALF), ("shift", half.SHIFT)):
            for pair in row[design]["disjoint"]:
                q = probabilities(pair["rival"])
                j = STOPS.index(pair["stop"])
                index = 5*j + pair["home"]
                assert cuts(p[index], draws[j]) == tuple(pair["target_range"])
                assert cuts(q[index], draws[j]) == tuple(pair["rival_range"])
        for pair in row["equal"]["overlaps"]:
            q = probabilities(pair["rival"])
            for name in ("half", "late_half"):
                counts = row["prefix_counts"][name] + pair["shared_counts"]
                n = np.repeat(half.DESIGNS[name],5)
                for prob in (p,q):
                    assert min(binom.cdf(counts,n,prob)) >= 1/DEN
                    assert min(binom.sf(np.array(counts)-1,n,prob)) >= 1/DEN
