"""Finite certificates for B's joint readings and two observer registrations."""

from pathlib import Path
from runpy import run_path

HERE = (
    Path(__file__).resolve().parent
    / "experiments/collective_current/phase_transport/paired_clock/three_axes"
)
CHECK = run_path(str(HERE / "certificate.py"))
READ = CHECK["LAB"]


def test_readings_between_triples():
    between = run_path(str(HERE / "between.py"))
    between["tolerance"]()
    assert between["panels"]() == {
        ("train", 1, True): 32,
        ("new", 1, False): 32,
        ("held", 0, True): 16,
        ("held", 2, False): 16,
    }
    for period in (1, 2, 4):
        assert between["BOUNDS"]["certificate"](2, period) >= 4*period


def test_arbitrary_dates_ring():
    positives = {0, 1, 2, 4, 6, 12, 14, 20}
    words = {
        tuple((start+k) % 24 in positives for k in (7, 9, 15, 17))
        for start in range(24) if start not in positives
    }
    assert len(words) == 16


def test_unknown_trigger_rate():
    from fractions import Fraction

    candidates = run_path(str(HERE / "between.py"))["mean_candidates"]
    # Exact design values with a conservative simultaneous error allowance.
    e = Fraction(1, 50)
    assert candidates(([1] + [Fraction(1, 9)]*3)*16, e) == {"111"}
    assert candidates([1, Fraction(1, 2), 0, Fraction(1, 2)]*16, e) == {"121"}
    assert candidates([1, 0]*32, e) == {"111", "121"}
    assert candidates([1, 1, 1, 0]*16, e) == set()


def test_joint_reading_and_other_openings():
    for kind in ("train", "held", "new"):
        for key, rows in READ["panel"](kind).items():
            counts, source = READ["compare"](rows)
            size = len(rows)
            assert (
                source["source cycle"]
                == source["ordinal"]
                == source["five signs"]
                == size
            )
            assert source["own first six"] == size * 6
            assert counts["Z repeats"] == 8
            if key[0] == 202:
                CHECK["controls"](rows)
                assert [
                    counts[x]
                    for x in ("from opening", 3, 6, 12, "joint poles", "separate signs")
                ] == [56, 48, 40, 24, 42, 126]
                assert source["own last three"] == size * 3
                if kind == "train":
                    assert CHECK["ties"](rows) == 24
            else:
                assert [
                    counts[x]
                    for x in ("from opening", 3, 6, 12, "joint poles", "separate signs")
                ] == [40, 32, 22, 8, 25, 101]
                assert source["own last three"] == size * 3 // 2
            if size == 32:
                assert (
                    source["only X12"] == source["one issue"] == source["pairs"] == 16
                )
                assert source["same book"] == 8


def test_prospective_source_clock():
    trials = READ["panel"]("new")
    assert set(trials) == {(5, 1, False), (202, 1, False)}
    for (level, _, _), rows in trials.items():
        _, stats = READ["compare"](rows)
        assert stats["stamp"] == stats["mask"] == 288
        assert stats["first six"] == 192
        assert stats["later"] == (160 if level == 202 else 112)
        if level == 202:
            assert stats["lead"] == stats["leading hits"] == 288
            for q, d in rows.items():
                assert d["got"] == list(range(2, 27, 3))
                if not q & 4:
                    assert d["u_at_b"][10] == rows[q + 4]["u_at_b"][10] + 1
        else:
            assert stats["lead"] == 48 and stats["leading hits"] == 0
            assert all(d["signs"][6:] == (-1, -1, -1) for d in rows.values())


def test_same_counts_different_information():
    old, new = run_path(str(HERE / "dispatch.py"))["compare"]()
    assert old == (3, 2, 5, 4, 0) and new == (3, 2, 4, 5, 0)


def test_pair_predictions_and_loss_at_the_third_payment():
    for kind in ("new", "pair"):
        for key, rows in READ["panel"](kind).items():
            level = key[0]
            if kind == "pair":
                assert key == (5, 0, False)
            scores = READ["pair_test"](level, rows)
            assert scores == {
                "both gaps": 288,
                "pair": 160,
                "triple": 112 if level == 5 else 160,
                "split": 48 if level == 5 else 0,
                "shifted pair": 80,
            }
            assert READ["cutoff"](rows) == {
                "through credit 10": 144,
                "three marks": 144,
                "four marks": 160,
            }
            for q in rows:
                if not q & 4:
                    a, b = rows[q], rows[q + 4]
                    assert a["u_at_b"][:10] == b["u_at_b"][:10]
                    assert a["raw"][:19] == b["raw"][:19]
                    assert a["marks"][:3] == b["marks"][:3]
                    assert a["marks"][3] == b["marks"][3] + 1
