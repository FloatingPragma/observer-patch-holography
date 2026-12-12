"""Read-only checks of the comparison, its controls and its finite scope."""
from decimal import Decimal, localcontext
from fractions import Fraction as Q
import json

from model.candidate_laws.reciprocal_seam.openwave.experiments.ranged_voltage import survey as s


def test_replay_and_competing_assignments():
    data = s.result()
    assert data == json.loads((s.HERE / "receipt.json").read_text())
    primary = data["panels"]["first_nonzero_step"]
    assert sum(data["sizes"]) == 141
    assert sum(sum(bank.values()) for bank in primary["arrival_counts"]) == 85
    assert primary["covered"] + primary["missing"] == 894
    assert primary["cuts"][1]["unresolved_out"] == 24
    assert primary["cuts"][1]["one_in"] == [1557806161, 25]
    assert all(panel["resolved"] for panel in data["panels"].values())
    for panel in data["panels"].values():
        for kind in ("inverse", "log"):
            assert all(a > 0 or b < 0 for a, b in panel[kind+"_residual_nano"])
        assert panel["strict_order_inversion"]["half_drop_nano"][0] > 136000000


def test_plant_and_nonidentifiable_calibration():
    bins = [[2], [3, 4], [5], [9], [12, 18]]
    assert s.controls(bins)
    assert not s.controls([[2], [2], [4], [5], [6]])
    assert s.predict([[], [3], [4]], [0, 1, 2], "inverse") is None
    assert s.inversion([(9, 1, Q(5)), (12, 3, Q(1))]) is None
    assert s.inversion([(9, 1, Q(5)), (12, 4, Q(1))])["half_drop_nano"] == [2*10**9]*2
    assert s.inversion([(9, 1, Q(1)), (12, 4, Q(5))]) is None


def test_log_intervals_and_independent_held_reconstruction():
    with localcontext() as ctx:
        ctx.prec = 60
        for t in range(1, 65):
            lo, hi = s.transform(t, "log")
            assert lo <= Q(Decimal(t).ln()) <= hi
        data = json.loads((s.HERE / "receipt.json").read_text())
        for j, panel in enumerate(data["panels"].values()):
            groups = [[(Decimal(r[3][j][0]), Decimal(sum(r[2])) / 2)
                       for r in data["stations"] if r[0] == group and r[3][j]]
                      for group in data["groups"]]
            for key, profile in (("inverse", lambda t: 1/t), ("log", lambda t: t.ln())):
                x = [sum(profile(t) for t, _ in g) / len(g) for g in groups]
                y = [sum(v for _, v in g) / len(g) for g in groups]
                slope = (y[1]-y[0]) / (x[1]-x[0])
                for i, (lo, hi) in enumerate(panel[key+"_residual_nano"], 2):
                    estimate = y[i]-y[0]-slope*(x[i]-x[0])
                    # Allow the recorded per-station rounding propagated through the fit.
                    width = 1 + abs((x[i]-x[0]) / (x[1]-x[0]))
                    assert lo-width <= estimate <= hi+width


def test_wrong_arrival_rejected():
    _, _, _, pulse, _ = s.inputs()
    _, _, faces, launch = s.wave.load_chart()
    rows = pulse["receivers"]
    rows[15][1] += 1
    try:
        s.pulse_check(faces, launch, rows, pulse)
    except ValueError as exc:
        assert "arrival mismatch" in str(exc)
    else:
        raise AssertionError("shifted arrival was accepted")
