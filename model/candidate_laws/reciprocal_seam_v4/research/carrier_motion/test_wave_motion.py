"""Independent scaled-integer face update and blinded motion comparisons."""

from fractions import Fraction as Q
from itertools import pairwise, permutations
from math import exp, lcm

import numpy as np
import pytest
import sympy as sp

from . import wave_identify as identify
from . import wave_map as reader
from . import wave_protocol, wave_score, wave_source
from .test_motion import same, saved

M = "PKVWXHYZT"


def exact():
    src = wave_source.read()
    p = src["support"]
    assert p["upto"] == [6, 19, 44, 94] and len(src["ports"]) == 416
    eye = np.vstack([np.eye(94, dtype=int), np.zeros(94, dtype=int)])
    c = np.stack([eye[i] - eye[j] for *_, i, j in p["field"]])
    sources = {"P": eye[-1]}
    for (a, b), i, j in p["links"]:
        sources[b] = sources[a] - eye[i] + eye[j]
    w = np.stack([sources[k] for k in M]).T
    z = sp.Matrix(w[:6])
    assert not w[6:].any() and z.rank() == 5
    assert (z.T * z + sp.ones(9)).rank() == 6
    assert (z.T * z + sp.ones(9)).applyfunc(lambda x: x * x).rank() == 9
    # Obtain affine zeroes independent of receiver and age.
    for a, arms in [("P", "KVW"), ("V", "PXH"), ("W", "PYZ")]:
        assert np.array_equal(3 * sources[a], sum(sources[i] for i in arms))
    # Integer second-order recurrence with a common denominator at each write.
    a = lcm(*p["areas"])
    h = 9 * a
    scale = np.array([a // x for x in p["areas"]], dtype=object)[:, None]
    old = np.zeros(w.shape, dtype=object)
    now = old.copy()
    for n in range(4):
        new = 2 * h * now - h * h * old - scale * (h**n * w + c.T @ (c @ now))
        old, now = now, new
        yield c @ now, h ** (n + 1)


def test_registered_support_and_first_separating_write():
    chart = wave_source.read()["support"]
    raw, s, actual = map(saved, ["wave_local", "compass_source", "wave_tests"])
    ban = set(s["names"].values()) | set(s["guard"])
    rows = [k for k, (u, _, v, *_) in enumerate(chart["field"]) if not {u, v} & ban]
    assert len(rows) == 447
    for n, (mat, scale) in enumerate(exact(), 1):
        gaps = {}
        for k in rows:
            levels = sorted(
                [0] + [mat[k, j] - mat[k, i] for i, j in permutations(range(9), 2)]
            )
            gaps[k] = min(y - x for x, y in pairwise(levels))
        assert sum(g > 0 for g in gaps.values()) == [0, 1, 54, 186][n - 1]
        for t, arm in raw["receivers"].items():
            a, p, d = arm["tap"]
            (k,) = [i for i in rows if chart["field"][i][:2] == [a, p]]
            if n == d:
                assert gaps[k] == max(gaps.values())
            for (i, j), r in actual["signals"].items():
                assert mat[k, M.index(j)] - mat[k, M.index(i)] == scale * Q(r[t][n - 1])


def test_motion_and_uncertainty():
    report = reader.make()
    same(report, saved("wave_map"))
    join = report["agreement"]
    assert join["disagreements"] == [0, 2]
    assert join["position_gap"] < 3e-7 and join["velocity_gap"] < 3e-8
    assert join["elapsed_gap"] < 0.0012
    a, b = join["common_active_interval"]
    assert 133 < a < 133.24 and 133.25 < b < 133.48
    assert 2 * 4096 * exp(-2 * reader.N * (reader.EPS - 1e-11) ** 2) < 1e-50
    for lab in report["receivers"].values():
        assert len(lab["paths"]) == 43 and len(lab["held"]) == 10
        assert lab["word_error"] < 0.0064 and lab["least"] > 0.1055
        for k, c in lab["clocks"].items():
            assert 0.499 < c["cross"] < 0.501 and c["gain"] > 0.49
        assert lab["max_transfer_gap"] < 1.5e-7
        for k, v in lab["levels"].items():
            assert reader.decode(lab["levels"], v + 3) == k
    with pytest.raises(ValueError, match="Overlapping"):
        reader.line(dict.fromkeys(reader.LOCAL, 0))


def test_exposure_order_on_material_monitor():
    raw = saved("wave_tests")
    plan = saved("wave_map")
    # The monitor records the whole laboratory schedule. Remove just
    # idle layers and retain active waits on the signal record.
    for t, lab in plan["receivers"].items():
        tr = str.maketrans(raw["checks"][t]["names"], reader.LOCAL)
        for bank in raw["watched"].values():
            for word in bank:
                path = lab["paths"][(word[0] + word[-1]).translate(tr)]
                visits = []
                history = word[0]
                for (a, b), ops in zip(
                    pairwise(word),
                    [["PK"], ["PV"], ["PW", "VX"], ["WZ", "XT", "VH"], ["WY"]],
                    strict=True,
                ):
                    hit = [k for k in ops if a in k]
                    if hit:
                        (e,) = hit
                        assert b in e
                        visits.append(reader.key(*e.translate(tr)))
                        history += b
                    else:
                        assert a == b
                assert path["active"] == visits and path[
                    "history"
                ] == history.translate(tr)


def test_other_instruments():
    report = wave_score.make()
    same(report, saved("wave_score"))
    assert report["aligned_passages"] == 150 and report["twice_gap"] > 0.106
    for lab in report["receivers"].values():
        assert lab["silent"] == 106 and lab["ages"]["pairs_each"] == 56
        assert lab["departure"]["WT"] > 1.105 and abs(lab["departure"]["WH"]) < 1e-6
        assert max(map(abs, lab["held"].values())) < 1.2e-6
        assert lab["colour_error"] < 1e-5 and lab["stock_error"] < 3e-6
        assert lab["clock_gap"] < 0.00062
        assert lab["terminal_gap"] < 3e-8 and lab["monitored_gap"] < 2e-8
        assert (
            lab["max_off_plane"] < 0.0353 and lab["any_dimension_held_error"] < 0.00784
        )


def test_exact_five_booking_obstruction():
    d = saved("wave_tests")["signals"]
    assert Q(d["WY"]["B"][1]) == -Q(d["XT"]["B"][1]) == Q(1, 81)
    # On a tree, covering nine vertices with five edges and no
    # singleton leaves exactly one two-edge path and three pairs.
    edges = [x for x, *_ in wave_source.read()["support"]["links"]]
    covered = set()
    for seq in permutations(edges, 5):
        if len(set("".join(seq))) < 9:
            continue
        p = M
        for e in seq:
            p = p.translate(str.maketrans(e, e[::-1]))
        covered.add(p)
    assert len(covered) == 2
    for p in covered:
        assert all(i != j for i, j in zip(M, p, strict=True))

        def stop(i, p=p):
            j = p[M.index(i)]
            if i + j in d:
                return Q(d[i + j]["B"][1])
            return -Q(d[j + i]["B"][1])

        assert stop("W") == stop("T") or stop("Y") == stop("X")


def test_blind_booking_and_quantum_control():
    design = wave_protocol.make()
    same(design, saved("wave_protocol"))
    assert [r["gap"] for r in design["plans"].values()] == [38, 79]
    for table in design["plans"]["6"]["tables"].values():
        assert len(table) == 162
        for tag, v in table.items():
            assert identify.read(table, v + 3) == identify.read(table, v - 3) == tag
        with pytest.raises(ValueError, match="Unresolved"):
            identify.read(table, 0)
    item = identify.make()
    same(item, saved("wave_identify"))
    assert item["paired_reports"] == 342
    for lab in item["receivers"].values():
        assert max(lab["home_error"].values()) < 9e-8
        assert min(lab["double_contrast_by_delay"]) > 0.262
        for m, test in lab["calibrated_checks"].items():
            assert test["correct_pairs"] == 162 and test["max_bin_error"] <= 1
            assert test["identified_age"] == (162 if m == "6" else 160)


def test_common_signed_filter():
    from .sky_signal import temporal

    # Replay the M=2 catalogue filter directly on the weighted stationary
    # input on each patch. Do not propagate the electric clock in this check.
    p = wave_source.read()["support"]
    s = saved("wave_tests")
    eye = sp.eye(len(p["areas"]))

    def dart(i, j):
        return eye[:, i] - (eye[:, j] if j >= 0 else sp.zeros(eye.rows, 1))

    C = sp.Matrix.hstack(*(dart(i, j) for *_, i, j in p["field"])).T
    charges = {"P": sp.zeros(eye.rows, 1)}
    for (a, b), i, j in p["links"]:
        charges[b] = charges[a] - dart(i, j)
    x = sp.Matrix.hstack(*(charges[i] for i in M))
    inverse = sp.diag(*(sp.Rational(1, a) for a in p["areas"]))
    y = (eye - inverse * C.T * C / 36) ** 2 * inverse * x

    def digital(vals):
        a, b, c = (round(q * 10**6) for q in vals)
        return -Q(9, 16) * (a + 3 * b + c)

    for t, tap in saved("wave_local")["receivers"].items():
        (k,) = [k for k, row in enumerate(p["field"]) if row[:2] == tap["tap"][:2]]
        levels = C[k, :] * y
        values = [Q(0)]
        pilots = {}
        for (i, j), signals in s["signals"].items():
            r1, r2, r3 = map(Q, signals[t][:3])
            v = -Q(9, 16) * (r1 + 3 * r2 + r3)
            assert (
                v == temporal(signals[t])[2] == levels[M.index(j)] - levels[M.index(i)]
            )
            values.extend([v, -v])

            if i == "P":
                pilots[j] = digital((r1, r2, r3))
        pilots["P"] = Q(0)
        delta = min(b - a for a, b in pairwise(sorted(values)))
        assert delta == {"A": Q(227, 746496), "B": Q(133, 124416)}[t]
        for (i, j), signals in s["signals"].items():
            raw = list(map(Q, signals[t][:3]))
            assert abs(pilots[j] - pilots[i] - digital(raw)) <= Q(135, 32)
