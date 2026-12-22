"""Read the pinned signs and an independently packaged 22-write prefix."""

from copy import deepcopy
import json
import numpy as np
import pytest
from . import collect, forecast, read, score


def test_published_prefix():
    key = "L3-1573002"
    info, tape = collect.archive.inputs(key)
    kept, _, _ = collect.rows(info, tape["lab"], False)
    estimates = forecast.calculate(info, tape, kept)
    answers = collect.archive.answers(key)
    rows = json.loads(score.PATH.read_bytes())["runs"][key]["rows"]
    early = [r for r in rows if r[3] <= 22]
    assert len(kept) == len(early) == 102
    for r, (p, err, _, _), line in zip(kept, estimates, early, strict=True):
        a, b = r["cut"]
        assert [r["origin"], r["q"], int(r["ambiguous"]), r["t"], r["j"]] == line[:5]
        assert read.backwards(info, tape["lab"], answers, r) == line[5]
        assert [*forecast.interval(r), b - a + 1] == line[6:9]
        assert [x[2] for x in r["moves"][a : b + 1]] == line[-1]
        assert err < forecast.PAD
        np.testing.assert_allclose(list(p.values()), line[9:13], rtol=0, atol=1e-8)
    r = kept[0]
    bad = answers.copy()
    bad[0, r["closes"][1]] = 1
    with pytest.raises(ValueError, match="earlier"):
        read.backwards(info, tape["lab"], bad, r)


def test_closed_crossing_does_not_cancel_free_turn_or_pulse():
    # Noncommuting triplet exchange and local diagonal pulse. Reverse link
    # is already the inverse. The elapsed free turn still acts on the doublet.
    swap = np.eye(5)[[1, 0, 2, 3, 4]]
    pulse = np.diag([1, 1j, -1j, 1, 1])
    tick = np.diag([1, 1, 1, 1j, -1j])
    row = dict(j=0, t=2, cut=[0, 1], moves=[[1], [2]])
    seq = [
        ("free", np.eye(5), None),
        ("cross", swap, None),
        ("free", tick, None),
        ("local", pulse, None),
        ("cross", swap.T, None),
    ]
    p, v = forecast.spin(row, seq)
    np.testing.assert_allclose(v, 1j * forecast.PLUS, atol=1e-14)
    np.testing.assert_allclose(p, [1, 1, 0.5, 0.5], atol=1e-14)
    seq[-1] = ("cross", np.eye(5), None)
    p, _ = forecast.spin(row, seq)
    np.testing.assert_allclose(p, [0.25, 1, 0.25, 0.25], atol=1e-14)


def test_cycles_and_receipts():
    path = [(1, 0, 0, 1), (2, 1, 1, 2), (2, 2, 2, 3), (3, 3, 3, 1), (4, 3, 1, 3)]
    assert collect.choose(path[:3]) is None
    assert collect.choose(path) == (1, 3)
    stats = score.report()
    assert stats == json.loads((collect.HERE / "results.json").read_bytes())
    assert len(stats["by"]) == 12
    back, around = (stats["all"][name] for name in ("back", "around"))
    assert (back["n"], back["retained"], back["plus"]) == (829, 829, 175)
    assert (around["n"], around["retained"], around["plus"]) == (27, 27, 5)
    assert all(s["lower"] > stats["nominal"] for s in back["scores"].values())
    assert all(s["lower"] < stats["nominal"] for s in around["scores"].values())
    assert stats["no_like"]["back"]["n"] == 294
    assert all(d["n"] == 0 for d in stats["equal_write"].values())


def test_397():
    raw = json.loads(score.PATH.read_bytes())
    for name, report in raw["comparison"].items():
        d, base, proposed = report
        short = "short" in name
        row = raw["runs"][name]
        fork = row["fork"]
        assert fork["origin"] == 448
        assert fork["read"] == ([191, 7, -1] if short else [249, 1013, 1])
        assert [e[2] for e in fork["track"] if e[6] == 12] == (
            [397, 394, 441, 394] if short else [397, 394, 441, 443, 440, 392, 395, 394]
        )
        assert fork["vector_error"] < forecast.PAD
        assert abs(base - proposed) <= d + 1e-12
        if short:
            assert (d, base, proposed) == pytest.approx(
                (0.903825, 0.246623, 0.020092), abs=1e-6
            )
        if name != collect.ANCHOR:
            assert not row["rows"]


def test_custody():
    raw = json.loads(score.PATH.read_bytes())
    k = collect.ANCHOR
    rows = raw["runs"][k]["rows"]
    for change, error in [
        (lambda x: x["runs"].pop(k), "different starts"),
        (lambda x: x["runs"][k + "-short"]["rows"].append(rows[0]), "repeated signs"),
        (lambda x: x["runs"][k]["rows"].append(rows[0]), "duplicate detector"),
        (lambda x: x["runs"][k]["rows"][0].__setitem__(5, 0), "wrong witness"),
    ]:
        altered = deepcopy(raw)
        change(altered)
        with pytest.raises(ValueError, match=error):
            score.check(altered)
    rows[0][13] = 2 * forecast.PAD
    section = score.groups(rows)["back" if rows[0][8] == 2 else "around"]
    assert section["retained"] + 1 == section["n"]
