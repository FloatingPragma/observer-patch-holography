"""Use only stored deliveries as observations. Other inputs below test identities."""

import json
from math import log

from flint import arb, ctx
import numpy as np
import pytest
from scipy.integrate import quad_vec
from scipy.special import ndtr

from ...unison_loom import connection
from .. import clock_trial
from . import (
    archive,
    generate,
    incidence,
    matched,
    interval as iv,
    pair,
    price,
    receiver,
    selector,
    stock,
    surface,
)


def saved(stem):
    return json.loads((generate.HERE / (stem + ".json")).read_bytes())


def test_whole_record():
    data = saved("incidence")
    summary = data["summary"]
    assert len(data["cases"]) == 176
    assert summary["odd"] + summary["free"] == 480 * summary["writes"] == 8917920
    # All sign and analogue files on the new bookings are checked here.
    for key, info, tape, _ in matched.cases(generate.HERE / "sample"):
        assert incidence.read(info, tape) == data["cases"][key]
    base = clock_trial.ROOTS["spindle"] / "clock_replica"
    key = "L2-108093"
    info, tape, _ = clock_trial.read(
        base, key, json.loads((base / "manifest.json").read_bytes())[key]
    )
    row = incidence.read(info, tape)
    assert row == data["cases"][key]
    assert row["odd"] == row["final"]["exposed_odd"] == 2985
    assert row["final"]["quiet_odd"] == 2983
    assert row["contacts"][1][0] == [188, 47, 10]
    for z in data["cases"].values():
        assert z["odd"] + z["free"] == z["slots"]
        if z["final"]:
            last = z["final"]
            assert last["exposed_odd"] - last["quiet_odd"] == last["children"]
            assert z["odd"] == last["exposed_odd" if last["case"] else "quiet_odd"]


def test_both_deliveries():
    key = generate.KEYS[0]
    info, tape, signs = iv.record(generate.HERE / "sample/spindle")
    ctrl, other, alt = clock_trial.read(
        generate.HERE / "sample/loom", key, saved("loom")[key]
    )
    assert info == ctrl and info["passes"] == 225
    for field in tape:
        np.testing.assert_array_equal(tape[field], other[field])
    assert np.any(signs != alt)
    pred = pair.predict(info, tape)
    for arm, (name, out) in enumerate(zip(generate.ARMS, (signs, alt), strict=True)):
        actual = pair.score(pred, out, arm)
        scores = saved("matched")["cases"][name][key]
        assert actual == pytest.approx(scores, abs=1e-8)
    damaged = signs.copy()
    damaged[1, 0] = 0
    with pytest.raises(AssertionError):
        pair.score(pred, damaged, 0)
    mesh, ask, _, _, _, arms, _ = pair.design(info, tape)
    ask[1, 0] = False
    with pytest.raises(ValueError, match="escaped"):
        pair.direct(info, mesh, ask, arms)


def test_panels_and_controls():
    old, new = saved("archive"), saved("matched")
    assert len(old["cases"]) == 168 and old["critical"] == archive.THRESHOLD
    assert sum(z["encounters"] for z in old["groups"].values()) == 16251
    assert set(old["cases"]).isdisjoint(generate.KEYS)
    for name in generate.ARMS:
        rows = new["cases"][name]
        group = archive.pool(list(rows.values()))
        assert tuple(rows) == generate.KEYS and group == new["groups"][name]
        assert group["encounters"] == 805
    for z in list(old["groups"].values()) + list(new["groups"].values()):
        assert min(z["log_e"], z["clock"]) > archive.THRESHOLD
        assert max(z["blank"], z["reversed"]) < 0


def test_direct_magnitude_integrals():
    info, tape, signs = receiver.example(generate.KEYS[0])
    with ctx.workprec(160):
        x, coeff = iv.coefficients(info, tape)
        detector = selector.tag(info, tape, x)
        assert signs[1, [0, 64]].tolist() == [-1, 1]
        assert detector["label"] and detector["tag"] == -1
        assert float(detector["u"]) == pytest.approx(
            float(sum(ndtr(list(map(float, detector["z"])))) % 1)
        )
        data = selector.finite(coeff)
        refined = selector.refine(coeff, data, 1)
        assert data["derivative"] < 0 < refined["derivative"]
        assert data["endpoint_difference"] < 0 < refined["endpoint_difference"]
        assert abs(data["derivative"]) > data["curvature"]
        assert refined["derivative"] > refined["curvature"] / 250
        c = np.asarray([[complex(a) for a in row] for row in coeff])
        mesh, ask, *_ = pair.design(info, tape)
        for v in (0.08, 0.34, float(x), 2.93):
            z = (tape["lo"] - tape["hi"])[: len(ask)].copy()
            z[1, 4] = v * pair.ROOT
            actual = pair.direct(info, mesh, ask, np.stack([z, z]))[0, 0, 1, [0, 64]]
            np.testing.assert_allclose(
                [float(iv.probability(row, arb(v))) for row in coeff],
                actual,
                atol=1e-12,
            )

        def prob(t):
            p, q = abs(c @ np.array([1, np.exp(1j * t), np.exp(-1j * t)])) ** 2
            return np.kron([p, 1 - p], [q, 1 - q])

        def weighted(t):
            return np.sqrt(2 / np.pi) * np.exp(-t * t / 2) * prob(t)

        hit = quad_vec(weighted, 1.25, 1.4)[0]
        miss = quad_vec(weighted, 0, 12)[0] - hit
        np.testing.assert_allclose(hit, list(map(float, data["hit"])), atol=1e-14)
        joint = 0.0
        total = np.zeros(4)
        change = np.zeros(4)
        for a, b, w, inside in selector.setup()[-1]:
            base = quad_vec(weighted, float(a), float(b))[0]
            delta = float(w) * 0.001 * quad_vec(prob, float(a), float(b))[0]
            total += delta
            if inside:
                change += delta
            joint -= delta @ np.log(base)
        np.testing.assert_allclose(total, 0, atol=1e-17)
        assert joint == pytest.approx(float(refined["derivative"]), abs=1e-16)
        assert -change @ np.log(hit / miss) == pytest.approx(
            float(data["derivative"]), abs=1e-16
        )


def test_stock_and_native_step():
    info, tape, _ = receiver.example("L2-825093")
    mesh, gain, groups = stock.groups(info, tape)
    assert set(groups) == {1, 2}
    book = stock.words(info, mesh)
    for children, (dates, edges, flags, _, _, branches) in groups.items():
        for t, edge, flag, native in zip(dates, edges, flags, branches, strict=True):
            np.testing.assert_array_equal(
                receiver.all_words(mesh, flag, edge, book[t]), native
            )
        assert native.shape == (1 + 2**children, 1 + children)
    inst = surface.r.kg.instrument(info)
    t = groups[2][0][0]
    assert t == 3
    m = connection.Mesh(info)
    pulse = (tape["lo"][0] - tape["hi"][0]) / pair.ROOT
    link = surface.r.reader.pulses(surface.r.ports.H[mesh.port], pulse)
    elec = np.zeros_like(link)
    for transfer in gain[:t]:
        link, elec = m.step(link, elec, transfer)
    closed, E = m.step(link, elec, gain[t])
    trace = connection.channels(m.loops(closed))
    for d in surface.contrasts(groups[2], gain)[0]:
        other, F = m.step(link, elec, gain[t] + d)
        np.testing.assert_allclose(connection.central(F - E), d, atol=1e-12)
        angle = connection.H * d @ (inst["C"] * inst["sgn"])
        np.testing.assert_allclose(
            surface.fair.turn(trace, angle),
            connection.channels(m.loops(other)),
            atol=2e-12,
        )


def test_receiver_price():
    info, tape, _ = receiver.example()
    rows = surface.read(info, tape)
    assert set(rows) == {1}
    assert rows[1]["counts"] == [59, 68, 74, 67]
    assert rows[1]["reports"] == [127, 74, 67]
    pooled = surface.combine(list(rows.values()))
    score = price.comparison(pooled["corrected"])
    assert score == pytest.approx(saved("price")[receiver.KEY]["corrected"], abs=1e-10)
    second = receiver.second()
    assert second["delta"] == pytest.approx(score["delta"], abs=1e-10)
    assert second["width"] == pytest.approx(score["width"], abs=1e-10)
    assert 0 < second["spectral_width"] < score["width"] < score["delta"]
    assert price.comparison(pooled["ordinary"])["lower"] < 0
    # Any common price cancels in a balanced signed difference.
    for side in pooled["corrected"].values():
        side["actual"] = 3.7 * side["entropy"]
    assert abs(price.comparison(pooled["corrected"])["delta"]) < 1e-13
    assert surface.TAU == log(5 * 200 * 12 / 0.01)
