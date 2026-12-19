"""Check law words under both native orders and the moment inverse on one entire support."""

from itertools import product
import json

import numpy as np
from flint import arb, ctx

from ...unison import candidate
from ..conditional_entropy import generate
from . import read, meter, response, interval, moments, resolution


def saved(name):
    return json.loads((read.HERE / (name + ".json")).read_bytes())


KEY = "L2-826093"


def job():
    manifest = json.loads((generate.HERE / "spindle.json").read_bytes())
    return ("sample", KEY, read.records.SAMPLE / "spindle", manifest[KEY])


def test_reopen():
    _, info, tape = read.extract(job())
    mesh, gain, pre, rows = read.collect(info, tape)
    assert (
        read.motion(pre, rows)["counts"]
        == saved("read")["cases"][KEY]["motion"]["counts"]
    )
    assert meter.check(info, mesh, rows) == saved("meter")["cases"][KEY]["checked"]
    forecasts = meter.compare(info, tape, pre, rows)
    for name, item in forecasts.items():
        assert (
            abs(item["observed"] - saved("meter")["cases"][KEY][name]["observed"])
            < 1e-9
        )
    assert len(response.analysis(info, tape)["choices"]) == 14
    assert gain.shape == tape["lo"].shape


def test_alternative_counts():
    """Check local implications with actual comparator code. No new observations."""
    _, info, tape = read.extract(job())
    mesh, gain, _, rows = read.collect(info, tape)
    visits, order, ind, _, _ = candidate.appointments(info)
    np.testing.assert_array_equal(np.asarray(order), mesh.pair[ind])
    entry = (
        read.sphere._codes(info).reshape(mesh.n, -1, 3).astype(int).transpose(1, 0, 2)
    )
    sign = (tape["lo"] > tape["hi"]).astype(int)
    for reversed_order in (False, True):
        schedule = read.sphere._layers(order, visits, reversed_order)
        for t in set(rows["t"]):
            mask = rows["t"] == t
            edges = rows["e"][mask]
            # Flip all chosen locations and keep each external partner unchanged.
            setting = sign[t : t + 2].copy()
            setting[0, edges] = 1 - setting[0, edges]
            change = 0
            for e, x, q, g in zip(
                edges, rows["bit"][mask], rows["q"][mask], rows["g"][mask], strict=True
            ):
                change += int((2 * x.astype(int) - 1) * 2 * g)
                for i, a in enumerate(mesh.pair[e]):
                    for d in (1, 2):
                        dt, pos = divmod(mesh.slot[e, i] + d, 3)
                        b = visits[a][pos]
                        home = 1 + q * (i == int(x))
                        other = entry[t + dt, a, pos] // 9 % 3
                        f = next(
                            j
                            for j, row in enumerate(mesh.pair.tolist())
                            if row == sorted([a, b])
                        )
                        setting[dt, f] = (home > other) == (a < b)
            loads = entry[t, :, 0] // 27
            odd = 0
            for z in (0, 1):
                code = read.sphere._pass(loads, schedule, setting[z, ind]).astype(int)
                normal = entry[t + z]
                odd += int(
                    ((code // 27 + code // 9 % 3) % 2).sum()
                    - ((normal // 27 + normal // 9 % 3) % 2).sum()
                )
                np.testing.assert_array_equal(
                    np.sort(loads), np.sort(normal[:, -1] // 3 % 3)
                )
            np.testing.assert_array_equal(loads, entry[t + 1, :, -1] // 3 % 3)
            assert odd == 2 * change


def test_enclosed():
    cut = saved("response")[KEY]
    with ctx.workprec(320):
        _, result = interval.check(job(), cut, saved("calibration")[KEY])
        assert arb(result["electric_8"]["entropy"]).overlaps(
            arb(saved("interval")[KEY]["electric_8"]["entropy"])
        )
    for k, z in saved("moments").items():
        assert max(z[a]["error"] for a in ("third", "fourth")) < 1e-6
        kind = "both_8" if k.startswith("L3") else "electric_8"
        assert arb(saved("interval")[k][kind]["tv_bound"]) < arb("0.000569")
        row = saved("resolution")[k]
        assert row["tv"] < 0.001 and row["noise_floor"] > 1e6 and row["error"] < 1e-8


def test_complete_support():
    """Enumerate all 2^14 transaction words for an algebra check only."""
    _, info, tape = read.extract(job())
    cut = saved("response")[KEY]
    for row in cut["choices"]:
        for k in ("lower", "first", "second", "final", "z"):
            del row[k]
    masked = resolution.redact(info, tape, KEY, cut)
    assert "records" not in masked[0] and "final_loads" not in masked[0]
    assert masked[-1] is None and masked[2].shape == (2, 480)
    D, g, Sigma, obs = resolution.answers(*masked)
    p, r, T, eps = resolution.motion(D, g)
    system = moments.system(D, g)
    transform, _, F, Z, *_ = system
    delta = np.array(list(product((0.0, 1.0), repeat=len(g)))) - p
    mass = np.prod(np.where(delta > 0, p, 1 - p), axis=1)
    W = delta / (p * (1 - p))
    score = W @ r + np.sum((W @ np.triu(T, 1)) * W, axis=1)
    dm = mass * score
    assert abs(dm.sum()) < 1e-14 and np.min(1 - eps * abs(score)) > 0
    np.testing.assert_allclose(dm @ delta, r, atol=1e-14)
    np.testing.assert_allclose((delta.T * dm) @ delta, T, atol=1e-14)
    Y = delta @ D
    assert abs(dm @ Y).max() < 1e-13
    assert abs((Y.T * dm) @ Y).max() < 1e-13
    slope = -dm @ np.log(mass)
    assert abs(slope - cut["tests"]["electric_8"]["slope"]) < 1e-10
    third = dm @ ((Y @ transform @ F.T) ** 3)
    fourth = dm @ ((Y @ transform @ Z.T) ** 4)
    answer = resolution.recover(system, p, third, fourth)
    np.testing.assert_allclose(answer, r, atol=1e-8, rtol=0)
    # Also test a joint perturbation outside the invisible subspace.
    A = np.arange(1, len(p) + 1) / 100
    B = np.zeros_like(T)
    B[2, 7] = B[7, 2] = 0.012
    derivatives = resolution.derivatives(system, p, A, B)
    np.testing.assert_allclose(
        resolution.recover(system, p, *derivatives), A, atol=1e-7, rtol=0
    )
    np.testing.assert_allclose(obs.shape, (8,))
    assert np.linalg.eigvalsh(Sigma).min() > 1
