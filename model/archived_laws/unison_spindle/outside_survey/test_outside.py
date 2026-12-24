"""Reopen an included full settlement and check both statistical geometries."""

import json
from hashlib import sha256

import numpy as np
from flint import arb

from . import ball, clock, exact, match, read, ruler, source_test

KEY = "L2-826093"


def saved(name):
    return json.loads((read.HERE / (name + ".json")).read_bytes())


def test_record():
    root = read.source.records.generate.HERE
    book = (root / "spindle.json").read_bytes()
    assert (
        sha256(book).hexdigest()
        == "60387bd7af392ac3c32bea115c64988114cf914d4c637d4ad2f3a92346c12aee"
    )
    job = ("sample", KEY, root / "sample" / "spindle", json.loads(book)[KEY])
    _, info, tape = read.source.extract(job)
    hist = read.histograms(info, tape)
    row = saved("read")["cases"][KEY]
    for key, v in hist.items():
        np.testing.assert_array_equal(row["hist"][key], v)
    measured = match.summarize(*match.tables(info, tape))
    for label in ("contrast", "outside", "blank"):
        np.testing.assert_array_equal(
            measured[label]["paired"]["hits_by_word"],
            saved("match")["cases"][KEY][label]["paired"]["hits_by_word"],
        )
    # Unpack outside contacts a second way using the outside appointment book.
    # Compare the one-sided word without reading any central transfer amount.
    m, _, _, rows = read.source.collect(info, tape)
    fields, d, _, _, _ = read.packet(info, tape)
    log = read.source.sphere._codes(info).reshape(m.n, -1, 3)
    edges = {tuple(pair): k for k, pair in enumerate(m.pair)}
    for i, (t, e) in enumerate(zip(rows["t"], rows["e"], strict=True)):
        for side, h in enumerate(m.pair[e]):
            start = info["partners"][h].index(m.pair[e, 1 - side])
            for j in (0, 1):
                dt, slot = divmod(start + j + 1, 3)
                v = info["partners"][h][slot]
                k = edges[tuple(sorted((h, v)))]
                w = info["partners"][v].index(h)
                assert fields[1][i, side, j] == log[v, t + dt, w] // 27
                assert (
                    d[i, side, j]
                    == tape["lo" if v < h else "hi"][t + dt, k]
                    - tape["close"][t + dt - 1, k]
                )


def test_independent_count():
    result = source_test.run()
    for k in ("L3-1804", "L3-41004"):
        assert result[k]["contrast"]["counts"] > source_test.CUT
    assert result["L3"]["outside"]["counts"] < source_test.CUT
    for c in (read.C, 1.0):
        for g in range(3):
            law = read.conditional(g, c)
            np.testing.assert_allclose(law.sum(1), 1)
            answer = 4 - read.WORDS.sum(1) / c
            np.testing.assert_allclose(law @ answer, [2 - g, 2 + g], atol=1e-14)
            for j, row in zip((2 - g, 2 + g), law, strict=True):
                assert np.isclose(row @ ((answer - j) ** 2), j + 4 * (1 / c**2 - 1))


def test_change_of_ruler():
    cert = exact.certificate()
    assert cert == saved("exact")
    assert (
        min(cert["numerator_bernstein"]) > 0 and min(cert["denominator_bernstein"]) > 0
    )
    for key, rows in ruler.run().items():
        for z, y in zip(rows, saved("ruler")[key], strict=True):
            for k in ("scalar", "slope"):
                assert arb(z[k]).overlaps(arb(y[k]))
    for c in [0.13, read.C, 0.71, 1.0]:
        for g in (1, 2):
            p = 4**g / (1 + 4**g)
            h = 0.00001
            diff = (ruler.check(c, g, p - h) - ruler.check(c, g, p + h)) / (2 * h * g)
            assert np.isclose(
                diff, float(ruler.scaled(g, arb(c) ** 2)), atol=1e-8, rtol=0
            )


def test_two_arms():
    for c in [read.C, 1.0]:
        table = ball.calculate(c)
        assert table["half_angle_price"] > 15 * table["price"]
        for g, row in enumerate(table["predictions"]):
            assert row["rank"] == 3 and np.isclose(row["q"], 0.5)
            assert abs(row["wrong_reference_price"] / table["price"] - 1) > 0.04
            p = 4**g / (1 + 4**g)
            h = 0.0001
            a, b = [ball.reader(c, g, p + i * h)["area"] for i in (-1, 1)]
            assert abs(g * np.log(4) - table["price"] * (b - a) / (2 * h)) < 2e-5
            for k in ("-1", "1"):
                assert row[k]["loss"] >= row[k]["kl"] - 1e-9
    obs = saved("ball")
    for z in obs.values():
        for k in ["L3-1804", "L3-2804", "L3-3804", "L3-41004"]:
            rows = [r for r in z["readings"][k] if r["g"] == 1]
            assert len(rows) == 2 and all(
                r["rank"] == 3 and r["limit"] > ball.ANGLE for r in rows
            )


def test_same_clock():
    z = clock.run()
    a = saved("clock")
    for k in ("measured_signs", "observed_counts", "outside"):
        assert z[k] == a[k]
    assert arb(z["determinant"]).overlaps(arb(a["determinant"]))


def test_primary_reference_exchange():
    from . import forecast

    root = read.source.records.generate.HERE
    item = (
        "sample",
        KEY,
        root / "sample" / "spindle",
        json.loads((root / "spindle.json").read_bytes())[KEY],
    )
    _, _, data = forecast.one(item)
    archive = saved("forecast")
    fresh = forecast.summary(data)
    for label, row in fresh.items():
        for score in ("log", "swap", "bounded"):
            assert np.isclose(
                row[score], archive[KEY][label][score], atol=1e-10, rtol=0
            )
    for level in ("L2", "L3"):
        for label, r in archive[level].items():
            c = 1 if label == "contrast" else read.C
            # Independent binomial convolution. Use the source and reference
            # counts separately, including every possible assignment to arms.
            swap = 0.0
            for z in r["groups"]:
                g, x = z["g"], z["route"]
                p = 4**g / (1 + 4**g)
                a = source_test.count_law(2 - g, c)
                b = source_test.count_law(2 + g, c)
                mu = (1 - p) * a + p * b
                var = ((np.arange(5) - mu @ np.arange(5)) ** 2) @ mu / 32
                expected = 0.5 + ((b if x else a) - mu) @ np.arange(5) / 8
                assert np.isclose(z["target"], expected)
                t = (expected - 0.5) / var
                swap += t * (z["hits"] / 8 - z["n"] / 2)
                for i, n in enumerate(z["distances"]):
                    factor = (np.exp(t * i / 8) + np.exp(-t * i / 8)) / 2
                    swap -= n * np.log(factor)
            assert np.isclose(swap, r["swap"], atol=1e-10, rtol=0)
    assert archive["L2"]["contrast"]["swap"] > source_test.CUT
    assert archive["L3"]["contrast"]["swap"] < source_test.CUT
    assert all(
        x["contrast"]["swap"] < source_test.CUT for k, x in archive.items() if "-" in k
    )
