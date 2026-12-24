"""Compare two disclosures on the same launch, and independently score the archive."""

from itertools import product
import json

import numpy as np

from . import read, means


def saved(name):
    return json.loads((read.HERE / (name + ".json")).read_bytes())


def test_report_and_hold():
    key = "L2-826093"
    root = read.source.records.generate.HERE
    job = (
        "sample",
        key,
        root / "sample" / "spindle",
        json.loads((root / "spindle.json").read_bytes())[key],
    )
    _, info, tape = read.source.extract(job)
    data = read.measure(info, tape)
    (i,) = np.flatnonzero((data["t"] == 1) & (data["e"] == 238))
    assert data["q"][i] == data["X"][i] == 1
    mesh, _, _, held = read.source.collect(info, tape)
    (h,) = np.flatnonzero((held["t"] == 1) & (held["e"] == 238))
    assert held["g"][h] == held["bit"][h] == 1
    np.testing.assert_array_equal(mesh.pair[238], [118, 124])
    np.testing.assert_array_equal(
        [info["partners"][k] for k in (118, 124)], [[124, 119, 69], [118, 127, 113]]
    )
    np.testing.assert_array_equal(
        [data[k][i] for k in ("c", "d", "Y")], [[1, 1], [2, 1], [2, 1]]
    )
    scored = read.score(data)
    for k, row in saved("read")["cases"][key]["groups"].items():
        for name, v in row.items():
            np.testing.assert_allclose(scored[k][name], v, atol=1e-9, rtol=0)

    # Enumerate the two arms on a retained set of outside inputs.
    def events(x):
        for i, j, k, last in product(range(2), repeat=4):
            a = (1 + x + 1 + i) // 2
            b = (2 - x + 1 + k) // 2
            y1 = (a + 2 + j) // 2
            y2 = (b + 1 + last) // 2
            reports = y1 == 2 and y2 == 1
            yield reports, reports and a == 1 + x and b == 2 - x

    np.testing.assert_array_equal(
        [np.sum(list(events(x)), axis=0) for x in (0, 1)], [[6, 2], [12, 8]]
    )


def test_predictions_before_the_path():
    # Exact checks over both outputs at every preparation, with a launch coin hidden.
    for q in [-1, 1]:
        controls = np.array(list(product(range(3), repeat=4)))
        settings = np.repeat(controls, 9, axis=0)
        outcome = np.tile(
            np.array(list(product(range(3), repeat=2))), (len(controls), 1)
        )
        c, d = np.split(settings, 2, axis=1)
        p = read.likelihood(np.full(len(c), q), c, d, outcome)
        z = q * (outcome - (c + 2 * d) / 4) @ np.array([1, -1])
        np.testing.assert_array_equal(p.reshape(-1, 9, 2).sum(1), 1)
        np.testing.assert_array_equal(
            (z[:, None] * p).reshape(-1, 9, 2).sum(1),
            np.tile([-0.25, 0.25], (len(controls), 1)),
        )
        ratio = [np.exp(read.log_gain(p, np.full(len(c), x))) for x in (0, 1)]
        np.testing.assert_allclose(ratio[0] + ratio[1], 2, atol=1e-14, rtol=0)


def test_archive():
    data = saved("read")
    prior = saved("means")
    assert means.run()["counts"] == prior["counts"]
    assert len(data["cases"]) == 180
    for level, rows in data["panels"].items():
        cases = [r for k, r in data["cases"].items() if k.startswith(level)]
        assert rows["last"] == sum(r["last"] for r in cases) > 0
        for label, row in rows["groups"].items():
            subset = [r["groups"][label] for r in cases]
            for k, v in row.items():
                np.testing.assert_allclose(
                    np.sum([part[k] for part in subset], 0), v, atol=1e-8, rtol=0
                )
            for tag in ("signal", "bias"):
                if tag not in row:
                    continue
                observations = np.repeat(means.SUPPORT, row[tag])
                result = prior["panels"][level][label][tag]
                assert len(observations) == row["n"] == result["n"]
                assert np.isclose(result["mean"], observations.mean())
                for side, end in [(1, "low"), (-1, "high")]:
                    val = result[end]
                    if val is None:
                        continue
                    factors = [
                        np.exp(np.log(1 + u * side * (observations - val)).sum())
                        for u in means.STAKE
                    ]
                    assert np.isclose(
                        np.log(np.mean(factors)), read.CUT, atol=1e-7, rtol=0
                    )
        assert prior["panels"][level]["unequal"]["bias"]["high"] < 0.15
        assert prior["panels"][level]["all"]["signal"]["low"] > 0
