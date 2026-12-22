"""Direct branch checks and independent calculations on the full comparison."""

from itertools import product

from flint import ctx, arb
import numpy as np
import pytest

from ... import candidate as law
from ...quantum.instrument import Branch
from ..radar import generate, reciprocal
from . import audit, certificate, instrument, inversion, paths, reader, renewal


def test_native_vs_unmodified_sender():
    original = reciprocal.solve(13)["ready"]
    P, N, _ = renewal.observed(0)
    np.testing.assert_allclose(P, original[0], rtol=0, atol=2e-13)
    np.testing.assert_allclose(N, original[1].sum(axis=1), rtol=0, atol=1e-9)
    with pytest.raises(ValueError):
        reader.setup(12)


@pytest.mark.parametrize("control", [False, True])
def test_one_source_many_senders(control):
    d, q = renewal.calibration()
    data = {a: renewal.observed(a, control=control) for a in reader.senders()}
    model = reader.fit(0, *data[0][:2], d, q)
    misses = []
    for a, (p, n, h) in data.items():
        np.testing.assert_allclose(p.sum(axis=0), 1, atol=2e-13, rtol=0)
        np.testing.assert_allclose(p.sum(axis=1), 1, atol=2e-13, rtol=0)
        direct = renewal.observed(a, control=control, grounded=True)
        for actual, by_stopping in zip((p, n, h), direct, strict=True):
            np.testing.assert_allclose(actual, by_stopping, atol=1e-9, rtol=0)
        read = reader.decode(a, p, n, d, q)
        np.testing.assert_allclose(read, h, rtol=0, atol=5e-10)
        guess = reader.predict(a, model, d, q)
        misses.append(
            [np.max(abs(row - now)) for row, now in zip((p, n, h), guess, strict=True)]
        )
    if control:
        assert np.max(misses) < 1e-9
    else:
        worst = np.max(misses, axis=0)
        assert 2.38e-7 < worst[0] < 2.39e-7
        assert 0.000338 < worst[1] < 0.000339
        assert 4.30e-5 < worst[2] < 4.31e-5


def test_predicted_withheld_clocks():
    direct, data = certificate.certify()
    assert 3.48e-11 < float(direct["remote"]["determinant"]) < 3.49e-11
    assert 1.63e-11 < float(direct["core"]["determinant"]) < 1.65e-11
    assert [r[-1] for r in direct["source_by_launch"]] == [
        "0.83734299796720",
        "0.83734541515193",
        "0.83734268771782",
    ]
    with ctx.workprec(420):
        check = audit.check_table(data)
        assert check["entries"] == 729
    archive = audit.archive()
    assert [row[1] for row in archive["rows"]] == [13, 0, 17, 7]


def native(word):
    # Evaluate positive branches through the original compare, without
    # prescribing angles or importing a score-space transfer operator.
    basis = [0, 1, 2]
    weight = np.exp(-law.BETA * np.array([0.0, 1.0, 1.0]))
    total = 0.0
    turns = sum(kind == "load" and bool(u and v) for kind, i, j, u, v in word)
    for k in basis:
        for choices in product((0, 1), repeat=turns):
            sim = generate.opening(9)
            sim.hands[13] = np.eye(5)[k]
            chance = weight[k] / weight.sum() / 2**turns
            bits = iter(choices)
            for kind, i, j, u, v in word:
                setting = next(bits) if kind == "load" and u and v else int(i > j)
                idx = sim.mesh.pair.tolist().index(sorted((i, j)))
                ask = law.Opportunity(kind, idx, setting)
                answers = [1 - u, 1 - v] if i < j else [1 - v, 1 - u]
                _, seen = sim.compare(ask, Branch(answers))
                for row, pick in zip(seen, answers, strict=True):
                    chance *= row["probabilities"][pick]
            total += chance
    return total


def test_identified_operations_match_each_native_offer():
    route = [
        ("reserve", 9, 18, 1, 1),
        ("load", 18, 13, 1, 1),
        ("reserve", 18, 13, 1, 1),
        ("load", 13, 12, 1, 1),
        ("load", 13, 14, 1, 1),
        ("reserve", 13, 14, 1, 1),
        ("load", 13, 18, 1, 1),
        ("reserve", 14, 19, 1, 1),
    ]
    with ctx.workprec(420):
        model, d, q = inversion.identify(paths.probabilities(60), 60)
        detector = instrument.recover(model, d, q)
        # Compare mixed approval and wait outcomes with both price levels.
        for end in (2, 4, 8):
            for kind in ("reserve", "load"):
                for u, v in product((0, 1), repeat=2):
                    test = route[:end] + [(kind, 13, 14, u, v)]
                    result = instrument.likelihood(detector, 9, test)
                    assert result.rad() < arb("1e-12")
                    assert 0 < result < 1
                    assert float(result) == pytest.approx(
                        native(test), abs=2e-14, rel=1e-12
                    )
        # Swapping the two turns at the holding source preserves prices
        # and approval counts. It changes the chance of a later wait.
        original = route + [("load", 13, 14, 0, 1)]
        changed = original.copy()
        changed[3], changed[4] = changed[4], changed[3]
        p = instrument.likelihood(detector, 9, original)
        q = instrument.likelihood(detector, 9, changed)
        assert float(q) == pytest.approx(native(changed), abs=2e-14, rel=1e-12)
        assert arb("0.00001573") < q - p < arb("0.00001574")
