"""Read-only Accord evaluation. A pass can reproduce a failed physical control."""

from copy import deepcopy
import gzip
from hashlib import sha256
import json
from math import atan2, log, pi, sqrt

import numpy as np

from model.executable_model import carrier, validation

from . import audit, axes, memory, runner, unit


DESCRIPTIONS = {
    "observer0": dict(
        title="Observer 0 and the shared load history",
        why="Both endpoints must agree on contacts and ticks across allowed replay orders.",
    ),
    "quantum": dict(
        title="Both answers on all twelve axes",
        why="Every input needs normalized probabilities and a positive chance of either answer.",
    ),
    "memory": dict(
        title="Memory after a load transfer",
        why="Compare the next recorded answers with leaving the memory behind or resetting it.",
    ),
    "axes": dict(
        title="Direction labels across transfers",
        why="Changing a frame throughout a history and changing it at each handoff test different claims.",
    ),
    "clock": dict(
        title="Do different clocks agree?",
        why="A common slowing must survive changing the clock on the same source comparison.",
    ),
    "prices": dict(
        title="Price forecasts without directions",
        why="A simpler reader can use the opening price and earlier signs to predict ticks.",
    ),
}


def _receipt(name):
    return json.loads((audit.HERE / name).read_text(encoding="utf-8"))


def _passed(source, detail):
    return dict(
        status="pass", detail=detail, source=f"model/candidate_laws/accord/{source}"
    )


def _close(actual, expected):
    np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-9, equal_nan=False)


def _instrument():
    gates = runner.gates()
    direct = audit.independent()
    np.testing.assert_allclose(gates, direct, rtol=0, atol=2e-12)
    effects = gates.conj().swapaxes(-1, -2) @ gates
    np.testing.assert_allclose(
        effects.sum(1), np.broadcast_to(np.eye(32), (12, 32, 32)), rtol=0, atol=2e-12
    )
    minima = np.linalg.eigvalsh(effects).min(axis=(0, 2))
    recorded = _receipt("emission.json")["uniform_minimum"]
    _close(minima, [recorded["wait"], recorded["tick"]])
    assert minima.min() > 0.31
    data = _receipt("memory.json")
    _close(memory.directions(), data["axes"])
    transitions = {}
    for j in (1, 2):
        m, residual, single = memory.reduce(gates, j)
        (record,) = [
            row
            for row in data["rows"]
            if (row["j"], row["T"], row["g"]) == (j, runner.LENGTH, runner.BRIDGE)
        ]
        _close(m, record["instrument"])
        assert residual < 1e-11 and single > 0.1
        assert m[1, 0].sum() > m[1, 1].sum() and m[:, 0, 1].sum() > 0
        transitions[j] = m
    return (
        direct,
        transitions,
        _passed(
            "emission.json",
            f"Two gate constructions agree. The minimum probabilities over all inputs and axes are {minima[0]:.5f} for wait and {minima[1]:.5f} for tick.",
        ),
    )


def _replay(gates):
    raw = gzip.decompress((audit.HERE / "observer0.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == audit.PIN
    data = json.loads(raw)
    assert (data["law"], data["level"], data["observer"], data["seed"]) == (
        "accord",
        0,
        0,
        1990003,
    )
    pages = data["result"]["delivered"]
    assert [d["home"] for d in pages] == list(range(20))
    assert pages[0]["records"] == data["result"]["records"]
    board = carrier.federation(0)
    expected = _receipt("audit.json")
    assert validation.registered_seam_digest(board, 0) == expected["carrier"]
    assert expected["pin"] == audit.PIN and data["seed"] == expected["seed"]
    assert max(d["arrival"] for d in pages) == expected["last_delivery"] == 5
    assert all(tuple(r["seam"]) in board.external for d in pages for r in d["records"])
    scores = audit.replay(pages, gates, False)
    assert scores == audit.replay(pages, gates, True)
    assert scores["counts"] == expected["counts"]
    for key in ("fixed_wrong", "high_mean", "high_observed"):
        _close(scores[key], expected[key])
    for area in ("local", "shared"):
        for key, value in scores[area].items():
            _close(value, expected[area][key])
    for live, old in zip(scores["terminal"], expected["terminal"], strict=True):
        for key, value in live.items():
            _close(value, old[key])
    assert runner.run(board, level=0, seed=data["seed"], observer=0) == data["result"]

    # Complement just the signed loads, including the recipients of odd remainders.
    # This paired comparison reuses the supplied record.
    complement = deepcopy(pages)
    for page in complement:
        page["load"] = 2 - page["load"]
        for row in page["records"]:
            for key in ("before", "after"):
                row[key] = [2 - v for v in row[key]]
    assert scores == audit.replay(complement, gates, False)
    complement[0]["records"][0]["mark"][0] ^= 1
    try:
        audit.replay(complement, gates, False)
    except AssertionError:
        pass
    else:
        raise AssertionError("A conflicting endpoint answer survived replay")

    local, shared = scores["local"], scores["shared"]
    assert local["log_vs_reset"] < 0 < shared["log_vs_reset"]
    assert shared["log_vs_fixed"] > 0 and scores["fixed_wrong"] == 10
    return _passed(
        "observer0.json.gz",
        f"Regenerated {shared['questions'] // 2:,} contacts. Both replay orders agree on all 20 pages. Observer 0 recorded {local['positive']} ticks in {local['questions']} questions. A conflicting answer fails.",
    ), _passed(
        "audit.json",
        f"Transferred memory gains {shared['log_vs_fixed']:.2f} nats over fixed and {shared['log_vs_reset']:.2f} over reset overall. Reset leads by {-local['log_vs_reset']:.2f} at 0. Complementing loads preserves the scores.",
    )


def _direction_scores(gates, transitions):
    vectors = memory.directions()
    rotation = np.argmax(vectors[:, [1, 2, 0]] @ vectors.T, axis=1)
    _close(vectors[rotation], vectors[:, [1, 2, 0]])
    frames = (np.arange(12), rotation, rotation[rotation])
    book = _receipt("axes.json")
    # On the low-cost j=1 opening, condition on a positive answer at axis zero.
    state, _ = axes.mark(gates, runner.sector(1, False)[2], 0, 1)
    test = book["tests"][1]
    assert (test["j"], test["high"], test["answer"]) == (1, 0, 1)
    for axis, dot in enumerate(vectors @ vectors[0]):
        _, prob = axes.mark(gates, state, axis, 1)
        _close(prob, test["probability"][str(round(float(dot), 7))])
    scores = []
    trials = []
    final = 0.0
    for index, (j, high, seq) in enumerate(axes.read()):
        state = turned = broken = runner.sector(j, high)[2]
        prior = np.eye(2)[high]
        chart = np.arange(12)
        frame = frames[index % 3]
        previous = None
        for home, axis, mark in seq:
            moved = previous is not None and previous != home
            if moved:
                chart = rotation[chart]
            previous = home
            state, p = axes.mark(gates, state, axis, mark)
            turned, q = axes.mark(gates, turned, frame[axis], mark)
            broken, r = axes.mark(gates, broken, chart[axis], mark)
            forecast = prior @ transitions[j][1].sum(axis=1)
            trials.append((home, j, mark, forecast, prior[1]))
            prior = prior @ transitions[j][mark]
            scores.append((home, moved, log(p / prior.sum()), log(p / r), abs(p - q)))
            prior = prior / prior.sum()
        final += prior[1]
    scores = np.array(scores)
    assert scores[:, 4].max() < 1e-10
    for key, rows in (
        ("shared", scores),
        ("zero", scores[scores[:, 0] == 0]),
        ("first_after_move", scores[scores[:, 1] == 1]),
    ):
        recorded = book["groups"][key]
        assert len(rows) == recorded["count"]
        _close(
            rows[:, 2:4].sum(axis=0),
            [recorded["vs_prices"], recorded["vs_turn_at_each_move"]],
        )
    price, turn = scores[:, 2:4].sum(axis=0)
    assert price > 0 and turn > 0 and scores[scores[:, 0] == 0, 3].sum() < 0
    return (
        np.array(trials),
        final,
        _passed(
            "axes.json",
            f"Shared predictions gain {price:.2f} nats over prices and {turn:.2f} over turning the chart at each move. Constant turns of whole histories preserve probabilities within 1e-10.",
        ),
    )


def _prices(trials, final, transitions):
    recorded = _receipt("prices.json")
    _close(final, recorded["terminal_expected"])
    slopes = []
    for panel in ("zero", "everyone"):
        for j in (1, 2):
            sample = trials[trials[:, 1] == j]
            if panel == "zero":
                sample = sample[sample[:, 0] == 0]
            y, p, b = sample[:, 2:].T
            low, high = transitions[j][1].sum(axis=1)
            slope = (high - low) / (2 * j + 1)
            delta = (2 * j + 1) * (b - 0.5)
            mid = (low + high) / 2
            _close(p, mid + slope * delta)
            estimate = delta @ (y - mid) / (delta @ delta)
            scale = sqrt((delta**2) @ (p * (1 - p))) / (delta @ delta)
            gain = np.log(2 * np.where(y, p, 1 - p)).sum()
            (row,) = [
                r for r in recorded["rows"] if r["j"] == j and r["panel"] == panel
            ]
            assert len(y) == row["questions"] and y.sum() == row["ready"]
            _close([scale, gain], [row["scale"], row["log_vs_fair"]])
            _close(
                [p.sum(), slope, estimate],
                [row["forecast"], row["calibrated"], row["score_estimate"]],
            )
            if panel == "everyone":
                slopes.append(estimate)
    assert slopes[0] < slopes[1] < 0
    return _passed(
        "prices.json",
        f"With directions hidden, the two shared slopes per expected cost are {slopes[0]:.5f} and {slopes[1]:.5f}. The priors use the supplied opening and earlier answers.",
    )


def _clock():
    data = _receipt("unit.json")
    g = data["g"][-1]
    assert g == 1 / 32
    measured = {}
    for size in (2, 4):
        ops, a, b = unit.comparison(size)
        for j in (1, 2):
            shifts = []
            for high in (False, True):
                basis = unit.star(4, j, not high)[0]
                psi = np.kron(basis, ((a + b) / sqrt(2))[:, None])
                x, y, loss = unit.reading(ops, psi, 2 * pi, g)
                assert abs(loss) < 1e-11 and x > 0
                shifts.append(atan2(y, x) / (size * 2 * pi * g * g))
            slope = (shifts[1] - shifts[0]) / (2 * j + 1)
            (row,) = [r for r in data["rows"] if r["hands"] == size and r["j"] == j]
            _close(slope, row["finite"][-1])
            measured[size, j] = slope
    assert measured[2, 1] < 0 < measured[4, 1]
    assert max(measured[2, 2], measured[4, 2]) < 0
    return _passed(
        "unit.json",
        f"Separate two- and four-hand clocks at g = 1/32 give opposite slopes for j = 1 ({measured[2, 1]:.5f}, {measured[4, 1]:+.5f}). Both slopes are negative for j = 2.",
    )


def checks() -> dict[str, dict[str, str]]:
    if not __debug__:
        raise RuntimeError("Run Accord checks with assertions enabled")
    gates, transitions, quantum = _instrument()
    observer0, mobile = _replay(gates)
    trials, final, directions = _direction_scores(gates, transitions)
    return dict(
        observer0=observer0,
        quantum=quantum,
        memory=mobile,
        axes=directions,
        clock=_clock(),
        prices=_prices(trials, final, transitions),
    )
