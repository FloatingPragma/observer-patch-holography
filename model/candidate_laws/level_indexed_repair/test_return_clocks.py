"""Cross-check the return formula, held increments and deliberately wrong controls."""

from importlib import import_module
from itertools import product
import json
from pathlib import Path
import subprocess
import sys


PACKAGE = "model.candidate_laws.level_indexed_repair.experiments.transverse_survey"
predict = import_module(f"{PACKAGE}.reciprocal_beams.return_clocks.predict")


HERE = Path(__file__).parent / "experiments/transverse_survey/reciprocal_beams/return_clocks"


def test_caller_memory():
    subprocess.run([sys.executable, "-IBS", str(HERE / "kick_precision.py")], check=True)


def test_replay():
    subprocess.run([sys.executable, "-IBS", str(HERE / "audit_returns.py")], check=True)
    data = json.loads((HERE / "readings.json").read_text(encoding="utf-8"))
    serial = data["forecast"]
    assert (serial["arms"], serial["paths"]) == (48, 3840)
    assert serial["parentGaps"] == {"1": 4918, "2": 666}
    assert len(serial["wrongWithExtra"]) == 8 and min(serial["wrongWithExtra"]) == 54
    shifts = data["sources"]["shifts"]
    assert shifts[2] == shifts[6] == [3, 3, 3, 0]
    assert shifts[1][:3] == shifts[7][:3] and shifts[1][3] != shifts[7][3]
    assert shifts[0] == shifts[11] == [0] * 4
    assert data["timing"]["sourceTest"]["additional"] == {"correct": 42, "wrong": 22}
    for key, count in (("design", 629), ("transfer", 584)):
        group = data["whole"][key]
        assert group["first"]["clocks"] == count
        assert group["both"] == {"clocks": 720, "returns": 240, "phases": [1] * 10}
    prior = list(data["prior"].values())
    assert len(prior) == 6 and all(r["increments"] == 72 and r["returns"] == 24 for r in prior)
    assert min(r["controlErrors"] for r in prior) == 10
    assert sum(r["controlErrors"] for r in prior) == 92


def test_sharp_prefixes():
    for d in (1, 2, 3, 4):
        p, q = predict.fraction(d)
        r = 3 * q - p
        a = predict.word(d, p, q + r - 1)
        b = predict.word(d + 1, q - 1, q + r - 1)
        assert a[:-1] == b[:-1] and a[-1] != b[-1]
        assert len({predict.word(d, z, q - 2) for z in range(q)}) == q - 1
        for z in range(q):
            prefix = predict.word(d, z, q - 1)
            assert list(predict.identify(prefix, [d])) == [(d, z)]
    for depth in (2, 3, 4):
        for phase in range(predict.fraction(depth)[1]):
            bits = predict.word(depth, phase, 75)
            assert list(predict.identify(bits, (2, 3, 4))) == [(depth, phase)]


def test_catcher_ambiguity():
    for depth in (2, 3, 4):
        inside = predict.BRANCH[:depth]
        orders = [predict.DOORS[h] for h in inside]
        a, b = [h for h in orders[-1] if h != inside[-2]]
        swap = {a: b, b: a}
        first = list(predict.predict_routes(orders, 156))
        orders[-1] = tuple(swap.get(x, x) for x in orders[-1])
        other = list(predict.predict_routes(orders, 156))
        assert first != other
        assert [tuple(swap.get(h, h) for h in path) for path in first] == other


def test_prefix_stops_on_receipt():
    def first_book():
        for answer in predict.word(3, 17, 75):
            yield 1
            yield 4 if answer else 3
        raise AssertionError("Reader used the future")

    d, z, paths = predict.forecast(first_book())
    assert (d, z) == (3, 17)
    assert paths[4:7] == ((1, 4, 13), (1, 4, 15, 4, 1), (1, 4, 13))


def test_unmounted_counts_against_sequential_issues():
    unmounted = import_module(f"{PACKAGE}.reciprocal_beams.return_clocks.unmounted")

    line = [1, 2, 3]
    for flips in product((False, True), repeat=3):
        doors = [[0, 2, 4], [1, 3, 5], [2, 6, 7]]
        near = {h: row[::-1] if flip else row for h, row, flip in zip(line, doors, flips)}
        states = unmounted.rotations(line, near)
        for z, orders in states.items():
            for batch in product(range(3), repeat=3):
                counts = [0] * 8
                for h, n in zip(line, batch):
                    for _ in range(n):
                        pos = h
                        while pos in line:
                            counts[pos] += 1
                            pos = orders[pos - 1][(counts[pos] - 1) % 3]
                        counts[pos] += 1
                end, ticks = unmounted.advance(line, states, z, batch)
                assert ticks == (counts[1], counts[2], counts[3], counts[0])
                assert [states[end][i - 1][0] for i in line] == [
                    orders[i - 1][counts[i] % 3] for i in line]
