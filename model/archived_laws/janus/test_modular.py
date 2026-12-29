"""Recheck ordinary records, complete receipts and two held-out schedules."""

from itertools import product
import json
from math import isclose, log

from . import law, network
from .modular import collect, ordinary, reader


def test_ordinary_words_and_views():
    saved = json.loads((reader.ROOT / "views.json").read_text())
    assert saved == json.loads(
        json.dumps(
            dict(transition=ordinary.transition_check(), books=ordinary.check_views())
        )
    )
    assert saved["transition"]["triple_words"] == 92928
    assert saved["books"]["total_views"] == 3120
    assert saved["books"]["two_oblique_turns"] == dict(AA=106, AB=35, BA=43, BB=10)


def test_turn_surveys():
    actual = reader.analyze()
    saved = json.loads((reader.ROOT / "results.json").read_text())

    def same(x, y):
        if isinstance(x, dict):
            return x.keys() == y.keys() and all(same(x[k], y[k]) for k in x)
        if isinstance(x, list):
            return all(same(a, b) for a, b in zip(x, y, strict=True))
        if isinstance(x, float):
            return isclose(x, y, rel_tol=1e-12, abs_tol=1e-12)
        return x == y

    assert same(actual, saved)
    assert actual["complete_runs"] == 8640
    assert actual["home5"][:2] == [2, 3]
    assert actual["home19"][-2:] == [3, 3]
    for name, d in actual["menus"].items():
        assert d["directions"] == 11 and d["runs"] == 1728
        if name[0] != name[1]:
            assert d["blind_transfer"]["final_mismatch"] == 0
            assert d["blind_transfer"]["derivatives"][0] > 0.58
            assert max(map(abs, d["relocation"]["full"])) < 1e-12
        else:
            assert isclose(d["mismatch_contrast"], 2 / 5)
            assert isclose(d["uniform_poles_contrast"], 4 / 9)


def test_direct_entropy_and_blind_prediction():
    # Direct finite changes on all q→q+1 transfers. No turn grouping needed.
    for name in ("10", "15"):
        e, f = map(int, name)
        tables = reader.load(name)[0]
        returns = [reader.load(q + q)[0] for q in name]

        def entropy(t):
            return -sum(
                v * log(v) for m in t.values() if (v := reader.real(m) / 1600) > 0
            )

        def miss(t):
            return sum(
                reader.real(m) / 1600 for (_, last), m in t.items() if last[-1] < 0
            )

        eps = 1 / 40
        ref = 1 / 12
        kl = sum((ref + s) * log((ref + s) / ref) for s in [eps, -eps])
        assert kl > 0
        for q in range(12):
            r = (q + 1) % 12
            prediction = 2.5 * reader.H * sum(miss(a[r]) - miss(a[q]) for a in returns)
            before = sum(ref * entropy(t) - ref * log(ref) for t in tables)
            after = 0.0
            for k, t in enumerate(tables):
                weight = ref + eps * ((k == r) - (k == q))
                after += weight * (entropy(t) - log(weight))
            assert abs(after - before - eps * prediction + kl) < 1e-12


def test_receipts_other_schedules():
    contacts = network.levels()[0][0].across.tolist()
    for name, order, (q, u, v) in product(
        reader.MENUS, (0, 1), [(0, 2, 4), (7, 5, 11), (1, 8, 0)]
    ):
        e, f = map(int, name)
        tape = list(law.opening(20, 321))
        tape[0] = (e, ((e, e), (q, u), (f, v)))
        _, books, _, _ = law.run(0, tuple(tape), order=order)
        final = books[19][-1][0][0]
        assert collect.read(books[5][0], contacts) == final[:2]
        assert collect.read(books[5][1], contacts) == final
        assert collect.read(books[19][4], contacts) == final
        assert [p.q for p in final] == [e, q, f]
        sign = "".join("+-"[s < 0] for p in final for s in (p.x, p.y, p.w))
        saved = json.loads((reader.ROOT / f"menu{name}.json").read_text())
        assert saved["words"][q * 144 + u * 12 + v] == sign
