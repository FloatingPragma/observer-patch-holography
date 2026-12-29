"""Audit the order witness and control on the complete oriented atlas."""

import json

from . import law, order, reader, trial


def test_contact_map_and_launch_order():
    near = law.network.levels()[1][0].across.tolist()
    frames = list(order.charts(near))
    assert len({frame[0] for frame in frames}) == len(frames) == 60
    assert all(frames[0][i] == (i, 0) for i in range(80))
    for frame in frames:
        assert len(frame) == len(set(h for h, _ in frame.values())) == 80
        for h, row in enumerate(near):
            j, shift = frame[h]
            assert [frame[k][0] for k in row] == [near[j][(i+shift) % 3] for i in range(3)]
    assert order.launches(frames[0], 7) == (0, 1, 31)
    assert [s for _, _, s, _ in order.scheduled(frames)] == list(range(44210000, 44210480))


def test_predictions():
    probe, ref = [[5, 2], [10, 2]], [[6, 0], [12, 0]]
    scatter = [[], probe, ref, [[5, 2], [6, 0], [10, 2]],
               [], [[11, 2]], ref, [[6, 0], [11, 2], [12, 0]]]
    fixed = [[], probe, ref, sorted(probe+ref)] * 2
    data = json.loads((trial.HERE / "order.json").read_text())
    for arm, rule, table in zip(data, ("scatter", "fixed"), (scatter, fixed), strict=True):
        assert (arm["rule"], arm["count"]) == (rule, 480)
        assert [x["arrivals"] for x in arm["subsets"]] == table
        for case in range(8):
            marks = tuple(p for i, p in enumerate((0, 1, 31)) if case & (1 << i))
            books = law.settle(1, 44210000+case, rule, negatives=marks)
            record = law.turn.record(1, books)
            reader.turn.validate(record, 1)
            assert order.study(record, {i: (i, 0) for i in range(80)}, rule) == arm["subsets"][case]
    assert data[0]["subsets"][7]["meetings"] == [[3, 16, [0, 2]], [9, 16, [0, 1]]]
