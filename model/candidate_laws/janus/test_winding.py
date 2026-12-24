"""Cross-check endpoint, interior, withheld-page and contact certificates."""

from itertools import product
import json
from pathlib import Path

import pytest

from . import law, network, winding_trial as trial
from .fields import winding as w

HERE = Path(__file__).parent
OBSERVED = json.loads((HERE / "winding.json").read_text())


def test_complete_replays():
    assert trial.run() == OBSERVED
    assert sum(row["summary"]["balanced"] for row in OBSERVED["cases"]) == 1024
    for row in OBSERVED["cases"]:
        n = row["corners"]
        s = row["summary"]
        assert s["balanced"] + s["contour_zero"] == n * (5 if n == 12 else 11)
    assert OBSERVED["interval"]["asynchronous"] == [[], [16, 17, 20, 21]]
    assert OBSERVED["interval"]["peak"][1] == [[0, 1]] * 4 + [[1, 2]]


def test_native_calibration():
    # The folded coordinates must reproduce the unfurled twelve-port comparison.
    for i, j, x, y in product(range(12), range(12), (-1, 1), (-1, 1)):
        p = w.commands([(1, i, x, x)])
        q = w.commands([(1, j, y, y)])
        z = w.form(p, q)
        d = network.side(i, j)
        a, b = (0, d) if law.aligned(i, j) else (d, 0)
        assert z == (a * (1 - x * y), b * (1 - x * y), a * (x + y), b * (x + y))


def test_intersections():
    # Collinear crossing, tangency, near miss, transverse common root and
    # a shared root with negative parameter outside the observed segment.
    o = (0, 0, 0, 0)
    a = (1, 0, 0, 0)
    b = (0, 0, 1, 0)
    assert w.hits(o, a, b) and w.hits(b, a, o)
    assert w.hits(a, o, w.scale(a, -1))
    assert w.hits(a, w.scale(a, -1), a)
    assert not w.hits(a, o, a)
    assert not w.hits(a, a, b)
    c = w.sub(w.scale(a, -1), w.scale(b, 2))
    assert w.hits(a, b, c) and w.hits(c, b, a)
    assert not w.hits(a, w.scale(b, -1), c)
    assert not w.hits(a, b, w.add(c, a))
    assert w.hits((0, 0, 0, -2), (4, 0, 2, 0), (0, -8, 0, 6))
    with pytest.raises(w.ContourZero):
        w.count((1,) + (0,) * 11, (-1,) + (0,) * 11)
    with pytest.raises(w.Unresolved):
        w.arc(a, b, c, 0)


def test_late_page_cannot_enter_forecast():
    start = law.opening(20, 1044)
    _, logs, _, _ = law.run(0, start)
    prefix = {h: logs[h][2] for h in w.PATCH}
    before, options = trial.forecast(prefix)
    assert len({page for page, _ in options}) == 44
    assert before == OBSERVED["cases"][0]["forecast"]
    _, changed, _, _ = law.run(0, trial.flip(start, 19, 2))
    assert prefix == {h: changed[h][2] for h in w.PATCH}
    assert logs[0][-1][19][0][2] != changed[0][-1][19][0][2]
    assert trial.compare(changed)[0] == before
    partial = dict(prefix)
    partial.pop(0)
    with pytest.raises(KeyError):
        trial.forecast(partial)


def test_triangle_witness_and_orientation():
    start = law.opening(20, 1044)
    _, logs, _, _ = law.run(0, start)
    pts = {
        h: w.add(
            w.scale(trial.command(logs[h][2]), 483),
            w.scale(trial.command(logs[h][3]), 517),
        )
        for h in w.LOOPS[1]
    }
    assert w.zeros(tuple(pts[i] for i in (5, 2, 8))) == (1, 1)
    assert w.zeros(tuple(pts[i] for i in (5, 0, 2))) == (0, 1)
    assert w.zeros(tuple(pts[i] for i in (5, 2, 0))) == (1, 0)
    a = tuple(pts[i] for i in w.LOOPS[1])
    assert w.degree(a) == -w.degree(a[::-1]) == -1


@pytest.mark.parametrize("reverse", (False, True))
def test_opening_counts_and_orientations(reverse):
    start = law.opening(20, 1044)
    if reverse:
        start = trial.flip(start, 2, 2)
    _, logs, _, _ = law.run(0, start)
    for k, loop in enumerate(w.LOOPS):
        assert (
            w.fans(tuple(trial.command(logs[h][2]) for h in loop)) == [(1 - k, k)] * 5
        )
    a, b = ({h: trial.command(logs[h][t]) for h in w.PATCH} for t in (2, 3))
    for loop in w.LOOPS:
        for i, j in w.edges(loop):
            assert w.count(a[i], b[j]) == -w.count(b[j], a[i])


def test_interval_with_reference_reader():
    from .fields import pair, cores

    saved = json.loads((law.RECORDS / "pair.json").read_text())["original"]

    def table(v):
        return {
            int(h): pair.commands(
                page for i in log[v - 6] for page in saved["seals"][i][0]
            )
            for h, log in saved["patch_collections"].items()
        }

    assert w.LOOPS == pair.LOOPS
    a, b = table(6), table(7)
    for k, t in enumerate((516, 517, 518)):
        commands = [
            tuple(
                tuple((1000 - t) * x + t * y for x, y in zip(p, q, strict=True))
                for p, q in zip(a[i], b[i], strict=True)
            )
            for i in pair.LOOPS[1]
        ]
        counts = cores.possible_counts(commands)
        assert counts == set(map(tuple, OBSERVED["interval"]["peak"][k]))


@pytest.mark.parametrize("reverse", (False, True))
def test_forecast_every_last_input(reverse):
    start = law.opening(20, 1044)
    if reverse:
        start = trial.flip(start, 2, 2)
    _, logs, _, _ = law.run(0, start)
    prefix = {h: logs[h][2] for h in w.PATCH}
    answer, options = trial.forecast(prefix)
    predicted = dict(options)
    p, slots = start[19]
    seen = set()
    for q, u in product(network.ports, repeat=2):
        changed = (*start[:19], (p, (*slots[:2], (q, u))))
        _, books, _, _ = law.run(0, changed, order=2)
        assert all(books[h][2] == prefix[h] for h in prefix)
        page = books[0][-1][19][0][2]
        seen.add(page)
        assert [
            {h: trial.command(books[h][v]) for h in prefix} for v in (2, 3, 4)
        ] == predicted[page]
    assert len(seen) == answer["options"]
