"""Independent public appointment, inherited gate, all-age and failed-arm controls."""

from collections import Counter
from itertools import pairwise

from mpmath.ctx_iv import MPIntervalContext

from . import strict_component as c


def test_appointment_and_real_alternatives():
    homes, route, edges = c.read()
    assert len(homes) == 11
    assert [i - 1565594000 for i in route] == [287, 286, 281, 283, 282]
    assert [e[0] for e in edges] == [4, 5, 6, 7, 10, 11, 12, 22, 24]
    assert c.archived(homes, route, edges) == (1, 4, (6, 5, 2, 6))
    # Reverse names and retain only local order. No branch data enter selection.
    order = {-k: [(r, -h) for r, h in c.order(v)] for k, v in homes.items()}
    assert c.locate(order, -c.stream.PANEL[4]) == tuple(-h for h in route)
    for stock in range(1, 6):
        ready = Counter()
        rejected = 0
        for (guard, field, a, b, ok), count in c.fresh(
            homes, route, edges, stock
        ).items():
            if ok:
                ready[a, b] += count
            if field == 4 and guard != 1:
                rejected += count
        assert ready == {(4, stock): 4, (5, stock): 4}
        assert rejected == (8 if stock <= 3 else 0)


def test_free_rates_and_early_copy():
    _, (_, _, x, y, _), _ = c.read()
    for tag in (4, 5):
        j = 1 - c.law.Q[tag]
        for colour in (1, 2, 3):
            start = c.law.launch((tag, colour), [0])
            # Terminal detection even after copying and forgetting the first location.
            at_one = c.law.release(start, [(x, y)], 1)
            copied = {(w, f, (w[1],)): z for (w, f, _), z in at_one.items()}
            for n in (1, 2, 3, 4, 37, 1234):
                p = c.rate(j, 1)
                for state, t, expected in (
                    (start, n, c.rate(j, n)),
                    (copied, n - 1, p + (1 - 2 * p) * c.rate(j, n - 1)),
                ):
                    rates = c.law.distribution(c.law.release(state, [(x, y)], t))
                    assert set(rates) == {((tag, colour), (0,)), ((colour, tag), (j,))}
                    assert abs(rates[(colour, tag), (j,)] - expected) < 2e-12


def test_uniform_three_stop_margin():
    iv = MPIntervalContext()
    iv.dps = 32
    g = iv.pi / 4
    for j in (1, 4):
        w = iv.sqrt(g * g + (iv.mpf(j * j) / 216) ** 2)
        a = (g / w) ** 2
        lower = a * iv.sin(2 * w) / 2
        copied = a * abs(1 - 2 * a * iv.sin(w) ** 2)
        assert g < w < iv.pi / 2
        assert lower > 0.4955 and copied < 0.0019
        # One orientation has weight at least half. Failures scored zero.
        assert lower / 16 - 2 * 0.007 > 0.015 > copied / 8 + 2 * 0.007


def test_shared_origins_cannot_be_a_separate_enrolled_tree():
    catalogue = (c.stream.ROOT / "catalogue/central.json").read_bytes()
    assert (
        c.sha256(catalogue).hexdigest()
        == "7ab257139a326d23012a7b8a96458d09ebfa4bfb096f085501513b041b12b696"
    )
    actual = {
        frozenset(row["owners"]) for row in c.json.loads(catalogue) if row["depth"]
    }
    loop = [1597150000 + i for i in (1118, 1113, 1115, 1114, 1117, 1119, 1118)]
    assert loop[0] == c.stream.PANEL[0]
    assert all(frozenset((a, b)) in actual for a, b in pairwise(loop))
