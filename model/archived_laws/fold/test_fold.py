"""Compare two realizations of the same questions over all positive branches."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
import gzip
import json
import pytest

from . import architecture, instrument, law, play, relay, run

X, Y, Z = law.axes
SIGNS = (-1, 1)


class Query(Exception):
    pass


class Reader:
    """Stop at the first unknown answer, before drawing either line."""

    def __init__(self, g, path):
        self.g = g
        self.prefix = iter(path)
        self.count = 0

    def issue(self, key, which, r, d):
        assert law.dot(r, r) <= 1 and law.dot(d, d) == 1
        assert key == (relay.AB if not self.count else relay.BC)
        self.count += 1
        answer = next(self.prefix, None)
        if answer is None:
            raise Query(law.dot(r, d))
        return answer


def terminal(g, pair, settings):
    leaves = Counter()

    def walk(path, mass, table):
        n = len(path)
        a, b = g.desk[relay.AB]
        _, c = g.desk[relay.BC]
        try:
            relay.run(
                Reader(g, path),
                relay.Home(a, pair[0]),
                relay.Home(b, X),
                relay.Home(c, pair[1]),
                settings,
            )
        except Query as exc:
            m = exc.args[0]
        else:
            assert n == 5
            leaves[path] = mass
            return
        if n < 3:
            q = ((Z, Z, None), (None, X, X), (None, Z, None))[n]
            assert m == 0
        else:
            s, t, u = path[:3]
            if settings is None:
                q = ((law.scale(t, X), None, X), (Z, None, law.scale(s * u, Z)))[n - 3]
            else:
                d, e = settings
                q = (
                    ((t * d[0], t * d[1], d[2]), None, None),
                    (None, None, relay.orient(e, s * u)),
                )[n - 3]
        assert m == law.dot(q[play.selected(q)[0]], play.vector(table, q))
        for r in SIGNS:
            if 1 + r * m:
                nxt = play.after(table, q, r) if n < 4 else None
                walk(path + (r,), mass * Q(1 + r * m, 2), nxt)

    walk((), Q(1), play.initial((pair[0], X, pair[1])))
    assert sum(leaves.values()) == 1
    for h in product(SIGNS, repeat=5):
        assert leaves[h] == leaves[(1, 1, 1) + h[-2:]]
    return leaves


def average(rows):
    return tuple(Q(sum(v), len(v)) for v in zip(*rows, strict=True))


def test_joint_detector_and_ordinary_readings():
    g = architecture.bind()[20]
    pairs, panels = run.openings()
    results = []
    for pair in pairs:
        single = {}
        corr = {}
        for d, e in product(law.axes, repeat=2):
            leaves = terminal(g, pair, (d, e))
            for index, offset in (((0, d), -2), ((1, e), -1)):
                mean = sum(h[offset] * p for h, p in leaves.items())
                assert single.setdefault(index, mean) == mean
            corr[d, e] = sum(h[-2] * h[-1] * p for h, p in leaves.items())
        xx, yy, zz = (corr[d, d] for d in law.axes)
        assert (xx, yy, zz) == (pair[0][0], -pair[0][0] * pair[1][2], pair[1][2])
        joint = terminal(g, pair, None)
        rate = sum(p for h, p in joint.items() if h[-2:] == (-1, -1))
        assert rate == Q(1 - xx - yy - zz, 4)
        results.append((*single.values(), *corr.values(), rate))
    rows = {name: average([results[i] for i in ids]) for name, ids in panels.items()}
    for s in SIGNS:
        for d in "XZ":
            assert rows[f"{d}/{s}"] == rows[f"{d}2/{s}"]
        for d in "XYZ":
            assert rows[f"{d}/{s}"][-1] == Q(1 - s, 4)
    null = average([rows[k] for k in ("aligned", "X/-1", "Z/-1", "Y/1")])
    assert null == rows["tilted"] == (0,) * 15 + (Q(1, 4),)
    assert rows["X/1"][-1] + rows["Z/1"][-1] < null[-1]


def test_closed_controller_and_input_domain():
    settings = run.triad((X, Y, Y))
    assert play.register((X, X, X), settings) == settings
    with pytest.raises(ValueError):
        play.register((X, X, X), [((0,), ((Z, Z, None),) * 2)])
    for q in (
        (None, None, None),
        (X, X, X),
        ((0, 0, 0), None, None),
        ((0, 0, 1.0), None, None),
    ):
        with pytest.raises(ValueError):
            play.register((X, X, X), [((), (q,))])
    with pytest.raises(ValueError):
        run.crossed(
            architecture.bind()[20], 1, ((0, 0, 0), X), None, False, instrument.P
        )


def test_replay_and_controls():
    g = architecture.bind()
    archives = {}
    for n, screen in g.items():
        archived = gzip.decompress((run.HERE / f"homes{n}.json.gz").read_bytes())
        assert run.encode(run.capture(screen, n == 80)) == archived
        archives[n] = archived
    report = run.summary(g, archives)
    assert json.loads(json.dumps(report, default=str)) == json.loads(
        (run.HERE / "results.json").read_text()
    )
    pairs, _ = run.openings()
    for kind, i, seed, signs in report["signs"]:
        a, b, c = signs[-3:]
        if kind == "joint":
            for x, sign in zip((pairs[i][0][0], pairs[i][1][2]), (b, c), strict=True):
                if abs(x) == 1:
                    assert sign == ("+" if x > 0 else "-")
        elif kind == "ordinary":
            assert (b == c) == (i != 1)
        elif kind == "phase control":
            assert b == c
        elif i < 4:
            assert ((a + b + c).count("-") % 2) == int(i != 0)
        elif i == 4:
            assert a == b == c


def test_exact_helper_and_blank_detector():
    screen = architecture.bind()[20]
    a, b = screen.desk[relay.AB]
    _, c = screen.desk[relay.BC]
    with pytest.raises(ValueError):
        relay.run(
            Reader(screen, ()),
            relay.Home(a, X),
            relay.Home(b, (1.0, 0, 0)),
            relay.Home(c, Z),
            None,
        )
    assert not run.crossed(screen, 1, (X, Z), None, False, instrument.phi)
