"""Turn named local records, motor door phases and enrolled echoes into date inequalities."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LEGS = HERE.parents[1]
OPT = run_path(str(LEGS.parent / "live_ruler/motors/optical/read.py"))
P = OPT["W"]["R"]["PREFIX"]
GET = OPT["M"]["load"]
ZERO = OPT["ZERO"]
ROOT = OPT["ROOT"]
term = OPT["term"]


def eq(edges, a, b, w):
    edges.extend(((a, b, w, False), (b, a, tuple(-v for v in w), False)))


def read(*, held=True, clock="doors"):
    original = GET(LEGS / "books.json.gz")["14"]
    rep = GET(LEGS / "witness/books.json.gz")["14"]
    old = original["trials"]["C3"]
    actu = rep["trials"]["C3"]
    house, mnt = next(iter(actu["continuation"].items()))
    case = old["continuation"][house]
    stations = case["stations"]
    motors = case["motors"]
    x, y, z = stations
    edges = []
    flight = ()
    held_replies = {}
    new = GET(HERE / "books.json.gz")
    assert new["14"] == new["18"]
    actual = new["14"]

    def add(shot, chart, label, echo):
        assert OPT["W"]["R"]["cut_book"](shot, original["sources"], old) == ([], True)
        rows = [{"words": shot["words"]}]
        frames, tickets, _ = P["streams"](rows, chart, ())
        _, _, _, parents, _ = P["R"]["clock_order"](rows, chart, ())
        seq = Counter()
        keys = {}
        issue_ranks = defaultdict(list)
        for n, (s, tk, inc, _) in frames.items():
            seq[s] += 1
            track = s in stations or (clock != "original" and s in motors)
            k = (
                (
                    s,
                    old["formation"].get(str(s), ""),
                    shot["words"][str(s)][: 2 * seq[s]],
                )
                if track
                else (label, n)
            )
            keys[n] = k
            if inc and s in stations:
                j = stations.index(s)
                if tk[1] == motors[j] and tk[3] <= shot["turns"][j]:
                    eq(edges, ("motor origin", j), k, term(j, tk[3]))
            if not inc and s in motors and clock in ("doors", "thirds"):
                j = motors.index(s)
                if tk[3] > shot["turns"][j]:
                    continue
                door = chart[str(s)]["doors"].index(tk[2])
                phase = ("motor emission", j, door)
                eq(edges, phase, k, term(j, tk[3] - 1))
                if tk[3] == 1:
                    issue_ranks[j].append(phase)
        if clock == "thirds":
            for j, stamps in issue_ranks.items():
                assert len(stamps) == 3
                for a, b in zip(stamps, stamps[1:]):
                    eq(edges, a, b, term(j, F(1, 3)))
        for n, pr in parents.items():
            edges.extend((keys[u], keys[n], ZERO, True) for u in pr)
        times = {
            tk: (keys[d["send"][0]], keys[d["receive"][0]])
            for tk, d in tickets.items()
            if "receive" in d
        }
        if echo:
            signals = OPT["W"]["R"]["PULSE"]["echo_tickets"](rows, chart, echo)
            for signal in signals:
                eq(edges, *times[signal], term(3 if x in echo else 4, 1))
        return times

    for t in (2, 3, 4) if held else (3,):
        for label, rec in actual["triggers"][str(t)].items():
            sh = rec["shot"]
            if t == 3:
                assert sh == case["shots"][label]
            echo = (
                tuple(stations["XYZ".index(c)] for c in label)
                if label in ("XY", "YX", "YZ", "ZY")
                else None
            )
            assert sh["done"] == (label != "idle")
            if rec["cut"]:
                assert OPT["W"]["R"]["cut_book"](
                    rec["cut"], original["sources"], old
                ) == ([], True)
            name = (t, label)
            time = add(sh, actual["roster"], name, echo)
            if echo:
                held_replies[name] = time[0, *echo, 1]
            if label == "flight":
                assert time[0, x, y, 1] == held_replies[t, "XY"]
                if t == 3:
                    flight = (*time[0, x, y, 1], *time[0, y, z, 1])
    for label, data in mnt["observations"].items():
        time = add(
            data["shot"],
            rep["roster"],
            ("relay", label),
            (y, z) if label in ("one", "six") else None,
        )
        if label in ("one", "six"):
            assert time[0, y, z, 1] == flight[2:]
    for j in range(1, 5):
        edges.append((ROOT, ROOT, term(j, -1), True))
    return sorted(set(edges), key=repr), flight


def example(edges, f):
    r = edges.copy()
    for node, date in (
        (("motor origin", 1), F(11, 64)),
        (("motor origin", 2), -F(59, 64)),
        (f[0], F(97, 32)),
    ):
        eq(r, ROOT, node, term(0, date))
    return r


def fixed_example(edges, flight):
    """The previously published fixed periods, origins, first issue and first transit."""
    out = example(edges, flight)
    for j, number in ((1, 1), (2, 1), (3, F(1, 8))):
        w = list(term(j, 1))
        w[0] = -number
        eq(out, ROOT, ROOT, tuple(w))
    return OPT["band"](out, F(997, 1000), F(998, 1000))


def forward_only(edges, flight):
    out = OPT["clock_order_only"](edges)
    eq(out, flight[0], flight[1], term(3, 1))
    eq(out, flight[2], flight[3], term(4, 1))
    return OPT["band"](out, F(997, 1000), F(998, 1000))
