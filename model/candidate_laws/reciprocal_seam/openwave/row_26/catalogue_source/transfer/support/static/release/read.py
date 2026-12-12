"""Two simultaneous primary releases at a source with a known field difference."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from itertools import product
from pathlib import Path
import sympy as s
from . import ballots
from .. import read as static
from ........electric import repair_terms

OUT = Path(__file__).with_name("readings.json")
X = (1042, 1054, 1055, 1052, 1046, 1047, 1045)
Y = (936, 1028, 1072)
DOUBLES = X[1::2] + Y[1::2]
Q = static.source.Q


def chart():
    a, b = (
        json.loads(p.read_bytes())
        for p in (static.leak.halo.PARENT, static.leak.halo.HALO)
    )
    return static.source.esc.topology({k: a[k] + b[k] for k in ("faces", "missing")})[
        :4
    ]


def put(e, links, i, j, w):
    e[links.index(tuple(sorted((i, j))))] += w if i < j else -w


def setup(links, d, high, reverse, block=(), still=False):
    # Two integer probe settings. Each possible strict link initially reads
    # -1 on one trial and -2 on its partner.
    owners = sorted(set(sum(links, ())))
    stock = {i: 0 for i in owners}
    p = {i: -1 for i in static.MAIN}
    for i in static.MAIN:
        stock[i] = 5
    for i in static.UPPERS:
        stock[i] = 4
    for i, j in static.WORD:
        stock[j if high else i] = 1
    if high:
        for i in ballots.INNER:
            p[i] = p.get(i, 0) - 1
    for i in block:
        j = {X[0]: 968, Y[0]: 664}[i]
        assert stock[i] == 0 and stock[j] == 4
        stock[i], stock[j] = stock[j], stock[i]
    source = d.T * s.Matrix([p.get(i, 0) for i in owners])
    probe = s.zeros(len(links), 1)
    left = 1 + int(reverse)
    for path in (X, Y):
        for k in range(1, len(path), 2):
            i = path[k]
            stock[i] = 5 if still else 6
            put(probe, links, i, path[k - 1], -left)
            put(probe, links, i, path[k + 1], left - 3)
    supplies = [
        (1042, 1043),
        (1055, 1053),
        (1055, 1053, 1050),
        (1055, 1053, 1050, 1073),
        (1046, 1001),
        (1046, 1001, 1003),
        (1046, 1001, 1003, 1000, 1044),
        (1045, 1078),
        (936, 939),
        (1072, 1075),
    ]
    supplies += (
        [(1042, 1043, 1041), (936, 939, 938)]
        if reverse
        else [(1045, 1078, 1079), (1072, 1075, 1074)]
    )
    for path in supplies:
        assert not stock[path[-1]]
        stock[path[-1]] = 1
        for a, b in zip(path, path[1:]):
            put(probe, links, a, b, -1)
    assert not source.dot(probe)
    e = source + probe
    assert d * e == s.Matrix([Q[stock[i]] for i in owners])
    return stock, e


def service(b, stock):
    # Only a double can initiate a nontrivial service. Every neighbour of
    # every double is included, even if a higher ballot has already used it.
    edges = set()
    for i, label in stock.items():
        if label == 6:
            for j in b[i][1]:
                assert i in b[j][1]
                edges.add((i, j))
    order = sorted(edges, key=lambda e: ballots.priority(b, *e), reverse=True)
    strict = []
    state = stock.copy()
    for i, j in order:
        arms = repair_terms(state[i], state[j])
        if len(arms) == 1:
            z = arms[0]
            assert (z.left, z.right, z.flux) == (state[i], state[j], 0)
        else:
            assert (state[i], state[j]) == (6, 0)
            assert (
                sorted((v.left, v.right, v.flux) for v in arms)
                == [(4, 5, 3)] * 2 + [(5, 4, 0)] * 2
            )
            assert all(abs(v.amplitude) == s.Rational(1, 2) for v in arms)
            assert all(
                all(len(repair_terms(x, y)) == 1 for y in range(7)) for x in (4, 5)
            )
            state[i], state[j] = arms[0].left, arms[0].right
            strict.append((i, j))
    return strict


def pilot(chart, pair, targets):
    links, d, c, a = chart
    idx = links.index(pair)
    assert sum(abs(x) for x in c[idx, :]) == 2
    # Prior to the free comparison substitute a single lower for each
    # double, leaving the prepared charge and field unchanged.
    for high in (False, True):
        stock, _ = setup(links, d, high, False, still=True)
        assert not service({}, stock)
        v = static.source.Q[stock[pair[1]]] - static.source.Q[stock[pair[0]]]
        assert v and static.source.stroke(stock, links, (idx,))[0][idx] == v
    e = s.eye(len(links))[:, idx]
    mag = s.zeros(c.cols, 1)
    rows = []
    for n in range(4):
        row = []
        for i in targets:
            contacts = [j for j, x in enumerate(links) if i in x]
            assert all(sum(abs(x) for x in c[j, :61]) == 2 for j in contacts)
            row.append(str(max(abs(e[j]) for j in contacts)))
        rows.append(row)
        mag -= a.inv() * c.T * e / 3
        e += c * mag / 3
    return rows


def listener(chart, events, key):
    links, d, c, a = chart
    test = ((993, 995), (664, 667), (736, 784))
    taps = [links.index(e) for e in test]
    assert all(sum(abs(k) for k in c[i, :61]) == 2 for i in taps)
    e = s.zeros(c.rows, 1)
    # Compare raw means. The static translation is silent on these disjoint taps.
    for name, sign in (("low", -1), (key, 1)):
        for i, j in events[name]["openings"]:
            put(e, links, i, j, s.Rational(3, 2) * sign)
    assert all(sum(abs(x) for x in c[i, :]) == 2 for i, z in enumerate(e) if z)
    b = s.zeros(c.cols, 1)
    out = []
    for n in range(4):
        out.append([str(e[i]) for i in taps])
        b -= a.inv() * c.T * e / 3
        e += c * b / 3
    return out


def run(collider=None):
    b = {int(k): v for k, v in json.loads(ballots.FILE.read_bytes()).items()}
    if collider:
        assert ballots.archive(collider) == b
    cone = ballots.cone(b)
    reached = {w[-1] for w in cone} - ballots.SUPPORT
    assert len(reached) == 28 and X in cone and max(map(len, cone)) == len(X)
    assert Y in cone
    for i in ballots.INNER:
        assert set(b[i][1]) <= ballots.SUPPORT
    g = chart()
    links, d, c, a = g
    assert all(tuple(sorted((i, j))) in links for i in DOUBLES for j in b[i][1])
    events = {}
    for high, block in (
        (False, ()),
        (True, ()),
        (False, (1042,)),
        (False, (936,)),
        (False, (1042, 936)),
    ):
        key = "high" if high else "low" + "".join("-" + str(k) for k in block)
        costs = []
        for reverse in (False, True):
            stock, e = setup(links, d, high, reverse, block)
            strict = service(b, stock)
            expected = [
                (path[i], path[i + (1 if high or path[0] in block else -1)])
                for path in (X, Y)
                for i in range(1, len(path), 2)
            ]
            assert sorted(strict) == sorted(expected)
            bills = []
            for outcomes in product((0, 1), repeat=4):
                after = e.copy()
                for (i, j), moved in zip(expected, outcomes, strict=True):
                    put(after, links, i, j, 3 * moved)
                bills.append((after.dot(after) - e.dot(e)) / 36)
            costs.append(bills)
            if reverse:
                assert all(x + y == 0 for x, y in zip(*costs, strict=True))
            else:
                events[key] = dict(
                    openings=[list(e) for e in expected],
                    initial=str(e.dot(e) / 36),
                    first_bills=list(map(str, bills)),
                )
    lo = setup(links, d, False, False)[1]
    hi = setup(links, d, True, False)[1]
    assert not any(c.T * (hi - lo)) and hi.dot(hi) - lo.dot(lo) == 6
    assert lo == setup(links, d, False, False, (1042, 936))[1]
    assert events["low-1042-936"]["openings"] == events["high"]["openings"]
    patterns = {}
    for pair in ((913, 1042), (913, 924), (916, 948)):
        patterns[str(pair)] = pilot(g, pair, (1046, 1047, 1045))
    assert patterns[str((913, 1042))][2] == ["1/810", "0", "0"]
    assert patterns[str((913, 1042))] == patterns[str((913, 924))]
    assert patterns[str((916, 948))][2] == ["1/324"] * 3
    received = {key: listener(g, events, key) for key in events}
    assert received["high"] == received["low-1042-936"]
    assert [received["high"][i + 1][i] for i in range(3)] == [
        "-2/15",
        "-2/135",
        "1/162",
    ]
    assert all(received["high"][k][i] == "0" for i in range(3) for k in range(i + 1))
    # Any three-count signal terminating on a core contact has its
    # intermediate face in the observed one-ring extension.
    assert all(sum(abs(x) for x in row) == 2 for row in c.tolist() if any(row[:61]))
    for i in (1045, 1046, 1047):
        assert set(b[i][1]) == {sum(z) - i for z in links if i in z}
    saved = json.loads(static.OUT.read_bytes())
    assert saved["geometry"] == sha256(static.leak.halo.PARENT.read_bytes()).hexdigest()
    assert saved["halo"] == sha256(static.leak.halo.HALO.read_bytes()).hexdigest()
    return dict(
        **{
            k: saved[k]
            for k in (
                "release",
                "run",
                "manifest_sha256",
                "index_sha256",
                "blocks",
                "lead",
                "geometry",
                "halo",
            )
        },
        ballots_sha256=sha256(ballots.FILE.read_bytes()).hexdigest(),
        exterior=sorted(reached),
        longest=[list(w) for w in cone if len(w) == 7],
        paths=[list(X), list(Y)],
        events=events,
        listener_minus_low=received,
        detectors=[1046, 1047, 1045],
        pilots=patterns,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    p = ArgumentParser(description=__doc__)
    p.add_argument("--verify", action="store_true")
    p.add_argument("--collider", type=Path)
    args = p.parse_args()
    result = run(args.collider)
    if args.verify:
        assert result == json.loads(OUT.read_bytes())
        print("Verified the two unbooked paths and exterior responses.")
    else:
        print(json.dumps(result, indent=2))
