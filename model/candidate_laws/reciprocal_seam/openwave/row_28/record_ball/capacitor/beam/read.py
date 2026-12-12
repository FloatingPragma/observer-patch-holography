"""Two charge-restoring launches and a tagged reply on the 38077 preparation."""

import argparse
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
from struct import Struct

import networkx as nx

from ..cuts import native, read as cuts
from . import angles

HERE = Path(__file__).resolve().parent
DIGEST = "6bc21dff829fb1b203fded8f7ca36f6e32e14fea9a599acbe712b492cf80d29b"
SEND, RECEIVE = 1360103643, 1360103510
TX, RX = (34, 36, 134), (1, 2, 35)
LAUNCHES = ((0, 0), (1, 0), (0, 1), (1, 1), (1, -1), (1, 2), (-1, 0), (0, -1))


def sample(full=False):
    rows = native.sample(full)
    raw = json.loads((HERE / "extra.json").read_bytes())
    assert (
        sha256(b"".join(bytes.fromhex(v) for v in raw.values())).hexdigest() == DIGEST
    )
    for key, line in raw.items():
        i, data = int(key), bytes.fromhex(line)
        assert i not in rows
        rows[i] = {}
        pos = 0
        for name, fmt in native.FORMATS.items():
            s = Struct(fmt)
            rows[i][name] = s.unpack_from(data, pos)
            if full:
                path = cuts.source.ARCHIVE / cuts.source.RUN / "material" / name
                with path.open("rb", buffering=0) as f:
                    f.seek(i * s.size)
                    assert f.read(s.size) == data[pos : pos + s.size]
            pos += s.size
        assert len(data) == pos
        assert rows[i]["core-mask.u8"] == (1,) and rows[i]["rows.u8"][47] == 1
    return rows


def incidence(p, face):
    return {
        i: 1 if x == face else -1
        for i, (x, y) in enumerate(zip(p["left"], p["right"], strict=True))
        if face in (x, y)
    }


def endpoints(p, i):
    t = p["taps"][i]
    return t[0], t[3]


def census(patches):
    """Test cycle-space dimension and a localized eigenvector on each twin pair."""
    classes, exits = Counter(), Counter()
    for p in patches:
        assert p["complete"]
        c, d = [incidence(p, j) for j in (0, 1)]
        a, b = p["corners"][:2]
        assert any(i not in d for i in c) and any(i not in c for i in d)
        g = nx.Graph()
        for col in (c, d):
            div = Counter()
            for i, sign in col.items():
                x, y = endpoints(p, i)
                g.add_edge(x, y)
                div[x] += sign
                div[y] -= sign
            assert all(z == 0 for z in div.values())
        assert g.number_of_edges() == len(c.keys() | d.keys())
        assert g.number_of_edges() - len(g) + nx.number_connected_components(g) == 2
        inner = set(c) | set(d)
        turns = Counter()
        outside = set()
        for i in inner:
            x, y = p["left"][i], p["right"][i]
            assert min(x, y) >= 0
            z = b * c.get(i, 0) - a * d.get(i, 0)
            turns[x] += z
            turns[y] -= z
            outside.update({x, y} - {0, 1})
        assert outside and all(turns[j] == 0 for j in outside)
        assert turns[0] == -turns[1] > 0
        classes[(a, b)] += 1
        exits[len(outside)] += 1
    return dict(
        pairs=len(patches),
        rims={str(k): n for k, n in sorted(classes.items())},
        exterior_faces={str(k): n for k, n in sorted(exits.items())},
        independent_cycles=2,
        exterior_rank_at_most=1,
    )


def turn(p, face, start):
    """Transpose by the direct edge and then via the complementary path."""
    col = incidence(p, face)
    assert len(col) == p["corners"][face] == 6 and start in col
    graph = nx.Graph(endpoints(p, j) for j in col if j != start)
    a, b = endpoints(p, start)
    path = nx.shortest_path(graph, a, b)
    assert len(path) == 6 and set(graph) == set(path)
    steps = list(zip(path, path[1:]))
    return [(a, b)] + steps + steps[-2::-1]


def prepare(catalogue, full=False):
    data = sample(full)
    cut = cuts.case(data, catalogue, cuts.CASES[1])
    assert cut == json.loads((native.HERE / "record.json").read_bytes())["cases"][1]
    p = catalogue[1][cut["row"]]
    assert [p["ids"][j] for j in (0, 1, 2, 3, 18, 19)] == [
        38077,
        38078,
        38070,
        38076,
        38129,
        38130,
    ]
    rows, addrs, _ = native.links(data, {SEND, RECEIVE})
    assert {x for x, y in addrs if y == SEND} == {1360103640, 1360103641, 1360103642}
    assert {x for x, y in addrs if y == RECEIVE} == {1360103511, 1360103516, 1360103641}
    for i in set(TX + RX) | set().union(*(incidence(p, j) for j in (0, 18, 19))):
        assert p["taps"][i][:6] == addrs[endpoints(p, i)]
    labels = {key: native.label(key, row) for key, row in rows.items()}
    e = list(map(F, p["e"]))
    index = {frozenset(endpoints(p, i)): i for i in range(len(e))}
    assert len(index) == len(e)
    setup = list(cuts.CASES[1][3]) + [(t[0], t[3]) for t in cut["cut"]]
    for x, y in setup:
        term = cuts.swap_term(labels[x], labels[y])
        labels[x], labels[y] = term.left, term.right
        j = index[frozenset((x, y))]
        e[j] += term.flux * (1 if endpoints(p, j) == (x, y) else -1)
    words = [turn(p, j, i) for j, i in [(18, 134), (19, 134), (0, 2)]]
    assert not set(cut["inside"]).intersection(
        x for w in words[:2] for edge in w for x in edge
    )
    assert set(cut["inside"]) == {x for edge in words[2] for x in edge}
    return p, labels, e, words


def write(p, labels, word):
    lookup = {frozenset(endpoints(p, i)): i for i in range(len(p["taps"]))}
    stocks, tags = labels.copy(), {key: key for key in labels}
    e = [0] * len(lookup)
    for x, y in word:
        i = lookup[frozenset((x, y))]
        sign = 1 if endpoints(p, i) == (x, y) else -1
        term = cuts.swap_term(stocks[x], stocks[y], sign * e[i])
        stocks[x], stocks[y] = term.left, term.right
        tags[x], tags[y] = tags[y], tags[x]
        e[i] = sign * term.flux
    assert all(key == value for key, value in tags.items()) and labels == stocks
    return e


def at(p, e, channels, owner):
    multipliers = []
    for i in channels:
        a, b = endpoints(p, i)
        assert owner in (a, b)
        multipliers.append(1 if owner == a else -1)
    return tuple(sign * e[i] for i, sign in zip(channels, multipliers, strict=True))


def first(p, e, wanted):
    """Only use fully observed faces that meet a requested tap."""
    flux = {}
    for j in {p[side][i] for side in ("left", "right") for i in wanted}:
        assert j >= 0
        assert j in (0, 2, 3, 18, 19)
        col = incidence(p, j)
        # A bridge crossing the same face twice contributes zero.
        flux[j] = -F(2, 3 * p["corners"][j]) * sum(z * e[i] for i, z in col.items())
    return {i: e[i] + flux[p["left"][i]] - flux[p["right"][i]] for i in wanted}


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def gram(basis):
    a, b = basis
    return (dot(a, a), dot(a, b), dot(b, b))


def word(steps, n):
    return steps * n if n >= 0 else steps[::-1] * (-n)


def experiment(full=False):
    cat = cuts.source.source_data()
    p, labels, base, (a, b, tag) = prepare(cat, full)
    blank = at(p, first(p, base, RX), RX, RECEIVE)
    echo = write(p, labels, tag)
    assert not any(at(p, echo, TX, SEND))
    back = at(p, first(p, echo, TX), TX, SEND)
    assert back == (F(1, 39), F(-1, 39), 0)
    tx, rx, trials = [], [], []
    points = []
    for u, v in LAUNCHES:
        w = word(a, u) + word(b, v)
        pulse = write(p, labels, w)
        assert not any(at(p, pulse, RX, RECEIVE))
        s = at(p, pulse, TX, SEND)
        absolute = at(
            p,
            first(p, [x + y for x, y in zip(base, pulse, strict=True)], RX),
            RX,
            RECEIVE,
        )
        r = tuple(x - y for x, y in zip(absolute, blank, strict=True))
        assert r == at(p, first(p, pulse, RX), RX, RECEIVE)
        assert sum(s) == sum(r) == 0
        if (u, v) in [(1, 0), (0, 1)]:
            tx.append(s)
            rx.append(r)
        if len(rx) == 2:
            for observed, (x, y) in [(r, rx), (s, tx)]:
                assert observed == tuple(
                    u * i + v * j for i, j in zip(x, y, strict=True)
                )
        first_only = abs(r[0]) > F(1, 24)
        assert first_only == bool(v)
        trigger = max(map(abs, r[:2])) > F(1, 39)
        assert trigger == bool(u or v)
        post = at(p, first(p, pulse, TX), TX, SEND)
        loss = angles.center([x * x - y * y for x, y in zip(s, post, strict=True)])
        if (u, v) in LAUNCHES[1:6]:
            points.append((s, angles.power(s), loss, r, angles.power(r)))
        assert dot(base, pulse) == 0
        trials.append(
            dict(
                turns=[u, v],
                exchanges=len(w),
                quadratic_work=str(F(dot(pulse, pulse), 36)),
                launch_out=list(s),
                receiver_before=[0, 0, 0],
                receiver_after=list(map(str, r)),
                launch_after=list(map(str, post)),
                first_only_reply=first_only,
                reply=trigger,
                prompt_first=2 if trigger else None,
                delayed_first=3 if trigger else None,
                live_minus_blocked_at_two=[str(int(trigger) * z) for z in back],
            )
        )
    x, y = gram(tx), gram(rx)
    assert x == (18, 9, 18) and y[0] * y[2] > y[1] ** 2
    assert y[0] != y[2]
    indices = sorted(
        set(TX + RX) | set().union(*(incidence(p, j) for j in (0, 18, 19)))
    )
    return dict(
        release=cuts.source.RELEASE,
        run=cuts.source.RUN,
        manifest_sha256=cuts.source.PIN,
        shot=0,
        extra_sha256=DIGEST,
        cut_sha256=sha256((native.HERE / "record.json").read_bytes()).hexdigest(),
        original_pairs=census(cat[1]),
        source=SEND,
        receiver=RECEIVE,
        addresses={str(i): p["taps"][i][:6] for i in indices},
        words=[[list(e) for e in w] for w in (a, b, tag)],
        sender_taps=list(TX),
        receiver_taps=list(RX),
        receiver_blank=list(map(str, blank)),
        trials=trials,
        gram_sender=list(x),
        gram_receiver=list(map(str, y)),
        squared_gain_ratio=str(y[2] / y[0]),
        five_lines=angles.check(points),
        physical_bearings=False,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable receipt assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--full", action="store_true")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    output = experiment(args.full)
    if args.verify:
        assert output == json.loads((HERE / "record.json").read_bytes())
        print("Paired turns, reply and twin-support census agree")
    else:
        print(json.dumps(output, indent=2))
