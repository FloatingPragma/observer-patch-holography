"""Three locally calibrated receivers, held closed turn and equal-cost control."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path
from struct import Struct

from .. import read as beam
from ...echo.read import step

HERE = Path(__file__).resolve().parent
EXTRA = "31c47686c8832bf67b812810671635461be011954c6ccfb272042bac3d7ab74f"
S, A, B, C = beam.SEND, beam.RECEIVE, 1360103513, 1360103620
STATIONS = {S: (34, 134), A: (1, 2), B: (9, 21), C: (22, 33)}
RETURNS = {A: 2, B: 21, C: 22}
CASES = {
    "blank": (0, 0, 0),
    "a": (1, 0, 0),
    "b": (0, 1, 0),
    "t": (0, 0, 1),
    "quiet": (2, 4, 3),
    "early": (2, 4, -4),
}


def prepare(full=False):
    cat = beam.cuts.source.source_data()
    p, labels, base, (a, b, _) = beam.prepare(cat, full)
    data = beam.sample()
    raw = json.loads((HERE / "extra.json").read_bytes())
    assert (
        sha256(b"".join(bytes.fromhex(line) for line in raw.values())).hexdigest()
        == EXTRA
    )
    for key, line in raw.items():
        i, block, k = int(key), bytes.fromhex(line), 0
        row = {}
        for name, fmt in beam.native.FORMATS.items():
            parser = Struct(fmt)
            row[name] = parser.unpack_from(block, k)
            if full:
                folder = beam.cuts.source.ARCHIVE / beam.cuts.source.RUN / "material"
                with (folder / name).open("rb", buffering=0) as f:
                    f.seek(i * parser.size)
                    assert f.read(parser.size) == block[k : k + parser.size]
            k += parser.size
        assert i not in data and k == len(block)
        assert row["rows.u8"][47] == 1 and row["core-mask.u8"] == (1,)
        data[i] = row
        x = row["keys.u64"][0]
        assert x not in labels
        labels[x] = beam.native.label(x, row)
    _, addresses, _ = beam.native.links(data, set(STATIONS))
    for j in set(beam.incidence(p, 17)) | {
        i for pair in STATIONS.values() for i in pair
    }:
        assert addresses[beam.endpoints(p, j)] == p["taps"][j][:6]
    assert [p["ids"][j] for j in (0, 1, 2, 3, 12, 16, 17)] == [
        38077,
        38078,
        38070,
        38076,
        38081,
        38121,
        38125,
    ]
    t = beam.turn(p, 17, 50)
    assert not set(STATIONS).intersection(k for pair in t for k in pair)
    assert not {A, B, C}.intersection(k for pair in a + b for k in pair)
    # Both readings at A,B depend on faces 0–3 through one or two free steps.
    # All their neighboring faces and every edge incident on those faces are present.
    assert p["complete"]
    for i in STATIONS[A] + STATIONS[B]:
        assert {p["left"][i], p["right"][i]} <= set(range(4))
    for u, v in zip(p["left"], p["right"], strict=True):
        if u in range(4) or v in range(4):
            assert min(u, v) >= 0
    for i in STATIONS[C] + beam.TX:
        assert p["right"][i] >= 0
    return p, labels, base, (a, b, t)


def single(p, labels, x, i):
    left, right = beam.endpoints(p, i)
    assert x in (left, right)
    y = right if left == x else left
    q = beam.cuts.swap_term(labels[x], labels[y]).flux
    assert q != 0
    e = [0] * len(p["taps"])
    e[i] = q if left == x else -q
    return q, e


def burst(p, labels, words, turns):
    bookings = sum((beam.word(w, n) for w, n in zip(words, turns, strict=True)), [])
    if turns == CASES["quiet"]:
        bookings.extend([words[0][0]] * 10)
    return bookings, beam.write(p, labels, bookings)


def changes(p, signal, background):
    fields = [
        [s + b for s, b in zip(signal, background, strict=True)],
        list(background),
    ]
    fluxes = [[Q(0)] * len(p["ids"]) for _ in fields]
    readings = []
    for n in range(3):
        diff = [u - v for u, v in zip(*fields, strict=True)]
        sample = {}
        for station, pair in STATIONS.items():
            if (n == 2 and station == C) or (station == S and n > 0):
                continue
            sample[station] = beam.at(p, diff, pair, station)
        readings.append(sample)
        if n < 2:
            fields, fluxes = zip(
                *(step(p, e, f) for e, f in zip(fields, fluxes, strict=True)),
                strict=True,
            )
    return readings


def det(u, v):
    return u[0] * v[1] - u[1] * v[0]


def pencil(data):
    a, b = data["a"], data["b"]
    u, v = a[1][A], b[1][A]
    x, y = a[2][A], b[2][A]
    trace = Q(det(x, v) + det(u, y), det(u, v))
    product = Q(det(x, y), det(u, v))
    assert trace > 0 and product > 0 and trace**2 > 4 * product
    return dict(
        trace=str(trace),
        determinant=str(product),
        discriminant=str(trace**2 - 4 * product),
    )


def strings(vec):
    return list(map(str, vec))


def calibrate(p, labels):
    pilots = {}
    for x, pair in STATIONS.items():
        v = []
        for i in pair:
            q, e = single(p, labels, x, i)
            v.append(beam.at(p, e, pair, x))
            assert v[-1][pair.index(i)] == q
        assert det(*v) != 0
        pilots[str(x)] = {
            "taps": list(pair),
            "outward_standards": list(map(strings, v)),
        }
    return pilots


def experiment(full=False):
    p, labels, base, words = prepare(full)
    returns = {}
    for x, j in RETURNS.items():
        q, e = single(p, labels, x, j)
        assert not any(beam.at(p, e, beam.TX, S))
        after, _ = step(p, e, [Q(0)] * len(p["ids"]))
        tag = beam.at(p, after, beam.TX, S)
        assert tag == (Q(4 if x == B else 1, 117), -Q(4 if x == B else 1, 117), 0)
        returns[str(x)] = dict(tap=j, write=q, live_minus_blocked=strings(tag))
    data, results = {}, {}
    for name, turns in CASES.items():
        bookings, signal = burst(p, labels, words, turns)
        assert beam.dot(base, signal) == 0
        data[name] = d = changes(p, signal, base)
        replies = {}
        for x in (A, B, C):
            assert d[0][x] == (0, 0)
            observed = [k[x] for k in d[1:] if x in k]
            hit = next(
                (i for i, v in enumerate(observed, 1) if max(map(abs, v)) > Q(1, 78)),
                None,
            )
            assert all(not any(v) or max(map(abs, v)) >= Q(1, 39) for v in observed)
            replies[str(x)] = dict(
                samples=list(map(strings, observed)),
                first_reply=hit + 1 if hit else None,
                delayed_reply=hit + 2 if hit else None,
            )
        results[name] = dict(
            turns=list(turns),
            bookings=len(bookings),
            work=str(Q(beam.dot(signal, signal), 36)),
            transmitter=strings(beam.at(p, signal, beam.TX, S)),
            receivers=replies,
        )
    # The third turn is not a free change of coordinates of the two pilots.
    area = {}
    for name in ("b", "quiet", "early"):
        numerator = [det(data["a"][1][x], data[name][1][x]) for x in (A, B, C)]
        denominator = det(data["a"][0][S], data[name][0][S])
        area[name] = [str(abs(Q(v, denominator))) for v in numerator]
    assert area["b"] == ["1/2106", "1/2106", "1/1053"]
    assert area["quiet"] == ["0", "0", "1/1053"]
    assert area["early"] == ["7/6318", "7/6318", "1/1053"]
    assert data["quiet"][2][A] == (Q(7, 54), 0)
    assert data["early"][1][A] == (-Q(7, 9), 0)
    assert data["quiet"][1][C] == data["early"][1][C] == (0, Q(2, 3))
    for name in CASES:
        for k in (1, 2):
            x, y = data[name][k][A]
            assert data[name][k][B] == (-x, x + y)
    for name in ("quiet", "early"):
        assert results[name]["bookings"] == 100 and results[name]["work"] == "66"
        assert results[name]["transmitter"] == ["-6", "-12", "18"]
    used = sorted(
        set(beam.incidence(p, 17)) | {i for v in STATIONS.values() for i in v}
    )
    return dict(
        release=beam.cuts.source.RELEASE,
        run=beam.cuts.source.RUN,
        manifest_sha256=beam.cuts.source.PIN,
        shot=0,
        extra_sha256=EXTRA,
        preparation_sha256=sha256((beam.HERE / "record.json").read_bytes()).hexdigest(),
        stations=[S, A, B, C],
        addresses={str(i): p["taps"][i][:6] for i in used},
        third_route=[list(e) for e in words[2]],
        controls=calibrate(p, labels),
        tags=returns,
        trials=results,
        absolute_determinant_ratios=area,
        two_sample_test=pencil(data),
        physical_range=False,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable receipt checks")
    parser = argparse.ArgumentParser()
    parser.add_argument("--full", action="store_true")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    outcome = experiment(args.full)
    if args.verify:
        assert outcome == json.loads((HERE / "record.json").read_bytes())
        print("Response areas and held comparisons reproduced")
    else:
        print(json.dumps(outcome, indent=2))
