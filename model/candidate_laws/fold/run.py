"""Replay the finite experiments from both native screens. Compare settled words."""

from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from pathlib import Path
import gzip
import json

from . import architecture, instrument, law, play, relay

X, Y, Z = law.axes
SIGNS = (-1, 1)
U = (Q(1, 3), Q(2, 3), Q(2, 3))
V = (Q(2, 3), Q(1, 3), Q(-2, 3))
HERE = Path(__file__).parent / "records"


def openings():
    panels = {"aligned": [(X, Z)]}
    for k in SIGNS:
        for axis, alt in (("X", X), ("X2", Z)):
            panels[f"{axis}/{k}"] = [
                (law.scale(k, X), law.scale(j, alt)) for j in SIGNS
            ]
        for axis, alt in (("Z", Z), ("Z2", X)):
            panels[f"{axis}/{k}"] = [
                (law.scale(j, alt), law.scale(k, Z)) for j in SIGNS
            ]
        panels[f"Y/{k}"] = [(law.scale(j, X), law.scale(-k * j, Z)) for j in SIGNS]
    panels["tilted"] = [
        (law.scale(j, U), law.scale(k, V)) for j, k in product(SIGNS, repeat=2)
    ]
    pairs = list(dict.fromkeys(p for group in panels.values() for p in group))
    return pairs, {
        name: [pairs.index(p) for p in group] for name, group in panels.items()
    }


def triad(axes):
    # Only signs from the first two delivered pages select later axes.
    script = [((), ((Z, Z, None),)), ((), ((None, Z, Z),))]
    for i, indices in enumerate(((0,), (), (1,))):
        choices = []
        for s in SIGNS if indices else (1,):
            q = law.replace((None,) * 3, i, relay.orient(axes[i], s))
            choices.append(q)
        script.append((indices, tuple(choices)))
    return tuple(script)


def send(g, seed, tips, questions, reverse, setting):
    delivered = play.play(g, seed, tips, questions, reverse, setting)
    return [(law.key, q, history) for q, history in delivered]


def crossed(g, seed, pair, axes, reverse, setting, flip=False):
    desk = relay.Desk(g, seed, reverse, setting)
    a, b = g.desk[relay.AB]
    j, c = g.desk[relay.BC]
    assert b == j
    homes = [
        relay.Home(i, v) for i, v in zip((a, b, c), (pair[0], X, pair[1]), strict=True)
    ]
    relay.run(desk, *homes, axes, flip)
    if setting == instrument.P:
        assert len(desk.pages) == 5 and all(h.tip is None for h in homes)
    return desk.pages


def cases():
    pairs, _ = openings()
    for index, pair in enumerate(pairs):
        for j in range(4):
            yield "joint", index, 231391000 + 4 * index + j, (pair, None), False
    for index, axis in enumerate(law.axes):
        for j in range(4):
            yield (
                "ordinary",
                index,
                231392000 + 4 * index + j,
                ((X, Z), (axis, axis)),
                False,
            )
            if axis == Y:
                yield (
                    "phase control",
                    index,
                    231392000 + 4 * index + j,
                    ((X, Z), (Y, Y)),
                    True,
                )
    tilt = [(Q(3, 5), Q(4 * s, 5), 0) for s in SIGNS]
    for i, axes in enumerate(
        (
            (X, X, X),
            (Y, Y, X),
            (Y, X, Y),
            (X, Y, Y),
            (Z, Z, Z),
            *(3 * (d,) for d in tilt),
        )
    ):
        for j in range(8):
            yield "triad", i, 231393000 + 8 * i + j, ((X, X, X), triad(axes)), False


def pack(pages):
    # Store both measured columns of both authors at every home and all arrival indices.
    result = []
    for key, q, history in pages:
        packet = []
        for h in range(len(history)):
            (entry,) = history[h]
            wave, page = entry
            assert set(page) == {key}
            packet.append((wave, page[key]))
        result.append((key, q, packet))
    return result


def decode(g, record, cal):
    signs = []
    for key, _, packet in record:
        key = tuple(key)
        assert len(packet) == len(g.mesh[3])
        values = []
        for h, (wave, pair) in enumerate(packet):
            word, other = pair
            assert word == other and (wave == 0) == (h in g.desk[key])
            assert (wave <= 2) == (key[0] in g.mesh[3][h])
            axis, s = cal[tuple(map(tuple, word))]
            assert axis == 0
            values.append(s)
        assert len(set(values)) == 1
        signs.append(values[0])
    assert len(signs) == 5
    return "".join("+" if s > 0 else "-" for s in signs)


def capture(g, reverse):
    releases = []
    for kind, index, seed, args, flip in cases():
        if kind == "triad":
            pages = send(g, seed, *args, reverse, instrument.P)
        else:
            pages = crossed(g, seed, *args, reverse, instrument.P, flip)
        releases.append((kind, index, seed, pack(pages)))
    assert not send(g, 17, (X, X, X), triad((Y, Y, X)), reverse, instrument.phi)
    assert not crossed(g, 17, (X, Z), None, reverse, instrument.phi)
    return releases


def encode(rows):
    return json.dumps(rows, separators=(",", ":"), default=str).encode()


def summary(screens, archives):
    cal = instrument.calibration()
    digests = {}
    owners = {}
    decoded = []
    for n, g in screens.items():
        content = archives[n]
        digests[n] = sha256(content).hexdigest()
        owners[n] = [g.desk[k] for k in (relay.AB, relay.BC)]
        decoded.append(
            [
                (kind, i, seed, decode(g, record, cal))
                for kind, i, seed, record in json.loads(content)
            ]
        )
    assert decoded[0] == decoded[1]
    pairs, panels = openings()
    return dict(
        owners=owners,
        sha256=digests,
        openings=pairs,
        panels=panels,
        screens=[g.counts for g in screens.values()],
        refinement=architecture.refinement(screens[20], screens[80]),
        trials_per_screen=len(decoded[0]),
        signs=decoded[0],
    )


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions for the replay")
    screens = architecture.bind()
    archives = {}
    HERE.mkdir(exist_ok=True)
    for n, g in screens.items():
        data = encode(capture(g, n == 80))
        file = HERE / f"homes{n}.json.gz"
        if file.exists():
            assert gzip.decompress(file.read_bytes()) == data, (
                f"Changed deliveries on {n} homes"
            )
        else:
            with file.open("xb") as out:
                out.write(gzip.compress(data, mtime=0))
        archives[n] = data
    report = summary(screens, archives)
    raw = json.dumps(report, indent=2, default=str) + "\n"
    dest = HERE / "results.json"
    if dest.exists():
        assert dest.read_text() == raw
    else:
        with dest.open("x") as f:
            f.write(raw)
    print(f"{report['trials_per_screen']} paired releases on 20 and 80 homes")


if __name__ == "__main__":
    main()
