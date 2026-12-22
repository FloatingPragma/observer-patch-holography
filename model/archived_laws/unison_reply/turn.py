"""One prepared incoming hand. All controls run until consent under both legal orders."""

import json
from pathlib import Path
import sys

import numpy as np
from ..unison_thread.reader import STEP, field, layers, ports, sphere
from . import packet, phase, forecast

HERE = packet.HERE
BOOK = HERE / "turn_receipts.json"
DATA = HERE / "turns.npz"
TURNS = {"pi": np.pi, "plus": np.pi / 2, "minus": -np.pi / 2}
TARGET = ("1990003", 2, 11, 10)


def basis():
    if phase.choose(phase.report())[0] != TARGET:
        raise ValueError("wrong target")
    return next(x[1:] for x in packet.load() if x[0] == TARGET[0])


def prediction(info, tape):
    # Track only the first two writes. The read sign itself is absent.
    _, length, home, origin = TARGET
    mesh = field.layout(info)
    i, j = mesh.pair.T
    w = (
        sphere._codes(info)
        .reshape(mesh.n, -1, 3)[:, :length]
        .transpose(1, 0, 2)
        .astype(int)
    )
    hand = np.tile(field.RESET, (mesh.n, 1))
    tag = np.arange(mesh.n)
    for t in range(length):
        lab = tape["lab"][t]
        left = (lab[i] == j[:, None]).argmax(1)
        right = (lab[j] == i[:, None]).argmax(1)
        word = w[t, i, left]
        a, b = word // 27, word // 9 % 3
        gain = word // 3 % 3 - a
        contrast = (tape["lo"][t] - tape["hi"][t]) / np.sqrt(12)
        turn = field.pulses(ports.H[mesh.port], contrast)
        if not t:
            link = turn.copy()
            electric = np.zeros_like(link)
        hand = hand @ STEP.T
        for ids in layers(mesh, left, right):
            p, q = i[ids], j[ids]
            hand[p] = (turn[ids] @ hand[p, :, None])[..., 0]
            hand[q] = (field.adjoint(turn[ids]) @ hand[q, :, None])[..., 0]
            cross = ids[((a[ids] + b[ids]) % 2 == 1) & (gain[ids] != 0)]
            p, q = i[cross], j[cross]
            hand[p], hand[q] = (
                (field.adjoint(link[cross]) @ hand[q, :, None])[..., 0],
                (link[cross] @ hand[p, :, None])[..., 0],
            )
            tag[p], tag[q] = tag[q], tag[p]
        read = (w[t] // 27 != w[t] // 3 % 3).any(1) & (w[t, :, 2] // 3 % 3 == 1)
        if t == length - 1:
            if tag[home] != origin or not read[home]:
                raise ValueError("no first read")
            u, v = hand[home, [0, 3]]
            v *= -1j if home % 2 else 1
            # The relative input phase commutes with every intervening block unitary.
            probs = {
                k: float(abs(u + np.exp(1j * angle) * v) ** 2 / 2)
                for k, angle in dict(zero=0.0, **TURNS).items()
            }
            return dict(plus=probs, erased=float((abs(u) ** 2 + abs(v) ** 2) / 2))
        if np.any(tag[read] == origin):
            raise ValueError("intermediate reset")
        hand[read] = field.RESET
        _, gradient = field.loops_and_gradient(mesh, link)
        electric += gain[:, None, None] * field.Y - field.H * gradient
        link = link @ field.drift(electric)


def pins():
    return dict(
        source=packet.digest(packet.BOOK),
        plan=packet.digest(HERE / "PHASE_PLAN.md"),
        predicted=packet.digest(HERE / "turn_prediction.json"),
        target=list(TARGET),
        settings=TURNS,
        **packet.pin(),
    )


def generate(repo):
    expected = prediction(*basis()[:2])
    prior = json.loads((HERE / "turn_prediction.json").read_bytes())
    for k, p in expected["plus"].items():
        np.testing.assert_allclose(prior["plus"][k], p, atol=1e-11, rtol=0)
    rows = {}
    arrays = {}
    with packet.collider(repo) as base:
        for key, angle in TURNS.items():
            meta, x = packet.settle(base, int(TARGET[0]), phase=(TARGET[-1], angle))
            rows[key] = meta
            arrays.update({key + "_" + name: v for name, v in x.items()})
    packet.save(BOOK, DATA, dict(**pins(), cases=rows), arrays)


def load():
    meta = json.loads(BOOK.read_bytes())
    cases = meta.pop("cases")
    if meta != dict(**pins(), file=packet.digest(DATA)) or set(cases) != set(TURNS):
        raise ValueError("changed controls")
    yield "zero", basis()
    with np.load(DATA) as f:
        for key in TURNS:
            yield key, packet.unpack(f, key)


def first(a, b):
    common = min(len(a), len(b))
    hits = np.argwhere(a[:common] != b[:common])
    if not len(hits):
        return None
    return [int(hits[0, 0]) + 1, *hits[0, 1:].tolist()]


def readings(info, tape, sign):
    words = sphere._codes(info).reshape(20, -1, 3).transpose(1, 0, 2)
    return dict(sign=sign, words=words, loads=words[:, :, -1] // 3 % 3, **tape)


def report():
    _, t, h, _ = TARGET
    starts = list(load())
    info, tape, hand = starts[0][1]
    baseline = readings(info, tape, hand)
    result = {}
    for key, (i, f, s) in starts:
        current = readings(i, f, s)
        for a in ("initial_loads", "ballots", "faces", "partners", "neighbors"):
            if i[a] != info[a]:
                raise ValueError("changed preparation")
        for name, seq in current.items():
            if name != "sign":
                np.testing.assert_array_equal(seq[:t], baseline[name][:t])
        np.testing.assert_array_equal(s[: t - 1], hand[: t - 1])
        np.testing.assert_array_equal(np.delete(s[t - 1], h), np.delete(hand[t - 1], h))
        np.testing.assert_array_equal(abs(s[:t]), abs(hand[:t]))
        # Prior signs of other sites are reported. Insert only this arm's outcome.
        q = baseline["loads"][t - 1]
        curves = forecast.coefficients(
            forecast.edges(info), q, s[t - 1], tape["close"][t - 1]
        )
        _, lab, mu = forecast.predict(curves, q, "reply")
        np.testing.assert_array_equal(lab, f["lab"][t])
        result[key] = dict(
            sign=int(s[t - 1, h]),
            writes=len(s),
            next=lab[h].tolist(),
            mean16=float(mu[16]),
            actual16=int(current["loads"][t, 16]),
            first={name: first(seq, baseline[name]) for name, seq in current.items()},
        )
    return result


if __name__ == "__main__":
    if len(sys.argv) > 1:
        generate(Path(sys.argv[1]))
    else:
        print(json.dumps(report(), indent=1))
