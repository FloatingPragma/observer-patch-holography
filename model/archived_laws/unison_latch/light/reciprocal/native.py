"""Ordinary first-write sign forecasts from delivered L1 contacts and offers."""

import json
from math import pi, sqrt
from pathlib import Path

import numpy as np

from ....chime import ports
from ....unison_knot.predict import native as analyser
from ....unison_loom import reader
from ....unison_reply import front, packet
from ..refinement import read
from ..windows import held
from . import fresh

OUT = Path(__file__).with_suffix(".json")
TIMES = {"full": 1.0, "zero": 0.0, "fifth": 0.2}


def free(periods):
    """Unit columns in the triplet and doublet sectors of the opening hand."""
    axis = ports.N[1]
    e = np.array([1.0, 0.0, 0.0])
    parallel = axis[0] * axis
    phase = -1j * pi * periods / 6
    columns = np.zeros((5, 2), complex)
    columns[:3, 0] = parallel + (e - parallel) * np.exp(phase)
    columns[3, 1] = np.exp(phase * (3 + sqrt(5)) / 2)
    return columns


def paths(layout, visits, words, lo, hi):
    """Compose first-write rotations. Carry matched labels across every swap."""
    mesh = reader.layout(layout)
    if mesh.n != 80 or words.shape != visits.shape or words.shape != (80, 3):
        raise ValueError("expected one L1 write")
    if not np.array_equal(visits, layout["partners"]):
        raise ValueError("wrong opening appointments")
    x, z = (lo + hi) / 2, (lo - hi) / 2
    if np.any(z == 0):
        raise ValueError("tied opening")
    incoming = z * np.sqrt((1 + 1 / (x * x + z * z)) / 3)
    edge = {tuple(pair): e for e, pair in enumerate(mesh.pair)}
    tag = list(range(mesh.n))
    partner = {}
    rotations = np.tile(np.eye(5, dtype=complex), (mesh.n, 1, 1))
    for a, b in front._contacts(visits):
        k = edge[a, b]
        code = int(words[a, list(visits[a]).index(b)])
        reverse = int(words[b, list(visits[b]).index(a)])
        left, right, u, v = (code // d % 3 for d in (27, 9, 3, 1))
        total = left + right
        if (
            reverse != 27 * right + 9 * left + 3 * v + u
            or u + v != total
            or u != total // 2 + (total % 2) * int(z[k] > 0)
        ):
            raise ValueError("contact disagrees with reciprocal record or offers")
        if abs(left - right) == 2:
            if tag[a] in partner or tag[b] in partner:
                raise ValueError("strict contacts did not form a matching")
            partner[tag[a]], partner[tag[b]] = tag[b], tag[a]
        # At opening the link and comparison turn use the same port axis.
        # A nonzero transfer debits the comparison before the link acts.
        angle = incoming[k] + (z[k] / sqrt(3) if u != left else 0)
        turn = ports.pulse(int(mesh.port[k]), angle)
        rotations[a] = turn @ rotations[a]
        rotations[b] = turn.conj().T @ rotations[b]
        if u != left:
            tag[a], tag[b] = tag[b], tag[a]
            rotations[[a, b]] = rotations[[b, a]]
    after = words // 3 % 3
    ask = (after != words // 27).any(axis=1) & (after[:, -1] == 1)
    if any(not ask[tag.index(label)] for label in partner):
        raise ValueError("unread partner")
    groups = []
    for a in range(mesh.n):
        if not ask[a]:
            continue
        if tag[a] not in partner:
            groups.append((a,))
        else:
            b = tag.index(partner[tag[a]])
            if a < b:
                groups.append((a, b))
    return rotations, groups


def projectors(home):
    ray = analyser(home)
    plus = np.outer(ray, ray.conj())
    return plus, np.eye(5) - plus


def probabilities(columns, sites):
    """Order +, − or ++, +−, −+, −−, with the lower address first."""
    a = sites[0]
    if len(sites) == 1:
        wave = columns[a].sum(axis=1) / sqrt(2)
        p = [np.linalg.norm(effect @ wave) ** 2 for effect in projectors(a)]
    else:
        b = sites[1]
        wave = columns[a] @ np.array([[1, 1], [1, -1]]) @ columns[b].T / 2
        p = [
            np.linalg.norm(left @ wave @ right.T) ** 2
            for left in projectors(a)
            for right in projectors(b)
        ]
    if min(p) <= 0 or abs(sum(p) - 1) > 1e-11:
        raise ValueError("check possible zero outcome or normalization before scoring")
    return list(map(float, p))


def forecast(layout, visits, words, lo, hi):
    """No signs, detector settings, closes, loop readings or future writes."""
    rotations, groups = paths(layout, visits, words, lo, hi)
    columns = {name: rotations @ free(t) for name, t in TIMES.items()}
    return [
        dict(
            sites=list(group),
            probabilities={
                name: probabilities(c, group) for name, c in columns.items()
            },
        )
        for group in groups
    ]


def evaluate(groups):
    log_score = {k: 0.0 for k in TIMES}
    expected = {k: 0.0 for k in TIMES if k != "full"}
    for g in groups:
        index = int("".join("0" if s == 1 else "1" for s in g["signs"]), 2)
        p = np.asarray(g["probabilities"]["full"])
        for key, values in g["probabilities"].items():
            log_score[key] += float(np.log(values[index]))
            if key != "full":
                expected[key] += float(p @ np.log(p / values))
    return dict(
        signs=sum(len(g["sites"]) for g in groups),
        pairs=sum(len(g["sites"]) == 2 for g in groups),
        singles=sum(len(g["sites"]) == 1 for g in groups),
        log_score=log_score,
        gain={k: log_score["full"] - log_score[k] for k in expected},
        expected_gain=expected,
    )


def opening(info, tape, hand):
    if not info["passes"]:
        return []
    layout = {k: info[k] for k in ("faces", "partners", "level")}
    groups = forecast(
        layout, tape["lab"][0], read.words(info)[0], tape["lo"][0], tape["hi"][0]
    )
    # Only now reveal the actual settings, read mask and signs.
    addresses = sorted(a for group in groups for a in group["sites"])
    np.testing.assert_array_equal(addresses, np.flatnonzero(hand[0]))
    for g in groups:
        for a in g["sites"]:
            np.testing.assert_array_equal(tape["view"][0, a], analyser(a))
        g["signs"] = hand[0, g["sites"]].tolist()
    return groups


def panel(trials):
    rows = []
    for key, (info, tape, hand) in trials:
        seed, w, e, sign = key
        if (w, e, sign) != (0, -1, 0):
            raise ValueError("expected ordinary opening")
        g = opening(info, tape, hand)
        rows.append(dict(seed=seed, **evaluate(g), groups=g))
    groups = [g for row in rows for g in row["groups"]]
    return dict(
        rows=rows,
        total=evaluate(groups),
        pairs_only=evaluate([g for g in groups if len(g["sites"]) == 2]),
        singles_only=evaluate([g for g in groups if len(g["sites"]) == 1]),
    )


def report():
    return dict(
        receipts={
            name: packet.digest(module.paths(name)[0])
            for name, module in (("held", held), ("fresh", fresh))
        },
        periods=TIMES,
        order={"single": ["+", "-"], "pair": ["++", "+-", "-+", "--"]},
        earlier=panel(held.load()),
        fresh=panel(fresh.load()),
    )


if __name__ == "__main__":
    data = report()
    OUT.write_text(
        json.dumps(data, separators=(",", ":"), allow_nan=False).replace(
            '{"sites":', '\n{"sites":'
        )
        + "\n"
    )
    for key in ("earlier", "fresh"):
        print(key, data[key]["total"])
