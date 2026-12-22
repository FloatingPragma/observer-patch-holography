"""Joint, sequential sign forecasts. No simulated draw enters the reader."""

from math import log, pi, sqrt
import json
import numpy as np
from ...chime import ports
from ...unison_loom import reader
from ...unison_reply import packet, front
from . import ordinary_runs as fresh, runs

RATES = {
    "nominal": 1.0,
    "stopped_moving": 0.0,
    "half": 0.5,
    "slower": 0.9,
    "small": 0.99,
    "faster": 1.5,
    "no_link": 1.0,
    "no_turn": 0.0,
}


def step(t):
    a = -1j * pi * t / 6
    P = np.outer(ports.N[1], ports.N[1])
    v = np.zeros((5, 5), complex)
    v[:3, :3] = P + np.exp(a) * (np.eye(3) - P)
    v[3:, 3:] = np.exp(a * (3 + sqrt(5)) / 2) * np.eye(2)
    return v


def predict(mesh, words, tape):
    """Backtrack from current first reads. No selection by later movement."""
    if set(tape) != {"lo", "hi", "lab"} or any(
        len(tape[k]) != len(words) for k in tape
    ):
        raise ValueError("prefix")
    masks = runs.readmask(words)
    f = front._gains(mesh, words, tape["lab"])
    angle = (tape["lo"] - tape["hi"]) / sqrt(12)
    pulse = [reader.pulses(ports.H[mesh.port], z) for z in angle]
    link = [pulse[0]]
    if len(words) > 1:
        grad = reader.loops_and_gradient(mesh, link[0])[1]
        link.append(
            link[0] @ reader.drift(f[0, :, None, None] * reader.Y - reader.H * grad)
        )
    keys = {tuple(row): e for e, row in enumerate(mesh.pair)}
    result = {}
    for end in np.flatnonzero(masks[-1]):
        home = int(end)
        legs = []
        for k in reversed(range(len(words))):
            lab = tape["lab"][k]
            if k < len(words) - 1 and masks[k, home]:
                break
            j = 2
            arrival = home
            full, local = np.eye(5), np.eye(5)
            while j >= 0:
                peer = int(lab[home, j])
                e = keys[tuple(sorted((home, peer)))]
                if f[k, e]:
                    full = full @ (
                        link[k][e] if home > peer else reader.adjoint(link[k][e])
                    )
                    j = list(lab[peer]).index(home)
                    home, peer = peer, home
                U = pulse[k][e] if home < peer else reader.adjoint(pulse[k][e])
                full = full @ U
                local = local @ U
                j -= 1
            legs.append((home, arrival, full, local))
        if len(legs) != len(words):
            continue
        legs.reverse()
        probabilities = {"fair": 0.5}
        for name, rate in RATES.items():
            y = reader.RESET
            for home, arrival, op, bare in legs:
                duration = rate if name == "no_turn" or home != arrival else 1.0
                y = (bare if name == "no_link" else op) @ step(duration) @ y
            probabilities[name] = float(
                abs(y[0] + (-1j if end % 2 else 1) * y[3]) ** 2 / 2
            )
        result[int(end)] = dict(
            positions=[legs[0][0]] + [x[1] for x in legs], p=probabilities
        )
    return result


def readings(i, t, h):
    mesh = reader.layout(i)
    all_words = front._words(i)
    for k in range(1, min(2, len(all_words)) + 1):
        records = predict(
            mesh, all_words[:k], {name: t[name][:k] for name in ("lab", "lo", "hi")}
        )
        for end, r in records.items():
            value = int(h[k - 1, end])
            if abs(value) != 1:
                raise ValueError("missing sign")
            yield dict(**r, sign=value)


def compare(rows):
    table = {}
    for name in list(RATES)[1:] + ["fair"]:
        score = 0.0
        expected = 0.0
        count = 0
        for row in rows:
            p, q = row["p"]["nominal"], row["p"][name]
            if not 0 < p < 1 or not 0 < q < 1:
                raise ValueError("boundary")
            if p != q:
                count += 1
            pos, neg = log(p / q), log((1 - p) / (1 - q))
            score += pos if row["sign"] > 0 else neg
            expected += p * pos + (1 - p) * neg
        table[name] = dict(
            changing=count,
            observed=score,
            predictable=expected,
            passes=score >= log(800),
        )
    return dict(n=len(rows), comparisons=table)


def report():
    data = {}
    for key, (i, t, h) in fresh.load():
        data[key] = dict(writes=len(h), readings=list(readings(i, t, h)))
    rows = [z for panel in data.values() for z in panel["readings"]]
    returns = [
        z
        for z in rows
        if len(z["positions"]) == 3
        and z["positions"][0] == z["positions"][2] != z["positions"][1]
    ]
    return dict(
        receipts=packet.digest(fresh.BOOK),
        panel=len(data),
        writes=sum(v["writes"] for v in data.values()),
        stops=[sum(v["writes"] == k for v in data.values()) for k in (0, 1)],
        cutoff=log(800),
        first=sum(len(z["positions"]) == 2 for z in rows),
        all=compare(rows),
        returns=compare(returns),
        cases=data,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
