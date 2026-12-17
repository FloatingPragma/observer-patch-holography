"""A reference at the central detector for the ruler. The source stays fixed."""

import argparse
import json
from hashlib import sha256
from math import sqrt

import numpy as np

from . import forecast as f
from . import reader as m
from . import reference as ref

SEED = 202612171559
GAIN = float(m.equal.D)


def run():
    ref.registration()
    m.uniform.hardware()
    tape = (m.ROOT / "reference.json").read_bytes()
    rate = ref.interval(json.loads(tape)["dwell"])[1]
    rng = np.random.default_rng(SEED)
    words = m.panel.settings()

    def survey(word, case):
        return [
            m.trial(rng, word, case, y, GAIN, rate, central=True) for y in m.APERTURES
        ]

    return {
        "manifest": ref.SHA,
        "reference": sha256(tape).hexdigest(),
        "gain": str(m.equal.D),
        "seed": SEED,
        "bank": m.N,
        "sharp": [survey(word, "sharp") for word in words],
        "blind": survey(words[-1], "shuffle"),
    }


def projection(y, banks, method, rate):
    """Reconstruct (b·y)² by inverting the agreement probability on its small branch."""
    s2 = 1 - y @ y
    plus, minus = (f.aperture(z, s2, method) for z in banks)
    w = (minus - plus[::-1]) / (2 * sqrt(2 * s2) * rate)
    assert max(abs(w)) < 0.001
    return (36 * 28 / GAIN**2) * 2 * w / (1 + np.sqrt(1 - 16 * w * w))


def read(table):
    assert (
        table["reference"]
        == sha256((m.ROOT / "reference.json").read_bytes()).hexdigest()
    )
    assert table["bank"] == m.N and table["gain"] == str(m.equal.D)
    rate = ref.interval(f.load("reference.json")["dwell"])[1]
    decoder, last = m.panel.decoder()
    # A tangent to the last tilted cut. Predict the off-axis response from the
    # first ten normal measurements alone, without using the polarization.
    t, *a = map(float, m.panel.settings()[-1].normal)
    a = np.array(a)
    y = m.APERTURES[-1]
    u = np.r_[a @ y, y + a * (a @ y) / (1 + t)]
    xy = np.array([u[i] * u[j] * (1 + (i != j)) for i, j in m.panel.interval.MONOMIALS])
    result = {}
    for method in ("angle", "clock"):

        def readings(row, method=method):
            return np.array(
                [
                    projection(y, bank, method, rate)
                    for y, bank in zip(m.APERTURES, row, strict=True)
                ]
            )

        data = np.array(list(map(readings, table["sharp"])))
        normal = data[:, 1:4].sum(axis=1) / 0.64

        def predict(target, normal=normal):
            w = target @ decoder
            return [
                float(w @ normal[:10, 1]),
                float(abs(w) @ np.max(abs(normal[:10] - normal[:10, 1:2]), axis=1)),
            ]

        result[method] = {
            "ten": predict(last),
            "held": f.interval(normal[-1]),
            "oblique_prediction": predict(xy),
            "oblique": f.interval(data[-1, -1]),
            "central": f.interval(data[-1, 0]),
            "blind": f.interval(readings(table["blind"])[1:4].sum(axis=0) / 0.64),
            "all": [f.interval(row) for row in normal],
        }
    return result


if __name__ == "__main__":
    cmd = argparse.ArgumentParser()
    cmd.add_argument("--write", action="store_true")
    receipt = run()
    out = m.ROOT / "centred.json"
    if cmd.parse_args().write:
        out.write_text(json.dumps(receipt, separators=(",", ":")) + "\n")
    else:
        assert receipt == f.load("centred.json")
    result = read(receipt)
    for bank in result.values():
        del bank["all"]
    print(result)
