"""Time the admissions, confirmations and complete A,C cycles with H,Y."""

import argparse
from functools import cache
import json
from math import pi, sqrt
from pathlib import Path
import subprocess

import numpy as np
from scipy.signal import fftconvolve
from scipy.stats import nbinom

from ..clockpath import probe
from ..coincidence import reader, reference

HERE = Path(__file__).parent
OUTPUT = HERE / "returns.json"
LDC = "bdc6d678ede93b2f9f143dc8f764bf515510fa3f"
SEED = 202612171853
N = 2**68
OFFSETS = (84, 254)
PAIRS = 400
LIMIT = 10240
END = 2*LIMIT + max(OFFSETS)
SETTING = np.array([0., .5, 0.])


def registration():
    reference.registration()
    reader.uniform.hardware()
    data = probe.registration()
    assert data["manifest"] == reference.SHA
    assert data["extract"] == "1cd50eb7958cbed07ce2a23c147255b22dd42020e21bd3d6f2a5b288e03c1110"
    assert data["fields"] == [0, 0, 0, 0, 1, 0, -1, -2, 0]
    data["stock_transfers"] = [
        [i, j, field, round(chance, 12)]
        for i, j, field, chance in data["stock_transfers"]
    ]
    return data


def collider(root, fields):
    run = subprocess.run(
        ["node", str(HERE / "charge.mjs"), str(root)],
        input=json.dumps(dict(fields=fields, end=END)), text=True, capture_output=True,
    )
    if run.returncode:
        raise RuntimeError(run.stderr[-1200:])
    return json.loads(run.stdout)


def predictions():
    """Independent OPH restriction inside the full ten-home sector."""
    # Check both active layers, including the fields on inactive links.
    hold = probe.pulse((0,))
    pulse = probe.pulse((8,))
    pair = probe.pulse_pair()
    probe.close(abs(pulse[:2, :2]), abs(pair))
    probe.close(hold[0, 0] / hold[1, 1], np.exp(1j/108))
    # Common neutral evolution drops out on summing both neutral locations.
    a, b = pair[1, :] * pair[:, 0]
    clean = abs(a + b*np.exp(-1j*np.arange(END+1)/108))**2
    return dict(single=abs(pair[1, 0])**2, clean=clean, marked=abs(a)**2 + abs(b)**2)


def settings():
    word = reader.panel.settings()[0]
    assert tuple(word.normal) == (1, 0, 0, 0)
    yield "vacuum", .5
    for name, gain in (("unit", 1.), ("common", float(reader.equal.D))):
        p = reader.source(word, "sharp", SETTING, gain, central=True)
        yield name + "+", p
        yield name + "-", 1-p


def chances(p):
    c = p*p + (1-p)**2
    s2 = 1 - SETTING @ SETTING
    both = 4/(3*pi*sqrt(2)) * sqrt(s2/2)
    opened = both*p*p/c + (1-both)/2
    return c, opened*s2/2


@cache
def proposals():
    """Column r counts proposals through r pairs. Four independent admissions per pair."""
    k = 4*np.arange(1, PAIRS+1)
    return nbinom.pmf(np.arange(LIMIT+1)[:, None] - k, k, float(reader.uniform.P))


def stops(c, d):
    # First disagreement or tally return. Given survival, a tie has hazard 1/(2j).
    j = np.arange(1, PAIRS+1)
    alive = np.r_[1., np.cumprod((1-d)*(1-1/(2*j)))]
    tick = alive[:-1] - alive[1:]
    # Column t counts pairs through t confirmations, including the last success.
    confirmations = nbinom.pmf(j[:, None] - j, j, c)
    one = proposals() @ confirmations[:, 0]
    cycle = proposals() @ (confirmations @ tick)
    twice = fftconvolve(cycle, cycle)
    for row in (one, cycle, twice):
        assert abs(row.sum()-1) < 2e-13 and row.min() > -1e-15
    return dict(slot=one, tick=cycle, held=twice)


def banks(table):
    clean = np.asarray(table["clean"])
    marked = np.broadcast_to(table["marked"], clean.shape)

    def exposed(v, law):
        return [float(v[o:o+len(law)] @ law) for o in OFFSETS]

    yield "single", [float(table["single"])]
    yield "empty", exposed(clean, [1.])
    yield "pair", exposed(clean, proposals()[:, 0])
    for name, p in settings():
        c, d = chances(p)
        for tag, confirm in (("serial", c), ("first", 1.)):
            if tag == "first" and name.startswith("common"):
                continue
            rows = stops(confirm, d)
            for stop, law in rows.items():
                yield f"{tag}/{name}/{stop}", exposed(clean, law)
            if tag == "serial" and name == "unit+":
                yield "marked", exposed(marked, rows["tick"])


def counts(rng, probability):
    # At most 2^61 hits per subtotal. Accumulate the bank as a Python integer.
    blocks = rng.binomial(2**48, round(probability, 11), size=(N >> 61, 8192))
    return sum(map(int, blocks.sum(axis=1)))


def experiment(root=None):
    info = registration()
    table = predictions()
    if root is not None:
        replay = collider(root, info["fields"])
        for k, expected in table.items():
            np.testing.assert_allclose(replay[k], expected, atol=1e-11, rtol=0)
        table = replay
    rng = np.random.default_rng(SEED)
    hits = {k: [counts(rng, p) for p in row] for k, row in banks(table)}
    return dict(opening=info, ldc=LDC, trials=N, seed=SEED, offsets=list(OFFSETS), hits=hits)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ldc", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if args.write and args.ldc is None:
        parser.error("Provide the original Collider checkout to generate the record.")
    result = experiment(args.ldc)
    if args.write:
        OUTPUT.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8", newline="\n")
    else:
        assert result == json.loads(OUTPUT.read_bytes())
