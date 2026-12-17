"""Fair preparations with fixed marginal signs and different pairing on the same fork."""

import argparse
import hashlib
import json
from fractions import Fraction as F
from itertools import product
from math import ceil, sqrt

import numpy as np

from .. import pairs
from .. import panel as p
from .check import HERE, ROOT, SHA


def signals(f):
    """Run each pure preparation separately before taking its fair average."""
    loop = (3, 4, 3, 3, 3)
    undo = tuple(j for j in reversed(loop) for _ in range(3))

    def block(word):
        return p.sky.product(word)[2:4, 2:4]

    inputs = block((2, 2) + undo + (2, 2)) @ block(loop) @ block((2,))
    p.compare.close(inputs.conj().T @ inputs, 5 / 8 * p.sky.EYE)
    gate, losses = p.compare.native(f.code, 2)
    columns = []
    for z in inputs.T:
        packet = np.outer(z, z.conj()) * 8 / 5
        out = gate @ packet @ gate.conj().T
        passed = 1 - p.compare.probs(losses, packet).sum()
        signs = []
        for axis in p.sky.AXES:
            r = np.einsum("ijk,kj->i", p.sky.effects(True, axis), out).real
            p.compare.close(r.sum(), passed)
            signs.append(r[0] - r[1])
        raw = np.array([passed, *signs])
        a = np.rint(raw * 10240).astype(int)
        p.compare.close(raw, a / 10240)
        columns.append([F(int(x), 10240) / f.gain for x in a])
    cols = np.array(columns, dtype=object)
    mixed, means = p.observe(f, True)
    p.compare.close(np.array(cols.mean(axis=0) * f.gain, float), np.r_[mixed, means])
    return cols


def scores(cols, c):
    """Unsigned double pass and symmetric spatial dyad, with both gains removed."""
    A = np.zeros((4, 4), dtype=object)
    for i, j in product(range(2), repeat=2):
        A += F(1 + (-1) ** (i + j) * c, 4) * np.outer(cols[i], cols[j])
    return A[0, 0], A[1:, 1:]


def settings():
    cfg = p.settings()
    cols = [signals(f) for f in cfg]
    u = cols[0][0, 1:]
    assert np.array_equal(-u, cols[0][1, 1:]) and u @ u == 1
    checks = {}
    for kind, c in (("shared", 1), ("independent", 0), ("opposite", -1)):
        tab = []
        for f, values in zip(cfg, cols, strict=True):
            gamma, *w = f.normal
            w = np.asarray(w, dtype=object)
            unsigned, D = scores(values, c)
            assert unsigned == gamma**2 + c * (w @ u) ** 2
            assert unsigned - D.trace() == 1 - c
            assert D.trace() == w @ w + c * (1 + (w @ u) ** 2)
            tab.append([str(unsigned), str(D.trace())])
        checks[kind] = tab
    return cfg, checks


def bank(frames):
    # Only v=0. The shared comparison uses the sharp bank as a symmetry
    # contrast. Its sampling errors are those of the actual sharp exposures.
    rows = []
    for j, f in enumerate(frames[:7]):
        n = f["trials_per_cell"]
        d = float(F(f["gain"]))
        gamma = float(F(f["normal"][0]))
        row = f["spatial" if j == 0 else "second_bank"][0]
        assert len(row) == 7 and sum(row) == n and min(row) >= 0
        a, b, _, x, y, _, _ = row
        scale = 108 / (d * d)
        upper = min(1, d * (gamma + sqrt(gamma * gamma - 1)))
        rows.append(
            (scale * (a + x - b - y) / n, (scale * upper) ** 2 / n, 2 * scale / n)
        )
    return np.array(rows).T


def read(frames):
    mean, var, cap = bank(frames)

    def estimate(c):
        err = sqrt(60 * ((c * c) @ var)) + 20 * np.max(abs(c) * cap)
        return [round(float(mean @ c), 9), (ceil(1e8 * err) + 1) / 1e8]

    rest, *axes = np.eye(7)
    even = np.array(axes).reshape(3, 2, 7).mean(axis=1)
    pressure = (16 * even - 25 * rest) / 9
    return {
        "rest": estimate(rest),
        "tilt_means": [estimate(row) for row in even],
        "pressure": [estimate(row) for row in pressure],
        "trace": estimate(pressure.sum(axis=0) - rest),
    }


def run():
    src = (ROOT / "receipt.json").read_bytes()
    manifest = ROOT / "../../../../../cloud/receipts/level202-r13952/manifest.json"
    r = json.loads(src)
    assert hashlib.sha256(manifest.read_bytes()).hexdigest() == r["manifest"] == SHA
    extra = (ROOT / "pairs.json").read_bytes()
    hidden = json.loads(extra)
    assert hidden["manifest"] == SHA
    cfg, checks = settings()
    assert r["pilot_words"] == p.native() and not p.design()[0][0].any()
    data = {
        "pairs_sha256": hashlib.sha256(extra).hexdigest(),
        "manifest": SHA,
        "source_sha256": hashlib.sha256(src).hexdigest(),
        "exact_unsigned_and_pole": checks,
    }
    for kind, name in (("ray", "symmetrized_sharp"), ("mixture", "independent")):
        frames = r[kind]["frames"]
        for f, rec in zip(cfg, frames, strict=True):
            assert (
                list(map(str, f.normal)) == rec["normal"] and str(f.gain) == rec["gain"]
            )
        data[name] = read(frames)
        rec = hidden[kind][0]
        assert rec["normal"] == frames[0]["normal"] and rec["gain"] == "1"
        out = pairs.infer(rec, cfg[0])
        data[name]["hidden_trace_D"] = np.round(out[6], 10).tolist()
        data[name]["hidden_one_sign"] = np.round(out[8:], 10).tolist()
    return data


if __name__ == "__main__":
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("--write", action="store_true")
    result = run()
    text = json.dumps(result, indent=2, allow_nan=False) + "\n"
    dst = HERE / "pairing.json"
    if args.parse_args().write:
        dst.write_text(text)
    else:
        assert text == dst.read_text()
    for key in ("symmetrized_sharp", "independent"):
        print(key, result[key])
