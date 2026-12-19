"""Independent local forecast and error audit from the last receiver at seal.

Use two directories in long, short order for local.json, or one for held.json.
"""

from collections import deque
from hashlib import sha256
import json
from math import log, sqrt
from pathlib import Path
from statistics import NormalDist
import sys

import numpy as np
from scipy.sparse import csr_matrix

from ..circulation import audit_l3, audit_repeat, test_growth
from ...chime import sphere

HERE = Path(__file__).parent
PAIRS = [("full", v) for v in ("memory", "zero", "omit", "reverse")] + [
    ("memory", "zero")
]


def geometry(info, tape):
    assert "seed" not in info and set(info["final_loads"]) == {1}
    _, degree, C, signs, _, low, high = test_growth.oriented(info)
    # Form the ring circulation in the recorded sense. A positive loop
    # combination contributes a *negative* impulse at the opening edge.
    ring = csr_matrix((C * signs).T, dtype=float)
    impulse = ring.multiply((-2 / degree)[:, None]).tocsr()
    C = C.astype(float)
    values, vectors = np.linalg.eigh(C.T @ C)
    assert abs(values[0]) < 1e-10 and values[1] > 0.01
    eig = values[1:]
    P = (C @ vectors[:, 1:]) / np.sqrt(eig)
    np.testing.assert_allclose(P.T @ P, np.eye(len(eig)), atol=1e-11)
    assert min(eig[k] - eig[k - 1] for k in (3, 15)) > 1e-7

    # Reconstruct each gain from the other party, in its own slot order.
    T = info["passes"]
    codes = sphere._codes(info).reshape(1280, T, 3)
    f = np.empty((T, len(high)))
    for t, visits in enumerate(tape["lab"]):
        hit = visits[high] == low[:, None]
        assert np.all(hit.sum(1) == 1)
        w = codes[high, t, hit.argmax(1)].astype(int)
        f[t] = w // 27 - w // 3 % 3
        assert np.all(f[t] == w % 3 - w // 9 % 3)
    return ring, impulse, f, eig, P


def regressors(raw, close, sent):
    """Only the eight preceding writes are in scope, oldest first."""
    z = raw[..., ::2] + 1j * raw[..., 1::2]
    mem = np.hstack(z.imag)
    yield "memory", mem
    # Four closes at j,j-1,j-2,j-3. Their three adjustments count
    # f[j] three times, f[j-1] twice and f[j-2] once.
    c = np.array(
        [
            (close[j - 3 : j + 1].sum(0) + 3 * sent[j] + 2 * sent[j - 1] + sent[j - 2])
            / 4
            for j in range(4, 8)
        ]
    )
    for name, rotations in (("full", c), ("reverse", -c), ("omit", c - sent[-4:])):
        columns = [mem]
        for lag in (1, 2, 4):
            phase = rotations[-lag:].sum(0)[:, None] / [9, -6]
            unit = np.exp(1j * phase)
            columns.extend([unit.imag, (unit * z[-lag]).imag])
        if name != "omit":
            columns.append(sent[-1, :, None])
        yield name, np.hstack(columns)


def forecasts(rate, closing, sent):
    # Target label t+1, beginning with 32 training targets 97..128.
    # Accumulate only completed pairs. Re-sum the deque at every fit.
    windows = {k: deque(maxlen=32) for k in ("memory", "full", "reverse", "omit")}
    T, m, _ = rate.shape
    out = {k: np.empty((T - 129, m)) for k in windows}
    for t in range(96, T - 1):
        past = slice(t - 8, t)
        design = dict(regressors(rate[past], closing[past], sent[past]))
        if t >= 128:
            for key, x in design.items():
                assert len(windows[key]) == 32
                moments = sum(windows[key])
                gram = moments[:, :-1] + (32 * m / 100) * np.eye(x.shape[1])
                out[key][t - 128] = x @ np.linalg.solve(gram, moments[:, -1])
        # Only now can a magnetic outcome enter the training history.
        target = (2 * rate[t, :, 1] - 3 * rate[t, :, 3]) / 5
        for key, x in design.items():
            windows[key].append(x.T @ np.column_stack((x, target)))
    return out


def dot(a, b):
    return float(np.einsum("ij,ij->", a, b))


def score(panel, operator, prediction, magnetic, electric, alpha):
    """Compute separate squared errors, then subtract. Check both widths."""
    assert [(x["first"], x["second"]) for x in panel["comparisons"]] == PAIRS
    metered = {"magnetic": magnetic, "electric": electric}
    loss = {}
    for key, y in metered.items():
        loss[key] = {}
        for model, guess in prediction.items():
            err = y - guess
            loss[key][model] = dot(err, err)
    errors = []
    for row in panel["comparisons"]:
        a, b = row["first"], row["second"]
        delta = prediction[a] - prediction[b]
        # The adjacent electric increments share one opening with
        # negative covariance. Include both endpoints, with no wrap.
        ve = 24 * (dot(delta, delta) - dot(delta[:-1], delta[1:]))
        coefficient = operator @ delta.T
        vm = 4 * 3 * ((2 / 5) ** 2 + (3 / 5) ** 2) * dot(coefficient, coefficient)
        bound = {
            "electric": sqrt(ve) * NormalDist().inv_cdf(1 - alpha / 2),
            "magnetic": min(
                2**i * log(2 * 21 / alpha) + vm / 2 ** (i + 1) for i in range(21)
            ),
        }
        for k in metered:
            value = loss[k][b] - loss[k][a]
            expected = [row[k]["gain"], row[k]["width"]]
            pair = [value, bound[k]]
            np.testing.assert_allclose(pair, expected, atol=2e-6, rtol=1e-9)
            for sign in [-1, 1]:
                assert np.sign(value + sign * bound[k]) == np.sign(
                    expected[0] + sign * expected[1]
                )
            errors.append(np.abs(np.subtract(pair, expected)))
    return np.max(errors, axis=0)


def check(info, tape, row, alpha, extra=False):
    assert row["first"] == 129 and row["last"] == len(tape["rate"]) - 1
    ring, impulse, f, eig, P = geometry(info, tape)
    ranks = ["all", 15, 3]
    if extra:
        cuts = [0.25, 0.5, 1, 2, 4, 6, 8]
        assert [p["cutoff"] for p in row["panels"]] == ranks + cuts
        ranks.extend(int(np.count_nonzero(eig <= x + 1e-10)) for x in cuts)
        for n, p in zip(ranks, row["panels"], strict=True):
            assert abs(p["highest"] - eig[-1 if n == "all" else n - 1]) < 1e-10
    assert [p["rank"] for p in row["panels"]] == ranks
    guesses = forecasts(tape["rate"], (ring @ tape["close"].T).T, (ring @ f.T).T)
    # Read the electrical outcomes only after every forecast is fixed.
    y = (np.diff(tape["hi"][128:], axis=0) + np.diff(tape["lo"][128:], axis=0)) / 2 - f[
        128:-1
    ]
    r = tape["rate"][128:-1]
    z = (2 * r[:, :, 1] - 3 * r[:, :, 3]) / 5
    max_rank = max(ranks[1:])
    Q = P[:, :max_rank]
    modes = impulse @ Q
    compressed = {k: x @ modes for k, x in guesses.items()}
    projected = y @ Q
    h = z @ modes
    errors = []
    for panel in row["panels"]:
        n = panel["rank"]
        if n == "all":
            op = impulse
            x = {k: (op.T @ v.T).T for k, v in guesses.items()}
            mag, el = (op.T @ z.T).T, y
        else:
            op = modes[:, :n]
            x = {k: v[:, :n] for k, v in compressed.items()}
            mag, el = h[:, :n], projected[:, :n]
        x["zero"] = 0.0
        errors.append(score(panel, op, x, mag, el, alpha))
        del x
    print(
        row["last"] - 128,
        "targets",
        ranks,
        "max |gain, width error|",
        np.max(errors, axis=0),
        flush=True,
    )


def run(*roots):
    if len(roots) == 1:
        from . import held

        root = roots[0]
        result = json.loads((HERE / "held.json").read_bytes())
        assert result["alpha"] == 0.01 / 100
        assert (
            result["manifest"]
            == sha256((root / "manifest.json").read_bytes()).hexdigest()
        )
        seals = json.loads((root / "receipts.json").read_bytes())[held.KEY]
        assert [s["receiver"] for s in seals] == [0, 1279]
        assert seals[0]["active_sha256"] == seals[1]["active_sha256"]
        info, tape = held.inbox(root, 1279)
        assert all(
            s["last_repair"] == info["passes"] and s["seal"] == s["last_receipt"] + 1
            for s in seals
        )
        assert info["strict_repairs"] == 187
        check(info, tape, result["reading"], result["alpha"], True)
        return
    long_root, short_root = roots
    result = json.loads((HERE / "local.json").read_bytes())
    assert result["alpha"] == 0.01 / 60
    assert result["plan"] == sha256((HERE / "LOCAL_PLAN.md").read_bytes()).hexdigest()
    for key, root in (("long", long_root), ("short", short_root)):
        assert (
            result[key + "_digest"]
            == sha256((root / "manifest.json").read_bytes()).hexdigest()
        )
    check(*audit_l3.delivered(long_root)[:2], result["long"], result["alpha"])
    repeat = json.loads((audit_repeat.HERE / "replicate.json").read_bytes())
    check(*audit_repeat.inbox(short_root, repeat)[:2], result["short"], result["alpha"])


if __name__ == "__main__":
    run(*map(Path, sys.argv[1:]))
