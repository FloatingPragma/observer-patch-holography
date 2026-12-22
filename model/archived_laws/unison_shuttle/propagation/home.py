"""What the three native contacts at home zero predict without the survey."""

from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np
from scipy.stats import norm

from .. import records
from ..circulation import larger, replicate
from . import held, read

HERE = read.HERE
Z = norm.isf(0.01 / 192)
GAIN = 1 / 64
HORIZONS = (1, 4, 16, 64)


def extract(root, case, pin):
    # Custody only. Copy out the owner's columns so the prediction cannot
    # consult the arrays of the other observers or the final commitment.
    manifest = (root / "manifest.json").read_bytes()
    if manifest != (pin / "manifest.json").read_bytes():
        raise ValueError("wrong history")
    folder = root / case
    for name, expected in json.loads(manifest)["cases"][case]["files"].items():
        if records.booking.digest(folder / name) != expected:
            raise ValueError("changed packet")
    log = json.loads((folder / "home.json").read_bytes())
    with np.load(folder / "pass.npz") as tape, np.load(folder / "versions.npz") as book:
        owner = next(records.observer.packets(log, tape, book))
    if owner["home"] != 0:
        raise ValueError("wrong owner")
    keys = ("neighbors", "face", "lab", "codes", "lo", "hi", "close", "rate")
    return sha256(manifest).hexdigest(), {
        k: np.array(owner[k], copy=True) for k in keys
    }


def channels(packet):
    peers = packet["neighbors"]
    if len(set(peers)) != 3 or min(peers) <= 0:
        raise ValueError("expected the three neighbours of 0")
    code = packet["codes"].reshape(-1, 3).astype(int)
    match = packet["lab"][:, :, None] == peers
    if not ((match.sum(1) == 1).all() and (match.sum(2) == 1).all()):
        raise ValueError("wrong contacts")
    # Home zero is the lower endpoint of each comparison.
    f = np.einsum("ij,ijk->ik", code // 3 % 3 - code // 27, match)
    quiet = np.all(code == 40, axis=1)
    assert not np.any(f[quiet])
    # Each ring begins at 0 and visits the smaller adjacent home first.
    # Corner j is incident to edges j and j-1. Use H = -B z.
    kick = np.zeros((3, 3))
    for j, corner in enumerate(packet["face"]):
        a, b = sorted((j, (j - 1) % 3), key=peers.__getitem__)
        scale = 2 / (5 if corner < 12 else 6)
        kick[a, j], kick[b, j] = -scale, scale
    impulse = (packet["rate"] @ [0, 0.4, 0, -0.6]) @ kick.T
    return f, quiet, kick, impulse


def weights(close, f):
    """At index t-65 each prediction uses labels up to t-1 only."""
    current = np.cumsum(f, axis=0)
    running = np.vstack((np.zeros_like(close[:1]), np.cumsum(close - current, axis=0)))

    def mean(n):
        return (running[64:] - running[64 - n : len(running) - n]) / n + current[63:]

    recent = mean(4)
    return {"raw": -recent, "centred": mean(64) - recent}


def report(coeff, y, variance):
    return dict(contrast=float(np.sum(coeff * y)), se=float(np.sqrt(variance)))


def panel(w, h, valid, y, f, kick, impulse):
    w = np.where(valid[:, None], w, 0)
    # w[t] covers t,...,t+h-1. All reuse is combined before squaring.
    terminal = np.zeros_like(y)
    terminal[64 + h :] += w
    terminal[64:-h] -= w
    np.testing.assert_allclose(terminal.sum(0), 0, atol=1e-9)
    total = -np.cumsum(terminal, axis=0)
    total[-1] = 0
    electric = report(terminal, y, 3 * np.sum(terminal**2))
    electric["contrast"] -= float(np.sum(total * f))
    magnetic = report(total, impulse, (39 / 25) * np.sum((total @ kick) ** 2))
    return dict(
        count=int(valid.sum()),
        norm=float(np.sum(w**2)),
        magnetic=magnetic,
        electric=electric,
    )


def score(packet):
    f, idle, kick, impulse = channels(packet)
    y = (packet["lo"] + packet["hi"]) / 2
    prior = weights(packet["close"], f)
    rows = []
    for h in HORIZONS:
        if len(y) < 65 + h:
            raise ValueError("incomplete home history")
        chosen = np.lib.stride_tricks.sliding_window_view(idle[64:-1], h).all(1)
        for kind, sequence in prior.items():
            for quiet in (False, True):
                valid = chosen if quiet else np.ones_like(chosen)
                out = panel(sequence[: len(valid)], h, valid, y, f, kick, impulse)
                rows.append(dict(h=h, weight=kind, quiet=quiet, **out))
    return rows


def limits(row):
    """Intersection of positive gains beating a zero prediction at both meters."""
    if not row["norm"]:
        return 0.0
    return max(
        0.0,
        min(
            2 * (row[k]["contrast"] - Z * row[k]["se"]) / row["norm"]
            for k in ("magnetic", "electric")
        ),
    )


def run(first, second, third):
    r = dict(plan=records.booking.digest(HERE / "HOME_PLAN.md"), cutoff=Z)
    for name, root, case, pin in (
        ("long", first, larger.KEY, larger.HERE / "level3"),
        ("short", second, replicate.KEY, larger.HERE / "level3_repeat"),
        ("held", third, held.KEY, HERE / "held_l3"),
    ):
        r[name + "_digest"], packet = extract(root, case, pin)
        r[name] = score(packet)
    return r


if __name__ == "__main__":
    print(json.dumps(run(*map(Path, sys.argv[1:])), indent=1, allow_nan=False))
