"""Independent downstream inputs on a previously selected encounter."""

from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import sys

import numpy as np
from scipy.stats import binom

from ..unison_reply import front, packet, records
from ..unison_reply.cut_clock import run
from . import acquire, law, return_path

SEED = return_path.SEED
BOOK = acquire.HERE / "fresh_receipts.json"
DATA = acquire.HERE / "fresh.npz"


class Inputs:
    def __init__(self, pair, stream):
        self.original = np.random.default_rng(SEED if stream else [SEED, 638])
        self.fresh = np.random.default_rng([202612202, pair, stream])
        self.n = 0

    def __getattr__(self, name):
        return getattr(self.original, name)

    def normal(self, *, size):
        if size == (2, 30):
            self.n += 1
        rng = self.original if self.n <= 3 else self.fresh
        return rng.normal(size=size)

    def random(self, size):
        self.n += 1
        if self.n > 3:
            return self.fresh.random(size)
        x = self.original.random(size)
        if self.n == 3:
            if size != 5:
                raise ValueError("different third mask")
            x[1] = self.fresh.random()
        return x


def cases():
    for i in range(64):
        for j in (0, 2):
            yield f"p{i}-{j}", i, j


def execute(job):
    base, (key, pair, j) = job

    def source(seed):
        if seed == SEED:
            return Inputs(pair, 1)
        if seed == [SEED, 638]:
            return Inputs(pair, 0)
        raise ValueError("unexpected randomness")

    opts = dict(source=source, phase=(3, j * np.pi / 2))
    a = law.settle(0, SEED, base, **opts)
    b = law.simulate(0, SEED, late=True, **opts)
    full = packet.full_digest(a)
    if full != packet.full_digest(b):
        raise ValueError("different legal service")
    law.audit(*a)
    i, t, h, first = law.deliver(*a, 0)
    seals = [first]
    for home in run.HOMES[1:]:
        info, tape, hand, last = law.deliver(*a, home)
        if (
            i != info
            or "seed" in info
            or first["active_sha256"] != last["active_sha256"]
        ):
            raise ValueError("mismatched receipts")
        np.testing.assert_array_equal(h, hand, strict=True)
        for k, v in t.items():
            np.testing.assert_array_equal(v, tape[k], strict=True)
        seals.append(last)
    meta = dict(full=full, seals=seals, writes=len(h))
    return key, meta, dict(info=np.array(json.dumps(i, sort_keys=True)), hand=h, **t)


def pins():
    return dict(
        parent=packet.digest(return_path.BOOK),
        law=packet.digest(acquire.HERE / "law.py"),
        driver=packet.digest(Path(__file__)),
        plan=packet.digest(acquire.HERE / "FRESH.md"),
        kernel=packet.pin()["kernel"],
        seed=SEED,
        law_name=law.LAW,
    )


def capture(repo):
    rows, arrays = {}, {}
    with packet.collider(repo) as base, ProcessPoolExecutor(max_workers=4) as pool:
        for key, row, a in pool.map(execute, [(base, c) for c in cases()]):
            rows[key] = row
            arrays.update({key + "_" + k: v for k, v in a.items()})
    packet.save(BOOK, DATA, dict(**pins(), cases=rows), arrays)


def load():
    meta = json.loads(BOOK.read_bytes())
    rows = meta.pop("cases")
    if meta != dict(**pins(), file=packet.digest(DATA)) or list(rows) != [
        k for k, _, _ in cases()
    ]:
        raise ValueError("execution mismatch")
    with np.load(DATA, allow_pickle=False) as f:
        for key, pair, j in cases():
            i, t, h = packet.unpack(f, key)
            seals = rows[key]["seals"]
            if (
                rows[key]["writes"] != len(h)
                or [v["receiver"] for v in seals] != run.HOMES
                or len({v["active_sha256"] for v in seals}) != 1
            ):
                raise ValueError("bad seal")
            records.verify(i, t, h)
            yield key, pair, j, (i, t, h)


def report():
    with np.load(acquire.DATA, allow_pickle=False) as f:
        b, u, v = packet.unpack(f, "relay-2025012-1")
    mesh = front.field.layout(b)
    rows = {}
    for key, pair, j, (i, t, h) in load():
        w = front._words(i)
        np.testing.assert_array_equal(w[:3], front._words(b)[:3])
        for name, a in u.items():
            np.testing.assert_array_equal(t[name][:3], a[:3])
        target = v[:3].copy()
        target[2, 5] = h[2, 5]
        np.testing.assert_array_equal(h[:3], target)
        np.testing.assert_array_equal(np.flatnonzero(h[2]), [2, 5, 11, 13, 14])
        np.testing.assert_array_equal(
            t["lab"][3, 19], [14, 5, 9] if h[2, 5] > 0 else [5, 14, 9]
        )
        np.testing.assert_array_equal(t["lab"][3, 14, :2], [10, 19])
        if t["lab"][3, 5, 0] != 19:
            raise ValueError("prior meeting")
        gain = int(front._gains(mesh, w, t["lab"])[3, 28])
        rows[key] = dict(
            sign=int(h[2, 5]), gain=gain, close=float(t["close"][3, 28]), writes=len(h)
        )
    diffs = np.array(
        [
            [rows[f"p{k}-0"][s] - rows[f"p{k}-2"][s] for s in ("sign", "gain", "close")]
            for k in range(64)
        ]
    )
    sign, gain, close = diffs.T
    if np.any((gain > 0) | (sign < 0) | ((sign == 0) & (gain != 0))):
        raise ValueError("direction")
    return dict(
        receipt=packet.digest(BOOK),
        sign_changes=int(np.count_nonzero(sign)),
        sign_limits=binom.ppf([0.005, 0.995], 64, 0.64061335 - 0.03347589).tolist(),
        transfer_changes=int(np.count_nonzero(gain)),
        transfer_limits=binom.ppf([0.005, 0.995], 64, 0.15178437).tolist(),
        mean_meter_drop=float(-close.mean()),
        max_error=float(np.max(abs(close - gain))),
        rows=rows,
    )


if __name__ == "__main__":
    if len(sys.argv) > 1:
        capture(Path(sys.argv[1]))
    print(json.dumps(report(), indent=1, allow_nan=False))
