"""Third-write input controls with all twenty receiver seals."""

from itertools import product
import json
from pathlib import Path
import sys

import numpy as np

from ..unison_reply import front, packet, records
from ..unison.round_screen import geometry
from . import acquire, fresh, law

BOOK = acquire.HERE / "signal_receipts.json"
DATA = acquire.HERE / "signal.npz"
PAIR = 2


class Detector(fresh.Inputs):
    def __init__(self, key):
        super().__init__(PAIR, 0)
        self.key = key

    def random(self, size):
        x = super().random(size)
        if self.n == 3:
            if size != 5:
                raise ValueError("expected the same read mask")
            x[[1, 4]] = [0.01 if s == "+" else 0.99 for s in self.key]
        return x


def keys():
    return ["".join(v) for v in product("+-", repeat=2)]


def source(key):
    def draws(seed):
        if seed == fresh.SEED:
            return fresh.Inputs(PAIR, 1)
        if seed != [fresh.SEED, 638]:
            raise ValueError("unknown source")
        return Detector(key)

    return draws


def pins():
    return dict(
        plan=packet.digest(acquire.HERE / "SIGNAL.md"),
        parent=packet.digest(fresh.BOOK),
        driver=packet.digest(Path(__file__)),
        law=packet.digest(acquire.HERE / "law.py"),
        kernel=packet.pin()["kernel"],
        pair=PAIR,
    )


def generate(repo):
    rows, arrays = {}, {}
    with packet.collider(repo) as base:
        for key in keys():
            draw = source(key)
            a = law.settle(0, fresh.SEED, base, source=draw)
            b = law.simulate(0, fresh.SEED, late=True, source=draw)
            full = packet.full_digest(a)
            if full != packet.full_digest(b):
                raise ValueError("different services")
            law.audit(*a)
            i, t, h, first = law.deliver(*a, 0)
            seals = [first]
            for site in range(1, 20):
                info, tape, hand, last = law.deliver(*a, site)
                if (
                    info != i
                    or "seed" in info
                    or first["active_sha256"] != last["active_sha256"]
                ):
                    raise ValueError("different active histories")
                np.testing.assert_array_equal(hand, h, strict=True)
                for name, v in t.items():
                    np.testing.assert_array_equal(tape[name], v, strict=True)
                seals.append(last)
            rows[key] = dict(full=full, seals=seals, writes=len(h))
            arrays[key + "_info"] = np.array(json.dumps(i, sort_keys=True))
            arrays[key + "_hand"] = h
            arrays.update({key + "_" + name: x for name, x in t.items()})
    packet.save(BOOK, DATA, dict(**pins(), cases=rows), arrays)


def load():
    meta = json.loads(BOOK.read_bytes())
    rows = meta.pop("cases")
    if meta != dict(**pins(), file=packet.digest(DATA)) or list(rows) != keys():
        raise ValueError("execution mismatch")
    with np.load(DATA, allow_pickle=False) as f:
        for key in keys():
            i, t, h = packet.unpack(f, key)
            seals = rows[key]["seals"]
            if (
                rows[key]["writes"] != len(h)
                or [v["receiver"] for v in seals] != list(range(20))
                or len({v["active_sha256"] for v in seals}) != 1
            ):
                raise ValueError("bad seal")
            records.verify(i, t, h)
            yield key, (i, t, h)


def distances(i):
    a, b = i["neighbors"][5], i["neighbors"][14]
    if 14 in a or set(a) & set(b) != {19}:
        raise ValueError("not two hops")
    faces = np.array(i["faces"])
    pts = geometry.chart(faces).xyz[faces].sum(axis=1)
    pts /= np.linalg.norm(pts, axis=1)[:, None]
    direct = np.linalg.norm(pts[5] - pts[14])
    legs = sum(np.linalg.norm(pts[x] - pts[19]) for x in (5, 14))
    return dict(
        parents_5=[5, *a],
        parents_14=[14, *b],
        direct=float(direct),
        via_19=float(legs),
        radius_direct=float(1 / direct),
        radius_via=float(1 / legs),
    )


def report():
    with np.load(fresh.DATA, allow_pickle=False) as f:
        b, u, v = packet.unpack(f, "p2-0")
    rows = {}
    for key, (i, t, h) in load():
        w = front._words(i)
        np.testing.assert_array_equal(np.flatnonzero(h[2]), [2, 5, 11, 13, 14])
        mask = v[:3].copy()
        mask[2, [5, 14]] = [1 if s == "+" else -1 for s in key]
        np.testing.assert_array_equal(h[:3], mask)
        np.testing.assert_array_equal(w[:3], front._words(b)[:3])
        for name in t:
            n = 3 if name in ("lab", "close") else 4
            np.testing.assert_array_equal(t[name][:n], u[name][:n])
        gains = front._gains(front.field.layout(i), w, t["lab"])
        words = [int(w[3, x, np.flatnonzero(t["lab"][3, x] == 19)[0]]) for x in (5, 14)]
        rows[key] = dict(
            writes=len(h),
            visits=t["lab"][3, 19].tolist(),
            outgoing_words=words,
            gains=gains[3, [8, 28]].tolist(),
            meters=t["close"][3, [8, 28]].tolist(),
        )
    err = max(
        float(
            np.max(
                abs(
                    np.subtract(row["meters"], rows["+-"]["meters"])
                    - np.subtract(row["gains"], rows["+-"]["gains"])
                )
            )
        )
        for row in rows.values()
    )
    return dict(
        receipt=packet.digest(BOOK), chart=distances(b), max_error=err, rows=rows
    )


if __name__ == "__main__":
    if len(sys.argv) > 1:
        generate(Path(sys.argv[1]))
    print(json.dumps(report(), indent=1, allow_nan=False))
