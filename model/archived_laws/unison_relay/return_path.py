"""Full executions of the pre-specified eight fourth-write offer controls."""

from itertools import product
import json
from pathlib import Path
import sys

import numpy as np

from ..unison_reply import packet, records, front
from ..unison_reply.cut_clock import run
from . import acquire, law, trace

SEED = 2025012
EDGES = [17, 8, 28]
BOOK = acquire.HERE / "return_receipts.json"
DATA = acquire.HERE / "return.npz"


class Input:
    def __init__(self, lower):
        self.raw = np.random.default_rng(SEED)
        self.lower = lower
        self.write = 0

    def __getattr__(self, name):
        return getattr(self.raw, name)

    def normal(self, *, size):
        v = self.raw.normal(size=size)
        if size == (2, 30):
            self.write += 1
            if self.write == 4:
                for eid, low in zip(EDGES, self.lower, strict=True):
                    if (v[0, eid] > v[1, eid]) != bool(low):
                        v[:, eid] = v[::-1, eid].copy()
        return v


def cases():
    for row in product((0, 1), repeat=3):
        for j in range(4):
            yield "".join(map(str, row)) + str(j), row, j


def settle(base, lower, j):
    def source(seed):
        if seed == SEED:
            return Input(lower)
        if seed != [SEED, 638]:
            raise ValueError("unregistered stream")
        return np.random.default_rng(seed)

    opts = dict(source=source, phase=(3, j * np.pi / 2))
    actual = law.settle(0, SEED, base, **opts)
    late = law.simulate(0, SEED, late=True, **opts)
    digest = packet.full_digest(actual)
    if digest != packet.full_digest(late):
        raise ValueError("different legal completion")
    law.audit(*actual)
    i, t, h, seal = law.deliver(*actual, 0)
    seals = [seal]
    for receiver in run.HOMES[1:]:
        info, tape, hand, last = law.deliver(*actual, receiver)
        if info != i or "seed" in i or seal["active_sha256"] != last["active_sha256"]:
            raise ValueError("delivery mismatch")
        np.testing.assert_array_equal(h, hand, strict=True)
        for k, v in t.items():
            np.testing.assert_array_equal(v, tape[k], strict=True)
        seals.append(last)
    return dict(full=digest, writes=i["passes"], seals=seals), dict(
        info=np.array(json.dumps(i, sort_keys=True)), hand=h, **t
    )


def pins():
    return dict(
        parent=packet.digest(acquire.BOOK),
        law=packet.digest(acquire.HERE / "law.py"),
        driver=packet.digest(Path(__file__)),
        plan=packet.digest(acquire.HERE / "RETURN.md"),
        kernel=packet.pin()["kernel"],
        seed=SEED,
        law_name=law.LAW,
    )


def capture(repo):
    rows, arrays = {}, {}
    with packet.collider(repo) as base:
        for key, row, j in cases():
            rows[key], a = settle(base, row, j)
            arrays.update({key + "_" + k: x for k, x in a.items()})
    packet.save(BOOK, DATA, dict(**pins(), cases=rows), arrays)


def load():
    meta = json.loads(BOOK.read_bytes())
    rows = meta.pop("cases")
    if meta != dict(**pins(), file=packet.digest(DATA)) or list(rows) != [
        k for k, _, _ in cases()
    ]:
        raise ValueError("execution mismatch")
    with np.load(DATA, allow_pickle=False) as f:
        for key, row, j in cases():
            i, t, h = packet.unpack(f, key)
            seals = rows[key]["seals"]
            if (
                rows[key]["writes"] != len(h)
                or [v["receiver"] for v in seals] != run.HOMES
                or len({v["active_sha256"] for v in seals}) != 1
            ):
                raise ValueError("bad seal")
            records.verify(i, t, h)
            yield key, row, j, (i, t, h)


def report():
    with np.load(acquire.DATA, allow_pickle=False) as f:
        baseline = packet.unpack(f, "relay-2025012-1")
    b, u, v = baseline
    mesh = front.field.layout(b)
    np.testing.assert_array_equal(mesh.pair[EDGES], [[10, 14], [5, 19], [14, 19]])
    original = "".join(str(int(x)) for x in u["lo"][3, EDGES] > u["hi"][3, EDGES]) + "0"
    probs = [float(trace.probabilities(baseline, j, origin=3)[2, 5]) for j in range(4)]
    control = [
        float(trace.probabilities(baseline, j, origin=3, relay=False)[2, 5])
        for j in range(4)
    ]
    rows = {}
    counts = [0] * 4
    for key, row, j, arm in load():
        i, t, h = arm
        if key == original:
            if i != b:
                raise ValueError("wrong ordinary history")
            for k, val in t.items():
                np.testing.assert_array_equal(val, u[k])
            np.testing.assert_array_equal(h, v)
        if any(i[k] != b[k] for k in ("initial_loads", "ballots", "partners")):
            raise ValueError("different opening")
        w = front._words(i)
        np.testing.assert_array_equal(w[:3], front._words(b)[:3])
        for name, arr in u.items():
            np.testing.assert_array_equal(t[name][:3], arr[:3])
        signs = v[:3].copy()
        signs[2, 5] = 1 if j in (0, 3) else -1
        np.testing.assert_array_equal(h[:3], signs)
        np.testing.assert_array_equal(t["lo"][3, EDGES] > t["hi"][3, EDGES], row)
        np.testing.assert_array_equal(
            t["lab"][3, 19], [14, 5, 9] if h[2, 5] > 0 else [5, 14, 9]
        )
        np.testing.assert_array_equal(t["lab"][3, 14, :2], [10, 19])
        if t["lab"][3, 5, 0] != 19:
            raise ValueError("prior meeting at 5")
        gain = int(front._gains(mesh, w, t["lab"])[3, 28])
        double = not row[0]
        vacant = h[2, 5] > 0 or row[1]
        send = (double and vacant) or ((double or vacant) and not row[2])
        if gain != -int(send):
            raise ValueError("wrong fourth-write transfer")
        counts[j] += int(send)
        rows[key] = dict(
            sign=int(h[2, 5]), gain=gain, close=float(t["close"][3, 28]), writes=len(h)
        )
    contrasts = []
    for k in rows:
        if k[-1] != "0":
            continue
        x, y = rows[k], rows[k[:3] + "2"]
        contrasts.append((x["close"] - y["close"], x["gain"] - y["gain"]))
    return dict(
        receipt=packet.digest(BOOK),
        unchanged=original,
        plus=probs,
        reply=control,
        probability=[0.5 + p / 4 for p in probs],
        conditional_drop=(probs[0] - probs[2]) / 4,
        sends=counts,
        changed=sum(int(g != 0) for x, g in contrasts),
        max_error=max(abs(x - g) for x, g in contrasts),
        rows=rows,
    )


if __name__ == "__main__":
    if len(sys.argv) > 1:
        capture(Path(sys.argv[1]))
    print(json.dumps(report(), indent=1, allow_nan=False))
