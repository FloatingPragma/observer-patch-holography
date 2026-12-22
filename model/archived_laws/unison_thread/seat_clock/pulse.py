"""Launch a measured reversal on the moving hand and refresh both local meters."""

import json
from pathlib import Path
from hashlib import sha256
import sys

import numpy as np

from ...chime import memory, sphere
from ...unison_loom.reader import layout
from ...unison_shuttle.cycles.paths import arrangements
from ..signal_clock import fresh
from ..natural_return.read import follow
from . import packet

s = fresh.s
HERE = packet.HERE
ROOT = HERE / "pulse_view"
EDGE = 1796
WRITE = 21
SEED = 1973001
BOOK = {f"{a}{b}": (a, b) for a in range(2) for b in range(2)}


def pin():
    return dict(
        plan=s.digest(HERE / "PULSE_PLAN.md"),
        reference=s.digest(packet.s.HOLD),
        kernel=s.run.KERNEL_HASH,
        collider=s.run.booking.KERNEL,
        source=packet.s.pin()["source"],
        numpy=np.__version__,
    )


def digest(*items):
    out = sha256()
    for item in items:
        if isinstance(item, dict):
            out.update(json.dumps(item, sort_keys=True).encode())
        else:
            out.update(np.ascontiguousarray(item).view("u1"))
    return out.hexdigest()


def route(info, lab):
    lookup = [
        dict(zip(ns, map(int, ids), strict=True))
        for ns, ids in zip(info["neighbors"], memory.chart(info)[2], strict=True)
    ]
    words = sphere._codes(info).reshape(1280, -1, 3)
    return follow(1194, -1, words, lab, lookup)


def one(job):
    kernel, root, key, (arm, new) = job
    stream = 19730210 + arm if new else None
    args = dict(exchange=(WRITE, [EDGE] if arm else []), meter_stream=stream)
    with s.versions.active_reads(s.law.trigger):
        sample = s.law._tag(*s.shuttle.settle(3, SEED, kernel, **args))
        s.check_replay(
            sample, s.law._tag(*s.shuttle.simulate(3, SEED, 0, late=True, **args))
        )
    _, receipt = packet.settle.packet(sample)
    if (
        key == "00"
        and receipt != json.loads(packet.s.HOLD.read_bytes())["cases"][str(SEED)]
    ):
        raise ValueError("different baseline")
    h, t, hands, _ = s.law.deliver(*sample, 0)
    if not 28 <= h["passes"] or "seed" in h:
        raise ValueError("insufficient active labels")
    mesh = layout(h)
    if tuple(mesh.pair[EDGE]) != (540, 543):
        raise ValueError("wrong intervention")
    words = sphere._codes(h).reshape(1280, -1, 3)
    local = fresh.local(h, t, 0)
    path = route(h, t["lab"])
    if path:
        path["answer"] = int(hands[path["t"] - 1, path["j"]])
        if abs(path["answer"]) != 1:
            raise ValueError("missing read")
    arrays = dict(
        **local,
        words=words[0],
        order=t["lab"][:, 0],
        sign=hands[:, 0],
        source_order=t["lab"][20, 543],
        source_words=words[543, 20],
        source=np.array([t["lo"][20, EDGE], t["hi"][20, EDGE]]),
    )
    if not new:
        _, _, _, a, _, x = arrangements(h, t["lab"])
        arrays["gain"] = (x - a).astype("i1")
    dest = root / (key + ".npz")
    np.savez_compressed(dest, **arrays)
    print(key, h["passes"], flush=True)
    return key, dict(
        receipt=receipt,
        arm=arm,
        stream=stream,
        file=s.digest(dest),
        common=digest(
            h,
            hands,
            t["close"],
            t["lab"],
            t["lo"] > t["hi"],
            t["lo"][:WRITE],
            t["hi"][:WRITE],
            t["rate"][:WRITE],
        ),
        through20=digest(words[:, :20], hands[:20], *(t[k][:20] for k in sorted(t))),
        route=path,
    )


def read(root=ROOT):
    doc = json.loads((root / "manifest.json").read_bytes())
    items = doc.pop("cases")
    if doc != dict(pin(), numpy="2.3.5") or list(items) != list(BOOK):
        raise ValueError("unverified source")
    rows = {}
    for key, row in items.items():
        path = root / (key + ".npz")
        if (
            row["file"] != s.digest(path)
            or row["common"] != items[key[0] + "0"]["common"]
            or row["through20"] != items["00"]["through20"]
        ):
            raise ValueError("unmatched records")
        with np.load(path, allow_pickle=False) as data:
            rows[key] = dict(data)
    return items, rows


if __name__ == "__main__":
    s.repeat.generate(Path(sys.argv[1]), Path(sys.argv[2]), BOOK, pin(), task=one)
