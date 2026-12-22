"""Keep the two receivers' common active words, labels and signs."""

import json
from pathlib import Path
import sys

import numpy as np
from .run import KEY, HERE, BOOK, settle
from ... import law
from .. import certify, order

digest = settle.digest


def export(root, dest):
    case = settle.cases(root, BOOK)[KEY]
    folder = root / KEY
    if case["files"] != {k: digest(folder / k) for k in settle.run.booking.FILES}:
        raise ValueError("changed archive")
    log = json.loads((folder / "home.json").read_bytes())
    with np.load(folder / "pass.npz") as a, np.load(folder / "versions.npz") as b:
        meters, book = dict(a), dict(b)
    if (
        log["passes"] != case["writes"]
        or log["strict_repairs"] != case["strict"]
        or (log["level"], log["seed"]) != BOOK[0][0]
    ):
        raise ValueError("wrong sphere")
    law.audit(log, meters, book)
    original, packet = None, {}
    for i, h in enumerate((0, 1279)):
        info, tape, sign, seal = law.deliver(log, meters, book, h)
        if seal != case["seals"][i] or seal["receiver"] != h or "seed" in info:
            raise ValueError("wrong delivery")
        header = {k: info[k] for k in ("faces", "partners", "level", "neighbors")}
        words = order.sphere._codes(info).reshape(1280, -1, 3).transpose(1, 0, 2)
        np.testing.assert_array_equal(law.trigger(words), sign != 0)
        if i:
            if original != header:
                raise ValueError("different wiring")
            for name, arr in (
                ("labels", tape["lab"]),
                ("words", words),
                ("sign", sign),
            ):
                np.testing.assert_array_equal(packet[name], arr)
        else:
            original = header
            packet = dict(
                words=words.astype("u1"),
                labels=tape["lab"].astype("<i2"),
                sign=sign.astype("i1"),
            )
    certify.mates(packet["labels"], packet["words"], packet["sign"])
    dest.mkdir(exist_ok=False, parents=True)
    (dest / "manifest.json").write_bytes((root / "manifest.json").read_bytes())
    path = dest / "order.npz"
    np.savez_compressed(
        path,
        head=np.frombuffer(
            json.dumps(header, sort_keys=True, separators=(",", ":")).encode(), "u1"
        ),
        **packet,
    )
    source = dict(
        manifest=digest(dest / "manifest.json"),
        file=digest(path),
        signs=int(np.count_nonzero(sign)),
        contacts=words.size // 2,
    )
    (dest / "source.json").write_text(json.dumps(source, indent=1) + "\n")


def load():
    folder = HERE / "view"
    case = settle.cases(folder, BOOK)[KEY]
    src = json.loads((folder / "source.json").read_bytes())
    path = folder / "order.npz"
    if src["manifest"] != digest(folder / "manifest.json") or src["file"] != digest(
        path
    ):
        raise ValueError("different delivery")
    if len({s["active_sha256"] for s in case["seals"]}) != 1:
        raise ValueError("different receipts")
    with np.load(path) as f:
        packet = dict(f)
    info = json.loads(packet.pop("head").tobytes())
    w = packet["words"]
    if (
        len(w) != case["writes"]
        or w.size != 2 * src["contacts"]
        or np.count_nonzero(packet["sign"]) != src["signs"]
    ):
        raise ValueError("changed counts")
    np.testing.assert_array_equal(law.trigger(w), packet["sign"] != 0)
    return info, packet


if __name__ == "__main__":
    export(*map(Path, sys.argv[1:]))
