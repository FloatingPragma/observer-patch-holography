"""Independent Shuttle reader, using only packets that arrived at the named home."""

import base64
from hashlib import sha256
import json
from pathlib import Path
import sys
import zlib

import numpy as np

from ..chime import delivery, memory, sphere
from ..unison import observer, versions
from ..unison_spindle import trial_booking as booking

HERE = Path(__file__).parent
ROOT = HERE / "sample"


def verify(info, tape):
    """Local priority check with endpoint signs, independent of the global sort."""
    n, T = len(info["faces"]), info["passes"]
    if (
        sphere.sphere(info["level"]).tolist() != info["faces"]
        or sphere.adjacency(info["faces"]) != info["neighbors"]
        or sorted(info["ballots"]) != list(range(n))
    ):
        raise ValueError("bad opening")
    peers = np.asarray(info["partners"])
    ballot = info["ballots"]
    if peers.tolist() != [
        sorted(r, key=ballot.__getitem__, reverse=True) for r in info["neighbors"]
    ]:
        raise ValueError("unmatched ballot")
    code = sphere._codes(info).reshape(n, T, 3).transpose(1, 0, 2).astype(int)
    init = np.asarray(info["initial_loads"])
    if np.any((init < 0) | (init > 2)) or np.any(code > 80):
        raise ValueError("invalid opening or contact")
    old, other, new, theirs = (code // j % 3 for j in (27, 9, 3, 1))
    loads = np.vstack([init, new[:, :, -1]])
    flags = (loads == 0).any(1).astype(int) + 2 * (loads == 2).any(1)
    if (
        not np.all(flags[:-1] == 3)
        or flags[-1] == 3
        or flags.tolist() != info["stop_flags"]
        or loads[-1].tolist() != info["final_loads"]
    ):
        raise ValueError("incorrect stop")
    if not (
        np.array_equal(old[:, :, 0], loads[:-1])
        and np.array_equal(old[:, :, 1:], new[:, :, :2])
    ):
        raise ValueError("local discontinuity")
    if np.any(old + other != new + theirs) or np.any(abs(new - theirs) > 1):
        raise ValueError("unbalanced repair")
    if np.sum((old == 2) & (other == 0)) != info["strict_repairs"]:
        raise ValueError("wrong strict count")
    table = tape["lab"]
    if table.shape != (T, n, 3) or table.dtype != np.dtype("<i4"):
        raise ValueError("missing appointments")
    # Slot labels below are the original ballot slots. Mesh columns are permanent.
    sides = memory.chart(info)[2]
    base = np.array(
        [
            [sides[i, row.index(j)] for j in peers[i]]
            for i, row in enumerate(info["neighbors"])
        ]
    )
    lower = np.arange(n)[:, None] < peers
    if T:
        if not np.array_equal(table[0], peers):
            raise ValueError("wrong first pass")
        delta = loads[1:-1, :, None] - loads[1:-1, peers]
        cost = (
            delta * np.where(lower, 1, -1) * tape["close"][:-1, base] - abs(delta) / 2
        )
        ranks = np.argsort(-cost, axis=-1, kind="stable")
        expected = np.take_along_axis(peers[None, :, :], ranks, axis=2)
        if not np.array_equal(table[1:], expected):
            raise ValueError("priority disagrees with previous record")
    if np.any(tape["lo"] == tape["hi"]):
        raise ValueError("tie")
    inv = np.argsort(np.argsort(np.asarray(ballot)[table] * -1, axis=-1), axis=-1)
    # Each observed partner occurs once. Translate actual slots to edge addresses.
    idx = np.take_along_axis(base[None, :, :], inv, axis=2)
    t = np.arange(T)[:, None, None]
    first = tape["lo"][t, idx] > tape["hi"][t, idx]
    home = np.arange(n)[None, :, None]
    if np.any(
        new != (old + other) // 2 + (old + other) % 2 * (first == (home < table))
    ):
        raise ValueError("wrong winner")
    mirror = np.empty((T, 3 * n // 2), int)
    mirror[t, idx] = np.where(
        home < table, code, 27 * other + 9 * old + 3 * theirs + new
    )
    if not np.array_equal(
        mirror[t, idx],
        np.where(home < table, code, 27 * other + 9 * old + 3 * theirs + new),
    ):
        raise ValueError("contact witnesses disagree")
    return idx


def decode(inbox):
    data = sorted(inbox, key=lambda p: p["home"])
    n = len(data)
    if [p["home"] for p in data] != list(range(n)):
        raise ValueError("incomplete delivery")

    def column(k):
        return [p[k] for p in data]

    L = 0
    while 20 * 4**L < n:
        L += 1
    flags = data[0]["consent"]
    T = len(flags) - 1
    if any(p["consent"] != flags for p in data):
        raise ValueError("conflicting stop flags")
    codes = np.stack(column("codes"))
    raw = codes.tobytes()
    opening = column("opening")
    info = dict(
        level=L,
        faces=column("face"),
        neighbors=column("neighbors"),
        ballots=column("ballot"),
        partners=column("peers"),
        initial_loads=opening,
        final_loads=(codes[:, -1] // 3 % 3).tolist() if T else opening,
        stop_flags=flags,
        passes=T,
        comparisons_per_observer=3 * T,
        strict_repairs=min(opening.count(0), opening.count(2)),
        records=base64.b64encode(zlib.compress(raw)).decode(),
        records_sha256=sha256(raw).hexdigest(),
    )
    sides, corners, slots, _ = memory.chart(info)
    tape = {k: np.full((T, len(sides)), np.nan) for k in ("lo", "hi", "close")}
    tape["rate"] = np.full((T, len(corners), 4), np.nan)
    for i, row in enumerate(data):
        for k in tape:
            pos = row["face"] if k == "rate" else slots[i]
            prev = tape[k][:, pos]
            y = row[k]
            if (
                y.shape != prev.shape
                or not np.isfinite(y).all()
                or np.any(np.isfinite(prev) & (prev != y))
            ):
                raise ValueError("meter copies disagree")
            tape[k][:, pos] = y
    tape["lab"] = np.stack(column("lab"), axis=1)
    verify(info, tape)
    hands = np.stack(column("hand"), axis=1)
    replay = versions.Versions(info, flags[0], hands)
    for i in range(T):
        replay.repair(
            codes[:, 3 * i : 3 * i + 3],
            *(tape[k][i] for k in ("lo", "hi", "rate", "close")),
            flags[i + 1],
            tape["lab"][i],
        )
    if not np.array_equal(replay.root, np.stack(column("root"))):
        raise ValueError("broken active root")
    return info, tape, hands, sha256(replay.root.tobytes()).hexdigest()


def deliver(log, tape, book, h):
    packets = list(observer.packets(log, tape, book))
    inbox, paths = delivery.receive(log, packets, h)
    info, readings, hands, digest = decode(inbox)
    t = info["passes"]
    arrived = t + paths[-1][1]
    if arrived + 1 != book["seal"][h]:
        raise ValueError("seal timing")
    versions.check_seal(
        paths,
        t,
        h,
        book["active_root"][h],
        digest,
        book["hand"][arrived, h],
        book["local_root"][h],
    )
    seal = dict(
        receiver=h,
        first=0,
        last_repair=t,
        last_receipt=arrived,
        seal=arrived + 1,
        active_sha256=digest,
        local_sha256=book["local_root"][h].tobytes().hex(),
    )
    return info, readings, hands, seal


def receive(root, key, pin):
    folder = root / key
    if any(booking.digest(folder / f) != pin["files"][f] for f in booking.FILES):
        raise ValueError("archive bytes changed")
    log = json.loads((folder / "home.json").read_bytes())
    with (
        np.load(folder / "pass.npz") as data,
        np.load(folder / "versions.npz") as saved,
    ):
        tape, book = dict(data), dict(saved)
    versions.audit(log, tape, book)
    shuttle = key.startswith("shuttle/")

    def read(h):
        if shuttle:
            return deliver(log, tape, book, h)
        return observer.delivered(log, tape, book, h, corner_bundle=True)

    left, right = read(0), read(len(log["faces"]) - 1)
    info, meters, hands, receipts = left
    if (
        info != right[0]
        or receipts["active_sha256"] != right[3]["active_sha256"]
        or "seed" in info
        or info["passes"] != pin["writes"]
        or info["strict_repairs"] != pin["strict"]
    ):
        raise ValueError("reception failure")
    np.testing.assert_array_equal(hands, right[2])
    for k in meters:
        np.testing.assert_array_equal(meters[k], right[1][k])
    if not shuttle:
        meters["lab"] = np.broadcast_to(
            np.array(info["partners"], dtype="<i4"),
            (info["passes"], len(info["faces"]), 3),
        )
    return info, meters, hands, [receipts, right[3]]


def cases(root=ROOT):
    manifest = json.loads((root / "manifest.json").read_bytes())
    seals = json.loads((root / "receipts.json").read_bytes())
    for k, pin in manifest["cases"].items():
        info, tape, _, receipts = receive(root, k, pin)
        if receipts != seals[k]:
            raise ValueError("changed seals")
        yield k, info, tape


if __name__ == "__main__":
    root = Path(sys.argv[1])
    paths = json.loads((root / "manifest.json").read_bytes())["cases"]
    receipts = {key: receive(root, key, pin)[-1] for key, pin in paths.items()}
    (root / "receipts.json").write_text(json.dumps(receipts, indent=1) + "\n")
    print(len(receipts), booking.digest(root / "manifest.json"))
