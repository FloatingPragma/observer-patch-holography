"""Include every active analyser in the observer's own version and sealed delivery."""

from hashlib import sha256
import base64
import zlib
import numpy as np
from ..chime import delivery, memory, sphere
from ..unison import observer, versions
from ..unison_reply.records import verify
from .memory import commit


def replay(info, tape, hands, code):
    versions_log = versions.Versions(info, info["stop_flags"][0], hands)
    for k in range(info["passes"]):
        versions_log.repair(
            code[:, k],
            *(tape[label][k] for label in ("lo", "hi", "rate", "close")),
            info["stop_flags"][k + 1],
            tape["lab"][k],
        )
        rays = tape["view"][k]
        if not np.allclose(
            np.linalg.norm(rays, axis=1), abs(hands[k]), rtol=0, atol=1e-11
        ):
            raise ValueError("missing or unexpected analyser")
        commit(versions_log, rays)
    return versions_log


def audit(log, tape, saved):
    n, T = len(log["faces"]), log["passes"]
    verify(log, tape, saved["hand"][:T])
    code = sphere._codes(log).reshape(n, T, 3)
    history = replay(log, tape, saved["hand"], code)
    for k, value in history.finish().items():
        if not np.array_equal(saved[k], value):
            raise ValueError("bad commit " + k)
    return history.snapshots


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
    hands = np.stack(column("hand"), axis=1)
    verify(info, tape, hands)
    tape["view"] = np.stack(column("view"), axis=1)
    history = replay(info, tape, hands, codes.reshape(n, T, 3))
    if not np.array_equal(history.root, np.stack(column("root"))):
        raise ValueError("broken active root")
    return info, tape, hands, sha256(history.root.tobytes()).hexdigest()


def _deliver(log, tape, book, h):
    packets = list(observer.packets(log, tape, book))
    for p in packets:
        p["view"] = tape["view"][:, p["home"]]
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
