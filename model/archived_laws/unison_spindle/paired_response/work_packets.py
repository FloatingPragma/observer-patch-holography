"""Check both inboxes under the work rule. The original reader requires a fair split."""

import base64
from hashlib import sha256
import json
import zlib

import numpy as np

from ...chime import delivery, memory, sphere
from ...unison import observer, versions
from .work import replay as verify_offers


def verify_contacts(info, slot, tape, codes):
    """Rebuild the order and compare every contact, even in a one-write run."""
    peers = info["partners"]
    ranks = info["ballots"]
    pairs = [(i, j) for i, row in enumerate(peers) for j in row if i < j]
    pairs.sort(
        key=lambda pair: sorted((ranks[i] for i in pair), reverse=True), reverse=True
    )
    edges = [slot[i, info["neighbors"][i].index(j)] for i, j in pairs]
    layers = [
        sphere._layers(pairs, peers, reverse=reverse) for reverse in (False, True)
    ]
    loads = np.array(info["initial_loads"], dtype=np.uint8)
    for t in range(info["passes"]):
        coin = verify_offers(
            loads.copy(), layers, tape["lo"][t, edges], tape["hi"][t, edges]
        )
        if not np.array_equal(
            sphere._pass(loads, layers[0], coin), codes[:, 3 * t : 3 * t + 3]
        ):
            raise ValueError("Wrong recorded work choice")


def unpack(inbox, *, reactions=None, contacts=verify_contacts):
    items = sorted(inbox, key=lambda p: p["home"])
    n = len(items)

    def column(key):
        return [r[key] for r in items]

    level = 0
    while 20 * 4**level < n:
        level += 1
    if (
        20 * 4**level != n
        or column("home") != list(range(n))
        or sorted(column("ballot")) != list(range(n))
    ):
        raise ValueError("Invalid origin list")
    flags = items[0]["consent"]
    if any(p["consent"] != flags for p in items):
        raise ValueError("Inconsistent stop")
    T = len(flags) - 1
    codes = np.stack(column("codes"))
    initial = column("opening")
    last = (codes[:, -1] // 3 % 3).tolist() if T else initial
    raw = codes.tobytes()
    info = dict(
        level=level,
        faces=column("face"),
        neighbors=column("neighbors"),
        ballots=column("ballot"),
        partners=column("peers"),
        initial_loads=initial,
        final_loads=last,
        stop_flags=flags,
        passes=T,
        comparisons_per_observer=3 * T,
        strict_repairs=min(initial.count(0), initial.count(2)),
        records=base64.b64encode(zlib.compress(raw)).decode(),
        records_sha256=sha256(raw).hexdigest(),
    )
    if reactions is None:
        sphere.verify(info)
    else:
        reactions.certify(info)
    edges, corners, slot, _ = memory.chart(info)
    tape = {name: np.full((T, len(edges)), np.nan) for name in ("lo", "hi", "close")}
    tape["rate"] = np.full((T, len(corners), 4), np.nan)
    for p in items:
        for name, values in tape.items():
            idx = p["face"] if name == "rate" else slot[p["home"]]
            prev = values[:, idx]
            v = p[name]
            if (
                prev.shape != v.shape
                or not np.isfinite(v).all()
                or np.any(np.isfinite(prev) & (prev != v))
            ):
                raise ValueError("Conflicting packet")
            values[:, idx] = v
    if not all(np.isfinite(a).all() for a in tape.values()) or np.any(
        tape["lo"] == tape["hi"]
    ):
        raise ValueError("Missing or tied readings")
    signs = np.stack(column("hand"), axis=1)
    if signs.shape != (T, n):
        raise ValueError("Invalid read count")
    if reactions is None:
        contacts(info, slot, tape, codes)
    else:
        reactions.verify_choices(info, tape)
    replay = versions.Versions(info, flags[0], signs)
    for t, flag in enumerate(flags):
        loads = np.array(initial) if t == 0 else codes[:, 3 * t - 1] // 3 % 3
        if int((loads == 0).any()) + 2 * int((loads == 2).any()) != flag:
            raise ValueError("Invalid consent")
        if t:
            replay.repair(
                codes[:, 3 * t - 3 : 3 * t],
                *(tape[k][t - 1] for k in ("lo", "hi", "rate", "close")),
                flag
            )
    if not np.array_equal(replay.root, np.stack(column("root"))):
        raise ValueError("Changed active record")
    return info, tape, signs, sha256(replay.root.tobytes()).hexdigest()


def delivered(log, tape, book, who, *, reactions=None, contacts=verify_contacts):
    inbox, routes = delivery.receive(log, list(observer.packets(log, tape, book)), who)
    data, readings, signs, digest = unpack(
        inbox, reactions=reactions, contacts=contacts
    )
    T = data["passes"]
    arrives = T + routes[-1][1]
    if arrives + 1 != book["seal"][who]:
        raise ValueError("Seal count")
    versions.check_seal(
        routes,
        T,
        who,
        book["active_root"][who],
        digest,
        book["hand"][arrives, who],
        book["local_root"][who],
    )
    return (
        data,
        readings,
        signs,
        dict(
            receiver=who,
            first=0,
            last_repair=T,
            last_receipt=arrives,
            seal=arrives + 1,
            active_sha256=digest,
            local_sha256=book["local_root"][who].tobytes().hex(),
        ),
    )


def receive(folder, *, reactions=None, contacts=verify_contacts):
    log = json.loads((folder / "home.json").read_bytes())
    with np.load(folder / "pass.npz", allow_pickle=False) as t, np.load(
        folder / "versions.npz", allow_pickle=False
    ) as b:
        tape, book = dict(t), dict(b)
    versions.audit(log, tape, book)
    info, readings, signs, a = delivered(
        log, tape, book, 0, reactions=reactions, contacts=contacts
    )
    b = delivered(
        log, tape, book, len(info["faces"]) - 1, reactions=reactions, contacts=contacts
    )[3]
    if reactions is not None:
        for key in ("strict_repairs", "created_pairs", "pair_price"):
            if info[key] != log[key]:
                raise ValueError("Wrong reaction metadata")
    if a["active_sha256"] != b["active_sha256"]:
        raise ValueError("Receivers disagree")
    return info, readings, signs, [a, b]
