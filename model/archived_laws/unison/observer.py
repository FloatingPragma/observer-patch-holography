"""Run all active-period inference from what reached a named receiver."""

import base64
from hashlib import sha256
import json
import zlib

import numpy as np

from ..chime import delivery, memory, sphere
from . import reader, versions


def packets(log, tape, book):
    """Origin address and its own records. No initial random state or private variables."""
    slot = memory.chart(log)[2]
    codes = sphere._codes(log)
    T = log["passes"]
    for i, face in enumerate(log["faces"]):
        yield dict(
            home=i,
            face=face,
            neighbors=log["neighbors"][i],
            ballot=log["ballots"][i],
            peers=log["partners"][i],
            opening=log["initial_loads"][i],
            consent=log["stop_flags"],
            codes=codes[i],
            rate=tape["rate"][:, face],
            hand=book["hand"][:T, i],
            root=book["active_root"][i],
            **({"lab": tape["lab"][:, i]} if "lab" in tape else {}),
            **{k: tape[k][:, slot[i]] for k in ("lo", "hi", "close")},
        )


def unpack(inbox, *, corner_bundle=False):
    """Reconstruct all active prefixes solely from relayed packets."""
    items = sorted(inbox, key=lambda p: p["home"])
    n = len(items)
    L = 0
    while 20 * 4**L < n:
        L += 1
    if n != 20 * 4**L or [p["home"] for p in items] != list(range(n)):
        raise ValueError("missing or duplicate origin")

    def column(k):
        return [p[k] for p in items]

    flags = items[0]["consent"]
    T = len(flags) - 1
    if any(f != flags for f in column("consent")):
        raise ValueError("consent disagreement")
    codes = np.stack(column("codes"))
    initial = column("opening")
    final = (codes[:, -1] // 3 % 3).tolist() if T else initial
    raw = codes.tobytes()
    log = dict(
        level=L,
        faces=column("face"),
        neighbors=column("neighbors"),
        ballots=column("ballot"),
        partners=column("peers"),
        initial_loads=initial,
        final_loads=final,
        stop_flags=flags,
        passes=T,
        comparisons_per_observer=3 * T,
        strict_repairs=min(initial.count(0), initial.count(2)),
        records=base64.b64encode(zlib.compress(raw)).decode(),
        records_sha256=sha256(raw).hexdigest(),
    )
    if sorted(log["ballots"]) != list(range(n)):
        raise ValueError("not a permutation")
    edges, weights, idx, _ = memory.chart(log)
    tape = {
        k: np.full(
            (T, len(weights), 4)
            if k == "rate" and corner_bundle
            else (T, len(weights) if k == "rate" else len(edges)),
            np.nan,
        )
        for k in ("lo", "hi", "rate", "close")
    }
    for p in items:
        for k in tape:
            target = p["face"] if k == "rate" else idx[p["home"]]
            prev = tape[k][:, target]
            if p[k].shape != prev.shape or not np.isfinite(p[k]).all():
                raise ValueError("invalid packet column")
            if np.any(np.isfinite(prev) & (prev != p[k])):
                raise ValueError("conflicting copies")
            tape[k][:, target] = p[k]
    reader.verify(
        log, dict(tape, rate=tape["rate"][:, :, 1]) if corner_bundle else tape
    )
    if any("lab" in p for p in items):
        if not all("lab" in p for p in items):
            raise ValueError("missing lab column")
        lab = np.stack(column("lab"), axis=1)
        if lab.ndim != 3 or lab.shape[:2] != (T, n) or lab.dtype != np.dtype("<i4"):
            raise ValueError("invalid lab column")
        tape["lab"] = lab
    hands = np.stack(column("hand"), axis=1)
    replay = versions.Versions(log, flags[0], hands)
    for t in range(T + 1):
        loads = np.array(initial) if not t else codes[:, 3 * t - 1] // 3 % 3
        if int((loads == 0).any()) + 2 * int((loads == 2).any()) != flags[t]:
            raise ValueError("invalid consent")
        if t:
            replay.repair(
                codes[:, 3 * t - 3 : 3 * t],
                *(tape[k][t - 1] for k in ("lo", "hi", "rate", "close")),
                flags[t],
                tape["lab"][t - 1] if "lab" in tape else None,
            )
    if not np.array_equal(replay.root, np.stack(column("root"))):
        raise ValueError("broken active chain")
    return log, tape, hands, sha256(replay.root.tobytes()).hexdigest()


def receive(level, who=0):
    log, tape = reader.read(level)
    with np.load(reader.ROOT / str(level) / "versions.npz") as f:
        book = dict(f)
    return delivered(log, tape, book, who)


def delivered(log, tape, book, who, *, corner_bundle=False):
    inbox, routes = delivery.receive(log, list(packets(log, tape, book)), who)
    rec, data, hands, digest = unpack(inbox, corner_bundle=corner_bundle)
    T = rec["passes"]
    arrives = T + routes[-1][1]
    if arrives + 1 != book["seal"][who]:
        raise ValueError("seal count")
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
        rec,
        data,
        hands,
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


def phase(hands):
    """Estimate phase from consecutive reads, predict longer actual waits."""
    t, origin = np.nonzero(hands)
    last = np.zeros(hands.shape[1], int)
    gaps = []
    for tick, i in zip(t + 1, origin):
        gaps.append(tick - last[i])
        last[i] = tick
    gaps = np.array(gaps, dtype=int)
    y = hands[t, origin]
    axis = origin % 2
    one = [y[(gaps == 1) & (axis == a)] for a in (0, 1)]
    training = [len(a) for a in one]
    test = gaps > 1
    result = dict(reads=len(y), consecutive=training, held=int(test.sum()))
    if min(training) < 2 or not test.any():
        return result
    x, z = [float(a.mean()) for a in one]
    angle = float(np.arctan2(-z, x))
    se = float(
        np.hypot(
            z * one[0].std(ddof=1) / np.sqrt(training[0]),
            x * one[1].std(ddof=1) / np.sqrt(training[1]),
        )
        / (x * x + z * z)
    )

    def loss(theta, mask=test):
        forecast = np.cos(gaps[mask] * theta + axis[mask] * np.pi / 2)
        return float(np.mean(((y[mask] - forecast) / 2) ** 2))

    def short(theta):
        mask = test & (gaps <= 12)
        return loss(theta, mask) if mask.any() else None

    result.update(
        phase=angle,
        phase_se=se,
        modular_increment=angle / np.log(3),
        short=int((test & (gaps <= 12)).sum()),
        short_brier=short(angle),
        short_parked=short(0),
        held_fitted=loss(angle),
        held_protocol=loss(versions.THETA),
        held_parked=loss(0),
        held_three=loss(3 * versions.THETA),
        held_reversed=loss(-versions.THETA),
    )
    return result


def report():
    result = []
    for L in (0, 1, 2, 3, "repeat", "prospective"):
        log, tape = reader.read(L)
        folder = reader.ROOT / str(L)
        with np.load(folder / "versions.npz") as f:
            versions.audit(log, tape, dict(f))
        n = len(log["faces"])
        rec, data, hands, left = receive(L, 0)
        right = receive(L, n - 1)[-1]
        if left["active_sha256"] != right["active_sha256"]:
            raise ValueError("receiver disagreement")
        J = reader.verify(rec, data)[0]
        result.append(
            dict(
                level=rec["level"],
                address=L,
                homes=n,
                versions_sha256=sha256(
                    (folder / "versions.npz").read_bytes()
                ).hexdigest(),
                receipts=[left, right],
                phase=phase(hands),
                homes_zero_and_one_phase=phase(hands[:, :2]),
                field=reader.score(**reader.basis_inputs(rec, data, J)),
            )
        )
    return result


if __name__ == "__main__":
    out = report()
    (reader.ROOT.parent / "versions.json").write_text(
        json.dumps(out, indent=2, allow_nan=False) + "\n"
    )
    for row in out:
        print(row["homes"], row["phase"])
